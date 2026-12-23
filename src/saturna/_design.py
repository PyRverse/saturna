# SPDX-License-Identifier: GPL-3.0-or-later
"""Build a design matrix from an R formula and a sample table, as R's model.matrix does.

The optional package formulaic expands the operators of the formula into terms. The
variables, the coding of categories and the column names are handled here, following R's
documentation of terms.object, contr.treatment and model.matrix.
"""

import ast
import operator
import re
import unicodedata
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from ._expressions import Token, evaluate, parse, tokenize
from ._labels import listed

INTERCEPT = "(Intercept)"
SYNTACTIC = re.compile(r"(?:[^\W\d_]|\.(?!\d))[\w.]*")
FUNCTIONS = {"I": lambda x: x, "log": np.log, "log2": np.log2, "log10": np.log10,
             "exp": np.exp, "sqrt": np.sqrt}
SUPPORTED = "factor, I, log, log2, log10, exp, sqrt, scale and poly"
OPERATORS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
             ast.Div: operator.truediv, ast.Pow: operator.pow}
# Punctuation in the order of R's sort() in an English UTF-8 session on Linux.
PUNCTUATION = " _-,;:!?.'\"()[]{}@*/\\&#%`^+<=>|~$"


@dataclass(frozen=True)
class Design:
    """A design matrix, the reference level of each category, and points to warn about."""

    matrix: pd.DataFrame
    reference_levels: dict[str, str | None]
    notes: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class Variable:
    """One variable of a formula: numeric columns, or codes into category levels."""

    name: str
    values: NDArray
    suffixes: tuple[str, ...] = ("",)
    levels: tuple[str, ...] | None = None
    source: str = ""
    sorted_text: bool = False


def _number(value: float) -> str:
    """Write a number as R does: 15 digits, and the shorter of fixed and scientific."""
    digits, exponent = f"{value:.14e}".split("e")
    scientific = f"{digits.rstrip('0').rstrip('.')}e{int(exponent):+03d}"
    decimals = max(0, len(digits.lstrip("-").replace(".", "").rstrip("0")) - 1 - int(exponent))
    fixed = f"{value:.{decimals}f}"
    return fixed if len(fixed) <= len(scientific) else scientific


def _level_text(level) -> str:
    if isinstance(level, (bool, np.bool_)):
        return str(bool(level)).upper()
    return _number(float(level)) if isinstance(level, (float, np.floating)) else str(level)


def _quoted(name: str) -> str:
    return name if SYNTACTIC.fullmatch(name) else f"`{name}`"


def _written(tokens: list[Token]) -> str:
    """Return an expression with the spacing that R uses in column names."""
    text, previous = "", None
    for token in tokens:
        value = token.text
        if token.kind == "name":
            value = _quoted(value)
        elif token.kind == "number":
            value = _number(float(value))
        elif value == "**":
            value = "^"
        elif value == ",":
            value = ", "
        elif value in "+-*":
            binary = previous is not None and (
                previous.kind != "operator" or previous.text == ")")
            value = f" {value} " if binary else value
        text, previous = text + value, token
    return text


def _split(formula: str) -> tuple[str, dict[str, list[Token]]]:
    """Replace each variable or function call by a placeholder, so only operators remain."""
    body = formula.strip()
    if not body.startswith("~") or "~" in body[1:]:
        raise ValueError(f"The formula {formula!r} must have the form '~ group + batch'")
    tokens = tokenize(body[1:], "formula")
    if not tokens:
        raise ValueError("The formula is empty")
    parts, placeholders, written = [], {}, {}
    position, brackets = 0, 0
    while position < len(tokens):
        token = tokens[position]
        end = position + 1
        if token.kind == "name":
            if end < len(tokens) and tokens[end].text == "(" and tokens[end].kind == "operator":
                depth = 0
                while end < len(tokens):
                    if tokens[end].kind == "operator":
                        depth += {"(": 1, ")": -1}.get(tokens[end].text, 0)
                    end += 1
                    if depth == 0:
                        break
            variable = tokens[position:end]
            name = written.setdefault(_written(variable), f"variable{len(written)}")
            placeholders[name] = variable
            parts.append(name)
        else:
            if token.text in (",", "//"):
                raise ValueError(f"The formula {formula!r} has a misplaced {token.text!r}")
            if token.kind == "number" and (position == 0 or tokens[position - 1].text != "**"):
                # R applies 0 and 1 to the whole formula, wherever they are written.
                around = tokens[max(0, position - 1):position] + tokens[end:end + 1]
                if brackets or any(near.text not in ("+", "-") for near in around):
                    raise ValueError(
                        f"The formula {formula!r} has a number inside a term or brackets. Write "
                        "'0 +' or '- 1' as a term of its own, outside brackets, and use I() for "
                        "arithmetic")
            brackets += {"(": 1, ")": -1}.get(token.text, 0)
            parts.append(token.text)
        position = end
    return " ".join(parts), placeholders


def _terms(operators: str, formula: str) -> tuple[bool, list[tuple[int, ...]]]:
    """Expand the operators. Return the intercept and the variables of each term."""
    try:
        from formulaic import Formula
        from formulaic.errors import FormulaicError
    except ImportError as error:
        raise ImportError(
            "Formulas need the optional package formulaic. Install it with "
            "pip install \"saturna[formula]\", or pass a design matrix"
        ) from error
    try:
        found = [[factor.expr for factor in term.factors] for term in Formula(f"~ {operators}")]
    except (FormulaicError, AttributeError, TypeError, ValueError) as error:
        raise ValueError(f"The formula {formula!r} cannot be read; it can use variables, "
                         "0, 1, + - : * / ^ and parentheses, with names such as `my group` "
                         "in backticks") from error
    terms = []
    for factors in found:
        if factors != ["1"]:
            if not all(factor.startswith("variable") for factor in factors):
                raise ValueError(f"The formula {formula!r} has a number inside a term; use I() "
                                 "for arithmetic")
            # R writes the variables of a term in the order of the whole formula.
            terms.append(tuple(sorted(int(factor[8:]) for factor in factors)))
    terms = list(dict.fromkeys(terms))
    return ["1"] in found, sorted(terms, key=len)


def _column(samples: pd.DataFrame, name: str) -> pd.Series:
    count = list(samples.columns).count(name)
    if count != 1:
        problem = "is not a column" if count == 0 else "is the name of several columns"
        raise ValueError(f"{name!r} {problem} of the sample table; its columns are "
                         f"{listed(list(samples.columns))}")
    column = samples[name]
    missing = column.isna().to_numpy()
    if missing.any():
        raise ValueError(f"{name!r} is missing for samples {listed(list(samples.index[missing]))}; "
                         "fill the values in, or remove these samples from the table and counts")
    return column


def _is_logical(column: pd.Series) -> bool:
    if pd.api.types.is_bool_dtype(column.dtype):
        return True
    return column.dtype == object and all(isinstance(x, (bool, np.bool_)) for x in column)


def _is_numeric(column: pd.Series) -> bool:
    return (pd.api.types.is_numeric_dtype(column.dtype)
            and not pd.api.types.is_complex_dtype(column.dtype)
            and not _is_logical(column))


def _categories(column: pd.Series, name: str, source: str) -> Variable:
    """Return codes and levels. Without explicit categories, the levels are sorted."""
    text = False
    if isinstance(column.dtype, pd.CategoricalDtype):
        levels = list(column.cat.categories)
        codes = column.cat.codes.to_numpy()
    else:
        values = column.tolist()
        text = all(isinstance(value, str) for value in values)
        if not (text or _is_logical(column) or _is_numeric(column)):
            raise ValueError(f"{source!r} has values that are not text, numbers or True/False; "
                             "convert the column first")
        levels = sorted(set(values))
        position = {level: code for code, level in enumerate(levels)}
        codes = np.array([position[value] for value in values])
    names = tuple(_level_text(level) for level in levels)
    if len(set(names)) != len(names):
        raise ValueError(f"{source!r} has different categories with the same text")
    if len(names) < 2:
        raise ValueError(f"{source!r} has only one category, so it cannot be used in a formula")
    return Variable(name, codes, levels=names, source=source, sorted_text=text)


def _poly(values: NDArray, degree: int) -> NDArray:
    """Orthogonal polynomials of degree 1 and up, scaled to unit length as in R's poly."""
    powers = np.vander(values - values.mean(), degree + 1, increasing=True)
    q, r = np.linalg.qr(powers)
    return q[:, 1:] * np.sign(np.diag(r))[1:]


def _numeric(tokens: list[Token], samples: pd.DataFrame, name: str) -> Variable:
    """Compute a function call such as log(age) or poly(age, 2)."""
    what = f"{name!r}"
    tree, names = parse(tokens, what)
    suffixes = ("",)

    def variable(placeholder):
        column = _column(samples, names[placeholder])
        if not _is_numeric(column):
            raise ValueError(f"{what} needs numbers, but {names[placeholder]!r} is not numeric")
        return column.to_numpy(dtype=float)

    def call(node):
        function = names.get(node.func.id) if isinstance(node.func, ast.Name) else None
        if function == "poly" and node is tree and len(node.args) == 2 and not node.keywords:
            return polynomial(node)
        if (function not in (*FUNCTIONS, "scale") or len(node.args) != 1 or node.keywords):
            raise ValueError(f"{what} is not supported; formulas can use {SUPPORTED}, with one "
                             "argument, or two for poly(x, degree). Add other variables to the "
                             "sample table")
        value = visit(node.args[0])
        if function != "scale":
            return FUNCTIONS[function](value)
        if np.ndim(value) == 0:
            raise ValueError(f"{what} has no variable")
        return (value - value.mean()) / value.std(ddof=1)

    def polynomial(node):
        nonlocal suffixes
        value, degree = visit(node.args[0]), visit(node.args[1])
        if np.ndim(value) == 0 or np.ndim(degree) or degree < 1 or degree != int(degree):
            raise ValueError(f"{what} needs a variable and a positive whole degree")
        if not np.all(np.isfinite(value)) or len(np.unique(value)) <= degree:
            raise ValueError(f"{what} needs finite values and more distinct ones than its degree")
        if degree > 1:
            suffixes = tuple(str(i + 1) for i in range(int(degree)))
        return _poly(value, int(degree))

    def visit(node):
        return evaluate(node, variable, OPERATORS, what, call)

    with np.errstate(all="ignore"):
        try:
            values = np.asarray(visit(tree), dtype=float)
        except (ArithmeticError, RecursionError) as error:
            raise ValueError(f"{what} cannot be computed: {error}") from None
    if values.ndim == 0:
        raise ValueError(f"{what} has no variable")
    values = values.reshape(len(samples), -1)
    bad = ~np.isfinite(values).all(axis=1)
    if bad.any():
        raise ValueError(f"{what} is not finite for samples {listed(list(samples.index[bad]))}")
    return Variable(name, values, suffixes)


def _variable(tokens: list[Token], samples: pd.DataFrame) -> Variable:
    name = _written(tokens)
    if len(tokens) == 1:
        source = tokens[0].text
        column = _column(samples, source)
        if not _is_numeric(column):
            return _categories(column, name, source)
        values = column.to_numpy(dtype=float)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{source!r} has infinite values")
        return Variable(name, values[:, None])
    if tokens[0].text == "factor":
        if len(tokens) != 4 or tokens[2].kind != "name":
            raise ValueError(f"{name!r} is not supported; factor() takes one column. Set the "
                             "order of the categories with pandas.Categorical")
        column = _column(samples, tokens[2].text)
        if isinstance(column.dtype, pd.CategoricalDtype):
            # Like R's factor(), which a bare variable does not go through.
            column = column.cat.remove_unused_categories()
        return _categories(column, name, tokens[2].text)
    return _numeric(tokens, samples, name)


def _full_coding(
    intercept: bool, terms: list[tuple[int, ...]], variables: list[Variable]
) -> set[tuple[int, int]]:
    """Return the (term, variable) pairs with a column for every level, as in R.

    A category is coded against its reference level if the other variables of its term
    occur together in an earlier term. Without an intercept, the first category of the
    formula has all its levels.
    """
    full = set()
    for row, term in enumerate(terms):
        for index in term:
            rest = set(term) - {index}
            if variables[index].levels is not None and rest and not any(
                    rest <= set(earlier) for earlier in terms[:row]):
                full.add((row, index))
    if not intercept:
        categories = [(row, index) for row, term in enumerate(terms) for index in term
                      if variables[index].levels is not None]
        full.update(categories[:1])
    return full


def _columns(variable: Variable, full: bool) -> tuple[list[str], NDArray]:
    if variable.levels is None:
        return [variable.name + suffix for suffix in variable.suffixes], variable.values
    first = 0 if full else 1
    names = [variable.name + level for level in variable.levels[first:]]
    return names, (variable.values[:, None] == np.arange(first, len(variable.levels))).astype(float)


def _language_order(level: str) -> tuple:
    """Sort key close to an English R session: punctuation, digits, then letters.

    Accents and case only decide between texts that are otherwise equal.
    """
    key = []
    for char in unicodedata.normalize("NFKD", level.casefold()):
        if char.isalnum():
            key.append((1 if char.isdigit() else 2, char))
        elif not unicodedata.combining(char):
            place = PUNCTUATION.find(char)
            key.append((0, chr(place if place >= 0 else ord(char))))
    return key, level.swapcase()


def _notes(variable: Variable, reference: str | None) -> list[str]:
    notes = []
    used = set(variable.values.tolist())
    empty = [level for code, level in enumerate(variable.levels) if code not in used]
    if empty:
        notes.append(f"{variable.source!r} has categories without samples: {listed(empty)}. "
                     "Remove them with .cat.remove_unused_categories()")
    if variable.sorted_text and reference is not None:
        other = min(variable.levels, key=_language_order)
        if other != reference:
            notes.append(
                f"The reference level of {variable.source!r} is {reference!r}, because text is "
                f"sorted by character code. R may use {other!r}, which changes the sign of "
                "effects. Set the order with pandas.Categorical")
    return notes


def model_matrix(formula: str, samples: pd.DataFrame) -> Design:
    """Return the design matrix of a one-sided R formula, with R's names and column order."""
    operators, placeholders = _split(formula)
    intercept, terms = _terms(operators, formula)
    used = {index for term in terms for index in term}
    variables = [_variable(tokens, samples) if index in used else None
                 for index, tokens in enumerate(placeholders.values())]
    full = _full_coding(intercept, terms, variables)
    names = [INTERCEPT] if intercept else []
    blocks = [np.ones((len(samples), 1))] if intercept else []
    for row, term in enumerate(terms):
        term_names, block = [""], np.ones((len(samples), 1))
        for index in term:
            new_names, new = _columns(variables[index], (row, index) in full)
            # The first variable of a term varies fastest.
            term_names = [f"{old}:{name}" if old else name for name in new_names
                          for old in term_names]
            block = (new[:, :, None] * block[:, None, :]).reshape(len(samples), -1)
        names += term_names
        blocks.append(block)
    if not names:
        raise ValueError(f"The formula {formula!r} has no terms")
    references, notes = {}, []
    for index in sorted(used):
        variable = variables[index]
        if variable.levels is None:
            continue
        coded = any(index in term and (row, index) not in full for row, term in enumerate(terms))
        references[variable.name] = variable.levels[0] if coded else None
        notes += _notes(variable, references[variable.name])
    matrix = pd.DataFrame(np.hstack(blocks), index=samples.index, columns=names)
    return Design(matrix, references, notes)

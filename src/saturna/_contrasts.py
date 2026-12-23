# SPDX-License-Identifier: GPL-3.0-or-later
"""Turn contrasts given as numbers, labelled tables or text into numeric vectors."""

import ast
import operator
from collections.abc import Mapping

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike, NDArray

from ._expressions import evaluate, parse, tokenize
from ._labels import check_names, listed, matching_order


def _multiply(left, right):
    if np.ndim(left) and np.ndim(right):
        raise ValueError("two coefficients cannot be multiplied")
    return left * right


def _divide(left, right):
    if np.ndim(right):
        raise ValueError("a coefficient cannot be a divisor")
    if right == 0:
        raise ValueError("division by zero")
    return left / right


def _add(left, right):
    if np.ndim(left) != np.ndim(right):
        raise ValueError("a number cannot be added to a coefficient")
    return left + right


def _subtract(left, right):
    return _add(left, operator.neg(right))


OPERATORS = {ast.Add: _add, ast.Sub: _subtract, ast.Mult: _multiply, ast.Div: _divide}


def parse_contrast(text: str, names: tuple[str, ...]) -> NDArray[np.float64]:
    """Return the weight of each coefficient in text such as "(B + C)/2 - A".

    Text that is exactly a coefficient name means that coefficient. Elsewhere, names with
    characters other than letters, digits, "." and "_" must be in backticks.
    """
    if text in names:
        return np.eye(len(names))[names.index(text)]
    what = f"Contrast {text!r}"
    try:
        tree, placeholders = parse(tokenize(text, "contrast"), what)
    except ValueError as error:
        raise ValueError(f"{error}. Put names with punctuation in backticks, for example "
                         "`groupB:batchx`") from None

    def coefficient(placeholder):
        name = placeholders[placeholder]
        if name not in names:
            raise ValueError(f"{name!r} is not a coefficient; the coefficients are "
                             f"{listed(names)}. Put names with punctuation in backticks")
        return np.eye(len(names))[names.index(name)]

    try:
        vector = evaluate(tree, coefficient, OPERATORS, "the text")
    except (ValueError, OverflowError, RecursionError) as error:
        raise ValueError(f"{what}: {error}") from None
    if not np.ndim(vector):
        raise ValueError(f"{what} names no coefficient")
    return vector


def _names_or_numbers(labels) -> list:
    """Labels as text, but 0, 1, 2, ... as numbers if that is what all of them are."""
    labels = [label if pd.api.types.is_scalar(label) and pd.isna(label) else str(label)
              for label in labels]
    return list(range(len(labels))) if labels == [str(i) for i in range(len(labels))] else labels


def _in_order(contrast, names):
    """Match the index of a Series or DataFrame to the coefficient names."""
    source, target = _names_or_numbers(contrast.index), _names_or_numbers(names)
    if target == list(range(len(names))):
        # The design had no names, so its coefficients are called "0", "1", ...
        numbers = {str(i): i for i in target}
        source = [numbers.get(label, label) for label in source]
    order = matching_order(source, target, "Contrast index", "the fitted coefficients",
                           "coefficient")
    return contrast if order is None else contrast.iloc[order]


def _vector(contrast: ArrayLike | pd.Series | str, names: tuple[str, ...]) -> NDArray[np.float64]:
    if isinstance(contrast, str):
        vector = parse_contrast(contrast, names)
    else:
        if isinstance(contrast, pd.Series):
            contrast = _in_order(contrast, names)
        vector = np.asarray(contrast, dtype=float)
    if vector.shape != (len(names),) or not np.all(np.isfinite(vector)):
        raise ValueError("contrast must be a finite vector matching the fitted coefficients")
    if not np.any(vector != 0):
        raise ValueError("An all-zero contrast is not a statistical test")
    return vector


def _is_texts(contrast) -> bool:
    return (isinstance(contrast, (list, tuple)) and len(contrast) > 0
            and all(isinstance(item, str) for item in contrast))


def read_contrasts(
    contrast, names: tuple[str, ...]
) -> NDArray[np.float64] | dict[str, NDArray[np.float64]]:
    """Return one vector for a single contrast, or vectors by name for several."""
    if isinstance(contrast, pd.DataFrame):
        contrast = _in_order(contrast, names)
        labels = list(contrast.columns)
        values = [contrast.iloc[:, column].to_numpy() for column in range(len(labels))]
    elif isinstance(contrast, Mapping):
        labels, values = list(contrast), list(contrast.values())
        if any(np.ndim(value) == 0 and not isinstance(value, str) for value in values):
            raise ValueError("A dict of contrasts needs a vector, Series or text for each name; "
                             "use a pandas Series for the weights of one contrast")
    elif _is_texts(contrast):
        labels = values = list(contrast)
    else:
        return _vector(contrast, names)
    if not labels:
        raise ValueError("No contrasts were given")
    check_names(labels, "Contrasts", "contrast")
    labels = [str(label) for label in labels]
    check_names(labels, "Contrasts", "contrast")
    vectors = {}
    for label, value in zip(labels, values, strict=True):
        try:
            vectors[label] = _vector(value, names)
        except (TypeError, ValueError) as error:
            prefix = "" if isinstance(value, str) and label == value else f"Contrast {label!r}: "
            raise ValueError(f"{prefix}{error}") from error
    return vectors

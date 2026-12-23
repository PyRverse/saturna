# SPDX-License-Identifier: GPL-3.0-or-later
"""Read arithmetic written as text, for formulas and contrasts, without evaluating it.

Names are replaced by placeholders before Python's ast module parses the text. They can
therefore contain any character, and nothing in the text can be run as code.
"""

import ast
import re
from collections.abc import Callable
from typing import Any, NamedTuple

TOKEN = re.compile(r"""
    (?P<space>\s+)
  | `(?P<quoted>(?:[^`]|``)+)`
  | (?P<number>(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?(?![\w.]))
  | (?P<name>(?:[^\W\d]|\.(?!\d))[\w.]*)
  | (?P<operator>\*\*|//|[-+*/^:(),])
""", re.VERBOSE)


class Token(NamedTuple):
    kind: str
    text: str


def tokenize(text: str, what: str) -> list[Token]:
    """Split text into names, numbers and operators. Backticks quote a name."""
    tokens, position = [], 0
    while position < len(text):
        match = TOKEN.match(text, position)
        if match is None:
            raise ValueError(
                f"Cannot read {what} {text!r} at {text[position:position + 12]!r}"
            )
        kind, value = match.lastgroup, match[match.lastgroup]
        if kind == "quoted":
            tokens.append(Token("name", value.replace("``", "`")))
        elif kind != "space":
            tokens.append(Token(kind, "**" if value == "^" else value))
        position = match.end()
    return tokens


def parse(tokens: list[Token], what: str) -> tuple[ast.expr, dict[str, str]]:
    """Return the syntax tree, with placeholders for names, and what they stand for."""
    names: dict[str, str] = {}
    source = []
    for token in tokens:
        if token.kind == "name":
            placeholder = f"name{len(names)}"
            names[placeholder] = token.text
            source.append(placeholder)
        else:
            source.append(token.text)
    try:
        return ast.parse(" ".join(source), mode="eval").body, names
    except (SyntaxError, ValueError, RecursionError, MemoryError):
        raise ValueError(f"{what} is not a complete arithmetic expression") from None


def evaluate(
    node: ast.expr, name: Callable[[str], Any], operators: dict[type, Callable],
    what: str, call: Callable[[ast.Call], Any] | None = None,
) -> Any:
    """Compute a syntax tree from names, numbers and the given operators only."""
    def visit(node):
        if isinstance(node, ast.Name):
            return name(node.id)
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            value = float(node.value)
            if value == float("inf"):
                raise OverflowError("a number is too large")
            return value
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.UAdd):
            return visit(node.operand)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -visit(node.operand)
        if isinstance(node, ast.BinOp) and type(node.op) in operators:
            return operators[type(node.op)](visit(node.left), visit(node.right))
        if isinstance(node, ast.Call) and call is not None:
            return call(node)
        raise ValueError(f"{what} contains something that is not supported there")

    return visit(node)

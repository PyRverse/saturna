# SPDX-License-Identifier: GPL-3.0-or-later
"""Match labelled tables by name, so that a different row order cannot change a result."""

from collections.abc import Hashable, Sequence
from typing import TypeVar

import pandas as pd

SHOWN = 5
Table = TypeVar("Table", pd.Series, pd.DataFrame)


def listed(labels: Sequence[Hashable]) -> str:
    """Return the first few labels for an error message."""
    text = ", ".join(repr(label) for label in labels[:SHOWN])
    return text if len(labels) <= SHOWN else f"{text} and {len(labels) - SHOWN} more"


def _is_missing(label: Hashable) -> bool:
    parts = label if isinstance(label, tuple) else (label,)
    return any(bool(pd.isna(part)) for part in parts)


def check_names(labels: Sequence[Hashable], source: str, kind: str) -> None:
    """Raise unless every label is present and used once."""
    if set(map(type, labels)) <= {str, int} and len(set(labels)) == len(labels):
        return  # the usual case, without looking at each label
    missing = [row for row, label in enumerate(labels) if _is_missing(label)]
    if missing:
        raise ValueError(f"{source}: missing {kind} labels at positions {listed(missing)}")
    seen: set[Hashable] = set()
    repeated: dict[Hashable, None] = {}
    for label in labels:
        if label in seen:
            repeated[label] = None
        seen.add(label)
    if repeated:
        raise ValueError(
            f"{source}: {kind} labels must be unique; repeated: {listed(list(repeated))}"
        )


def matching_order(
    labels: Sequence[Hashable], target: Sequence[Hashable],
    source: str, target_source: str, kind: str,
) -> list[int] | None:
    """Return the positions that put labels in the order of target, or None if they are.

    pandas numbers rows 0, 1, 2, ... if it is given no names. Such labels may be mere
    positions, so they are accepted only next to the same labels in the same order.
    """
    labels, target = list(labels), list(target)
    check_names(labels, source, kind)
    check_names(target, target_source, kind)
    if labels == target:
        return None
    unnamed = [name for name, values in ((source, labels), (target_source, target))
               if values == list(range(len(values)))]
    position = {label: row for row, label in enumerate(labels)}
    absent = [label for label in target if label not in position]
    known = set(target)
    unknown = [label for label in labels if label not in known]
    if not absent and not unknown and not unnamed:
        return [position[label] for label in target]
    if absent or unknown:
        message = f"The {kind} labels of {source} and {target_source} differ"
        if absent:
            message += f"; only in {target_source}: {listed(absent)}"
        if unknown:
            message += f"; only in {source}: {listed(unknown)}"
    else:
        message = f"The {kind} labels of {source} and {target_source} are in a different order"
    if unnamed:
        message += (f". The labels of {unnamed[0]} are 0, 1, 2, ... and may be row numbers "
                    "instead of names. Give both the same names, or pass a plain array if the "
                    "order is already right")
    raise ValueError(message)


def match_rows(
    table: Table, target: Sequence[Hashable], source: str, target_source: str, kind: str
) -> Table:
    """Return the rows of a table in the order of target; see matching_order."""
    order = matching_order(table.index, target, source, target_source, kind)
    return table if order is None else table.iloc[order]

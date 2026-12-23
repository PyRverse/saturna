# SPDX-License-Identifier: GPL-3.0-or-later
"""Read and check a count table given as an array, a DataFrame or a SciPy sparse matrix."""

from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike, NDArray
from scipy import sparse

EXACT = 2**53  # every whole number up to this size is exact in float64
Counts = ArrayLike | pd.DataFrame | sparse.spmatrix | sparse.sparray
Matrix = NDArray[np.float64] | Any  # Any: a sparse matrix in CSR format
NOT_FINITE = "counts must be finite and nonnegative; missing values are unsupported"


def _is_real(kind: type) -> bool:
    return (issubclass(kind, (int, float, np.integer, np.floating))
            and not issubclass(kind, (bool, np.bool_)))


def _one_by_one(original: NDArray) -> NDArray[np.float64]:
    """Convert Python objects, or raise for the first one that is not an exact number."""
    for value in original.flat:
        if not _is_real(type(value)):
            raise ValueError("counts must contain real numbers, without booleans or strings")
        if isinstance(value, (int, np.integer)):
            try:
                converted = float(value)
            except OverflowError as error:
                raise ValueError("Integer count exceeds float64 precision") from error
            if not np.isfinite(converted) or int(converted) != int(value):
                raise ValueError("Integer count exceeds float64 precision")
    return original.astype(float)


def _from_objects(original: NDArray) -> NDArray[np.float64]:
    if all(_is_real(kind) for kind in set(map(type, original.ravel()))):
        try:
            values = original.astype(float)
        except OverflowError:
            return _one_by_one(original)
        if not np.any(np.abs(values) >= EXACT):
            return values
    return _one_by_one(original)


def _is_exact(array: NDArray) -> bool:
    """Whether the type and range of a numeric array rule out rounding in float64."""
    if array.dtype.kind == "f":
        return True
    return array.dtype.kind in "iu" and (
        not array.size or (int(array.max()) <= EXACT and int(array.min()) >= -EXACT))


def _convert(array: NDArray) -> NDArray[np.float64]:
    return array.astype(float, copy=False) if _is_exact(array) else _from_objects(
        array.astype(object))


def _dense(counts) -> NDArray[np.float64]:
    if isinstance(counts, pd.DataFrame):
        # Converting mixed columns together would round large integers before the check.
        kinds = set(counts.dtypes)
        if all(isinstance(kind, np.dtype) and kind.kind in "fiu" for kind in kinds) and all(
            _is_exact(counts.loc[:, (counts.dtypes == kind).to_numpy()].to_numpy())
            for kind in kinds
        ):
            return counts.to_numpy(dtype=float)
        return _from_objects(counts.to_numpy(dtype=object))
    if isinstance(counts, np.ndarray):
        if np.ma.is_masked(counts):
            raise ValueError(NOT_FINITE)
        return _convert(np.asarray(counts))  # np.matrix and masked arrays index differently
    return _from_objects(np.asarray(counts, dtype=object))


def read_counts(counts: Counts) -> Matrix:
    """Convert to float64 and reject anything that is not an exact, real count.

    A sparse matrix stays sparse, in CSR format; the caller makes parts of it dense.
    """
    if sparse.issparse(counts):
        if counts.ndim != 2:
            raise ValueError("counts must be a nonempty transcript-by-sample matrix")
        values = sparse.csr_array(counts, copy=True)
        values.data = _convert(values.data)
        values.sum_duplicates()
        stored = values.data
    else:
        values = _dense(counts)
        stored = values
    if values.ndim != 2 or 0 in values.shape:
        raise ValueError("counts must be a nonempty transcript-by-sample matrix")
    # A missing value makes both comparisons false.
    if stored.size and not (stored.min() >= 0 and stored.max() < np.inf):
        raise ValueError(NOT_FINITE)
    return values


def dense_rows(values: Matrix, rows: NDArray) -> NDArray[np.float64]:
    """Return the chosen rows as an ordinary array."""
    part = values[rows]
    return part.toarray() if sparse.issparse(part) else part

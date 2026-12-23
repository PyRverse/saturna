# SPDX-License-Identifier: GPL-3.0-or-later
# filter_transcripts follows filterByExpr of edgeR (GPL >= 2); see NOTICE.md.
"""Choose transcripts with enough reads to be tested."""

import warnings

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike, NDArray
from scipy import sparse

from ._counts import Counts, Matrix, read_counts
from ._design import model_matrix
from ._labels import check_names, match_rows

TOLERANCE = 1e-14  # edgeR's allowance for rounding in total counts
RANK_TOLERANCE = 1e-7  # R's qr


def _largest_leverage(design: NDArray) -> float:
    """Largest diagonal element of the hat matrix. An intercept is added, as in R's hat."""
    design = np.column_stack([np.ones(len(design)), design])
    size = np.linalg.norm(design, axis=0)
    left, values, _ = np.linalg.svd(design[:, size > 0] / size[size > 0], full_matrices=False)
    basis = left[:, values > RANK_TOLERANCE * values[0]]
    return float(np.max(np.sum(basis**2, axis=1)))


def _group_labels(group, samples: int) -> NDArray:
    labels = np.asarray(group, dtype=object)
    if labels.shape != (samples,) or pd.isna(labels).any():
        raise ValueError("group must have one nonmissing label per sample")
    return labels


def _sums(values: Matrix, axis: int) -> NDArray[np.float64]:
    """Add in extended precision where the machine has it, as R's colSums and rowSums do."""
    if not sparse.issparse(values):
        return values.sum(axis=axis, dtype=np.longdouble).astype(float)
    entries = values.tocoo()
    sums = np.zeros(values.shape[1 - axis], dtype=np.longdouble)
    np.add.at(sums, entries.col if axis == 0 else entries.row, entries.data)
    return sums.astype(float)


def _library_sizes(values: Matrix, given) -> NDArray[np.float64]:
    if given is None:
        sizes = _sums(values, axis=0)
    else:
        sizes = np.asarray(given, dtype=float)
        if sizes.shape != (values.shape[1],) or not np.all(np.isfinite(sizes)):
            raise ValueError("library_sizes must have one finite number per sample")
    if np.any(sizes <= 0):
        raise ValueError(f"Library sizes must be positive; samples at positions "
                         f"{np.flatnonzero(sizes <= 0).tolist()} have no reads")
    return sizes


def filter_transcripts(
    counts: Counts, *,
    group: ArrayLike | pd.Series | None = None,
    design: ArrayLike | pd.DataFrame | str | None = None,
    samples: pd.DataFrame | None = None,
    library_sizes: ArrayLike | pd.Series | None = None,
    min_count: float = 10, min_total_count: float = 15, large_n: float = 10,
    min_prop: float = 0.7,
) -> pd.Series | NDArray[np.bool_]:
    """Say which transcripts have enough reads, by the rule of edgeR's filterByExpr.

    A transcript is kept if it has at least min_count reads, scaled to the median library
    size, in enough samples, and at least min_total_count reads in all. "Enough samples" is
    the size of the smallest group. Above large_n samples only the share min_prop of the
    rest is needed.

    Give either group, with one label per sample, or design, a matrix or a formula with
    its table samples. With a design, one over the largest leverage takes the place of the
    group size. Without both, all samples are one group, with a warning. Labelled tables
    are matched to a DataFrame of counts by name.

    The result has True for each transcript to keep, as a Series if counts is a DataFrame.
    Use it as counts[keep]. Filter before fitting, because gene totals then only include
    the transcripts that stay. Genes left with one transcript need no extra step: fit_dtu
    gives them the status "single_transcript".
    """
    values = read_counts(counts)
    count = values.shape[1]
    for name, value in (("min_count", min_count), ("min_total_count", min_total_count),
                        ("large_n", large_n), ("min_prop", min_prop)):
        if not np.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be a finite number of at least zero")
    if group is not None and design is not None:
        raise ValueError("Give group or design, not both")
    if isinstance(design, str) != (samples is not None):
        raise ValueError("samples is needed with a formula, and only then")
    if samples is not None and not isinstance(samples, pd.DataFrame):
        raise ValueError("samples must be a DataFrame with one row per sample")
    if isinstance(counts, pd.DataFrame):
        def matched(table, source):
            if not isinstance(table, (pd.Series, pd.DataFrame)):
                return table
            return match_rows(table, counts.columns, source, "the counts", "sample")

        check_names(counts.index, "Count rows", "transcript")
        group, design = matched(group, "group"), matched(design, "the design")
        samples = matched(samples, "the sample table")
        library_sizes = matched(library_sizes, "library_sizes")

    if group is not None:
        needed = float(pd.Series(_group_labels(group, count)).value_counts().min())
    elif design is not None:
        if isinstance(design, str):
            if len(samples) != count:
                raise ValueError(f"The sample table has {len(samples)} rows for "
                                 f"{count} count columns")
            design = model_matrix(design, samples).matrix
        matrix = np.asarray(design, dtype=float)
        if matrix.ndim != 2 or matrix.shape[0] != count or not np.all(np.isfinite(matrix)):
            raise ValueError("design must be a finite sample-by-coefficient matrix")
        needed = 1 / _largest_leverage(matrix)
    else:
        warnings.warn("No group or design was given, so all samples count as one group",
                      UserWarning, stacklevel=2)
        needed = float(count)
    if needed > large_n:
        needed = large_n + (needed - large_n) * min_prop
    # A leverage is only exact to about 15 digits, and 3.0000000000001 must not mean 4.
    needed -= 1e-9

    sizes = _library_sizes(values, library_sizes)
    # The order of the operations is edgeR's, so that a count exactly at the limit is
    # treated the same way.
    cutoff = min_count / float(np.median(sizes)) * 1e6
    if sparse.issparse(values):
        entries = values.tocoo()
        enough = entries.data * 1e6 / sizes[entries.col] >= cutoff
        reached = np.bincount(entries.row[enough], minlength=values.shape[0])
        if cutoff == 0:
            reached[:] = count
    else:
        reached = np.count_nonzero(values * 1e6 / sizes >= cutoff, axis=1)
    keep = (reached >= needed) & (_sums(values, axis=1) >= min_total_count - TOLERANCE)
    return pd.Series(keep, index=counts.index) if isinstance(counts, pd.DataFrame) else keep

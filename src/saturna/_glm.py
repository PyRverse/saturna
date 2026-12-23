# SPDX-License-Identifier: GPL-3.0-or-later
"""Batched quasi-binomial fitting by iteratively reweighted least squares.

Starting values, the clamped logit link, the stopping rule and the order in which
redundant columns are dropped follow R's glm, as called by satuRn 1.20.0.
"""

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray
from scipy.special import expit

from ._counts import Matrix, dense_rows

EPS = np.finfo(float).eps
RANK_TOLERANCE = 1e-11  # R's glm.fit: min(1e-7, epsilon / 1000)
ETA_LIMIT = 30.0  # R's logit link is constant beyond this linear predictor
ZERO_DISPERSION = 1e-12
CONDITION_LIMIT = 1e8
MAX_GENE_TOTAL = 2**52
R_MAX_ITER = 25
BLOCK_ELEMENTS = 2**21  # float64 values in one block of weighted designs (16 MiB)

OK, REFITTED, ZERO, PARTIAL, DIVERGED = "ok", "refitted", "zero_dispersion", \
    "partially_estimable", "diverged"
SINGLE, NO_READS, TOO_FEW, NOT_CONVERGED = "single_transcript", "no_reads", \
    "too_few_samples", "not_converged"
MISSING = (SINGLE, NO_READS, TOO_FEW, NOT_CONVERGED)


class ModelFitError(ValueError):
    """A transcript model is outside the supported, estimable input contract."""


@dataclass
class PartialFit:
    """A fit whose retained samples do not identify every coefficient.

    Dropped columns have a zero solution. Row j of relations writes dropped column j
    as a combination of the kept ones, which decides whether a contrast is estimable.
    """

    kept: NDArray[np.bool_]
    relations: NDArray[np.float64]
    solution: NDArray[np.float64]
    factor: NDArray[np.float64]


@dataclass
class BatchFit:
    """Fits in input row order. Rows in `partial` are missing from the first two arrays."""

    coefficients: NDArray[np.float64]
    factor: NDArray[np.float64]
    dispersion: NDArray[np.float64]
    residual_df: NDArray[np.float64]
    iterations: NDArray[np.int64]
    status: NDArray[np.str_]
    partial: dict[int, PartialFit] = field(default_factory=dict)
    errors: dict[int, str] = field(default_factory=dict)


def independent_columns(matrix: NDArray) -> tuple[NDArray[np.bool_], NDArray[np.float64]]:
    """Keep the first linearly independent columns, as R's pivoted QR does.

    Returns the kept columns and, for each dropped column, its coefficients on them.
    """
    n, p = matrix.shape
    norms = np.sqrt(np.sum(matrix**2, axis=0))
    scaled = matrix / np.where(norms > 0, norms, 1)
    kept = np.zeros(p, dtype=bool)
    basis = np.empty((n, 0))
    for j in range(p):
        residual = scaled[:, j].copy()
        for _ in range(2):
            residual -= basis @ (basis.T @ residual)
        size = np.linalg.norm(residual)
        if norms[j] > 0 and size >= RANK_TOLERANCE and basis.shape[1] < n:
            kept[j] = True
            basis = np.column_stack([basis, residual / size])
    relations = np.zeros((p, p))
    if not kept.all() and kept.any():
        weights = np.linalg.lstsq(scaled[:, kept], scaled[:, ~kept], rcond=None)[0].T
        weights[np.abs(weights) < 1e-9] = 0  # rounding noise, not a dependence
        relations[np.ix_(~kept, kept)] = (
            weights * norms[~kept][:, None] / norms[kept][None, :]
        )
    return kept, relations


def is_estimable(contrast: NDArray, kept: NDArray, relations: NDArray) -> bool:
    """Whether the contrast has the same value in every solution of the redundant design."""
    terms = relations * contrast
    mismatch = np.abs(contrast - terms.sum(axis=1))
    size = np.abs(contrast) + np.abs(terms).sum(axis=1)
    return bool(np.all(mismatch[~kept] <= 1e-8 * size[~kept]))


def solve_lower_transposed(factor: NDArray, right: NDArray) -> NDArray:
    """Solve factor' x = right for stacked upper-triangular factors and vectors."""
    x = np.empty(right.shape)
    for j in range(factor.shape[-1]):
        done = np.einsum("mi,mi->m", factor[:, :j, j], x[:, :j])
        x[:, j] = (right[:, j] - done) / factor[:, j, j]
    return x


def _solve_upper(factor: NDArray, right: NDArray) -> NDArray:
    """Solve factor x = right for stacked upper-triangular factors and matrices."""
    x = np.empty(right.shape)
    for j in reversed(range(factor.shape[-1])):
        done = np.einsum("mi,mik->mk", factor[:, j, j + 1:], x[:, j + 1:])
        x[:, j] = (right[:, j] - done) / factor[:, j, j, None]
    return x


def covariance(factor: NDArray) -> NDArray[np.float64]:
    """Inverse crossproduct (factor' factor)^-1 of stacked triangular factors."""
    p = factor.shape[-1]
    inverse = _solve_upper(factor, np.broadcast_to(np.eye(p), factor.shape))
    return inverse @ np.swapaxes(inverse, 1, 2)


def _weighted_least_squares(design, root, response) -> tuple[NDArray, NDArray]:
    q, factor = np.linalg.qr(design[None] * root[:, :, None])
    right = np.einsum("mnp,mn->mp", q, response * root)
    return _solve_upper(factor, right[:, :, None])[:, :, 0], factor


def _link(eta: NDArray) -> tuple[NDArray, NDArray]:
    """Mean and derivative of R's logit link, constant beyond +-ETA_LIMIT."""
    odds = np.exp(np.clip(eta, -ETA_LIMIT, ETA_LIMIT))
    slope = np.where(np.abs(eta) > ETA_LIMIT, EPS, odds / (1 + odds) ** 2)
    odds = np.where(eta < -ETA_LIMIT, EPS, np.where(eta > ETA_LIMIT, 1 / EPS, odds))
    return odds / (1 + odds), slope


def _plain_link(eta: NDArray, total: NDArray) -> tuple[NDArray, NDArray]:
    """Unclamped logit link, computed as in 0.1.0rc2 so that rounding near the boundary,
    and with it what is rejected, stays the same. Samples left out get harmless values.
    """
    mean = np.where(total > 0, expit(eta), 0.5)
    return mean, mean * (1 - mean)


def _deviance(y: NDArray, total: NDArray, mean: NDArray) -> NDArray:
    return 2 * np.sum(
        total * (y * np.log(y / mean) + (1 - y) * np.log((1 - y) / (1 - mean))), axis=1
    )


@dataclass
class _Rows:
    beta: NDArray
    factor: NDArray
    dispersion: NDArray
    iterations: NDArray
    converged: NDArray
    errors: dict[int, str]


def _irls(successes, failures, observed, design, max_iter, tolerance, strict) -> _Rows:
    """R's IRLS for many responses. Unobserved samples get zero weight.

    With strict, the link is not clamped, and rows that 0.1.0rc2 rejected stop early and
    are listed in errors.
    """
    m, p = len(successes), design.shape[1]
    total = successes + failures
    y = successes / total
    mean = (successes + 0.5) / (total + 1)
    eta = np.log(mean / (1 - mean))
    total = total * observed
    df = observed.sum(axis=1) - p
    mean, slope = _plain_link(eta, total) if strict else _link(eta)
    previous = _deviance(y, total, mean)
    out = _Rows(np.full((m, p), np.nan), np.full((m, p, p), np.nan), np.full(m, np.nan),
                np.full(m, max_iter), np.zeros(m, dtype=bool), {})
    active = np.arange(m)
    for iteration in range(1, max_iter + 1):
        weights = total * slope**2 / (mean * (1 - mean))
        beta, factor = _weighted_least_squares(
            design, np.sqrt(weights), eta + (y - mean) / slope
        )
        eta = beta @ design.T
        mean, slope = _plain_link(eta, total) if strict else _link(eta)
        deviance = _deviance(y, total, mean)
        converged = np.abs(deviance - previous) / (0.1 + np.abs(deviance)) < tolerance
        broken = ~np.isfinite(deviance) | ~np.isfinite(beta).all(axis=1)
        if strict:
            singular = np.linalg.svd(np.where(np.isfinite(factor), factor, 0), compute_uv=False)
            condition = ~(singular[:, 0] <= CONDITION_LIMIT * singular[:, -1])
            boundary = ((mean <= 0) | (mean >= 1)).any(axis=1)
            for i in np.flatnonzero(condition | boundary | broken):
                out.errors[int(active[i])] = (
                    "Weighted design is too ill-conditioned for this workflow" if condition[i]
                    else "Fitted probabilities reached a numerical boundary"
                )
            broken |= condition | boundary
        finished = converged | broken | (iteration == max_iter)
        if finished.any():
            i = active[finished]
            residuals = (y - mean) / slope
            pearson = np.sum(weights * residuals**2, axis=1)[finished]
            out.beta[i], out.factor[i] = beta[finished], factor[finished]
            out.dispersion[i] = pearson / df[i]
            out.iterations[i] = iteration
            out.converged[i] = (converged & ~broken)[finished]
            keep = ~finished
            active = active[keep]
            if not active.size:
                break
            y, total, eta, mean, slope, deviance = (
                x[keep] for x in (y, total, eta, mean, slope, deviance)
            )
        previous = deviance
    return out


def _halving(successes, failures, observed, design, max_iter) -> _Rows:
    """Newton steps from zero, halved until the deviance falls.

    The added counts keep every observed proportion inside (0, 1), so with a full-rank
    design the deviance has one finite minimum and this descent finds it.
    """
    m, (n, p) = len(successes), design.shape
    successes, failures = successes * observed, failures * observed
    total = successes + failures
    df = observed.sum(axis=1) - p

    def half_deviance(eta, rows):  # up to a constant that does not depend on eta
        return np.sum(successes[rows] * np.logaddexp(0, -eta)
                      + failures[rows] * np.logaddexp(0, eta), axis=1)

    out = _Rows(np.zeros((m, p)), np.full((m, p, p), np.nan), np.full(m, np.nan),
                np.full(m, max_iter), np.zeros(m, dtype=bool), {})
    active = np.arange(m)
    current = half_deviance(np.zeros((m, n)), active)
    for iteration in range(1, max_iter + 1):
        beta = out.beta[active]
        eta = beta @ design.T
        mean = expit(eta)
        weights = total[active] * mean * expit(-eta)
        with np.errstate(divide="ignore", invalid="ignore"):
            response = np.where(weights > 0,
                                (successes[active] - total[active] * mean) / weights, 0)
        step, factor = _weighted_least_squares(design, np.sqrt(weights), response)
        decrement = np.sum(np.einsum("mij,mj->mi", factor, step) ** 2, axis=1)
        scale = 0.1 + np.abs(current)
        usable = np.isfinite(step).all(axis=1)
        length = np.where(usable, 1.0, 0.0)
        for _ in range(60):
            candidate = beta + length[:, None] * np.where(usable[:, None], step, 0)
            value = half_deviance(candidate @ design.T, active)
            worse = ~(value <= current + 1e-12 * scale)
            if not worse.any():
                break
            length[worse] /= 2
        accepted = usable & ~worse
        done = accepted & (length == 1) & (decrement <= 1e-14 * scale)
        beta = np.where(accepted[:, None], candidate, beta)
        out.beta[active], out.factor[active] = beta, factor
        if done.any():
            i = active[done]
            eta = beta[done] @ design.T
            mean = expit(eta)
            variance = total[i] * mean * expit(-eta)
            residuals = np.where(total[i] > 0, successes[i] - total[i] * mean, 0)
            with np.errstate(divide="ignore", invalid="ignore"):
                pearson = np.where(total[i] > 0, residuals**2 / variance, 0)
            out.dispersion[i] = np.sum(pearson, axis=1) / df[i]
            out.factor[i] = np.linalg.qr(design[None] * np.sqrt(variance)[:, :, None], mode="r")
            out.iterations[i] = iteration
            out.converged[i] = True
        keep = accepted & ~done
        active, current = active[keep], value[keep]
        if not active.size:
            break
    return out


def _fit_rows(successes, failures, observed, design, *, max_iter, tolerance, divergent, strict):
    """Fit rows with one full-rank design; returns _Rows and a status for each row."""
    with np.errstate(all="ignore"):
        limit = min(max_iter, R_MAX_ITER) if divergent == "satuRn" else max_iter
        fit = _irls(successes, failures, observed, design, limit, tolerance, strict)
        reach = np.max(np.abs(fit.beta @ design.T) * observed, axis=1)
    # 0.1.0rc2 had no limit on the linear predictor, only on the fitted probability.
    runaway = ~np.isfinite(fit.dispersion) | (~(reach <= ETA_LIMIT) & (not strict))
    status = np.full(len(successes), OK, dtype="U24")
    bad = np.flatnonzero(runaway | ~fit.converged)
    if strict:
        for i in bad:
            fit.errors.setdefault(int(i), (
                "Fitted probabilities reached a numerical boundary" if fit.converged[i] else
                f"Quasi-binomial fitting did not converge within {max_iter} iterations"))
    elif divergent == "satuRn":
        status[bad] = DIVERGED
        status[bad[~np.isfinite(fit.dispersion[bad])]] = NOT_CONVERGED
    elif bad.size:
        with np.errstate(all="ignore"):
            again = _halving(successes[bad], failures[bad], observed[bad], design,
                             max(max_iter, 100))
        for name in ("beta", "factor", "dispersion", "iterations"):
            getattr(fit, name)[bad] = getattr(again, name)
        status[bad] = np.where(again.converged, REFITTED, NOT_CONVERGED)
    zero = (status == OK) & (fit.dispersion <= ZERO_DISPERSION)
    status[zero] = ZERO
    fit.dispersion[zero] = 0  # constant usage; anything left is rounding noise
    if strict:
        for i in np.flatnonzero(zero):
            fit.errors.setdefault(int(i), (
                "residual dispersion is effectively zero; "
                "a perfectly explained model cannot support this inferential workflow"))
    return fit, status


def _looks_full_rank(observed: NDArray, design: NDArray) -> NDArray[np.bool_]:
    """Cheap batched screen; genes that fail it get the exact column check."""
    norms = np.sqrt(observed.astype(float) @ design**2)
    with np.errstate(divide="ignore", invalid="ignore"):
        factor = np.linalg.qr(design[None] * observed[:, :, None], mode="r")
        if factor.shape[1] < design.shape[1]:
            return np.zeros(len(observed), dtype=bool)
        ratio = np.abs(np.einsum("mii->mi", factor)) / norms
    return (ratio > 1e-6).all(axis=1)


def _strict_design_error(design: NDArray) -> str | None:
    p = design.shape[1]
    if len(design) <= p:
        return "insufficient samples"
    if np.linalg.matrix_rank(design) != p:
        return "A gene's retained-sample design is rank deficient"
    if np.linalg.cond(design) > CONDITION_LIMIT:
        return "Design is too ill-conditioned for the supported float64 workflow"
    return None


def _gene_blocks(sizes: NDArray, limit: int):
    """Yield (first gene, last gene, first row, last row) with about limit rows each."""
    ends = np.cumsum(sizes)
    gene = 0
    while gene < len(sizes):
        start = int(ends[gene - 1]) if gene else 0
        stop = max(gene + 1, int(np.searchsorted(ends, start + limit, side="right")))
        yield gene, stop, start, int(ends[stop - 1])
        gene = stop


def fit_transcripts(
    counts: Matrix, genes: NDArray, design: NDArray, *, max_iter: int = 100,
    tolerance: float = 1e-8, divergent: str = "refit", strict: bool = False,
    block_elements: int = BLOCK_ELEMENTS,
) -> BatchFit:
    """Fit every transcript against the other transcripts of its gene.

    genes holds integer codes 0, 1, ... and design must have full column rank. One count
    is added to both categories, and samples without gene counts are left out, as in
    satuRn. Work is done in blocks, so extra memory does not grow with the number of rows.
    """
    m, n = counts.shape
    p = design.shape[1]
    fit = BatchFit(np.full((m, p), np.nan), np.full((m, p, p), np.nan), np.full(m, np.nan),
                   np.full(m, np.nan), np.zeros(m, dtype=np.int64), np.full(m, OK, dtype="U24"))
    order = np.argsort(genes, kind="stable")
    sizes = np.bincount(genes)
    limit = max(1, block_elements // (n * p))
    patterns: dict[bytes, tuple] = {}
    for first, last, start, stop in _gene_blocks(sizes, limit):
        rows = order[start:stop]
        values = dense_rows(counts, rows)
        size = sizes[first:last]
        gene = np.repeat(np.arange(last - first), size)
        totals = np.add.reduceat(values, np.cumsum(size) - size, axis=0)
        if np.any(totals > MAX_GENE_TOTAL):
            raise ValueError("Gene totals exceed the safe float64 count range (2**52)")
        observed = totals > 0
        samples = observed.sum(axis=1)
        single, empty = size == 1, samples == 0
        kept = np.ones((last - first, p), dtype=bool)
        relations = {}
        gene_error: dict[int, str] = {}
        if strict:
            doubtful = np.flatnonzero(~single)
        else:
            doubtful = np.flatnonzero(~single & ~empty & (samples < n))
            doubtful = doubtful[~_looks_full_rank(observed[doubtful], design)]
        for g in doubtful:
            key = observed[g].tobytes()
            if key not in patterns:
                part = design[observed[g]]
                patterns[key] = (_strict_design_error(part) if strict
                                 else independent_columns(part))
            if strict:
                if patterns[key]:
                    gene_error[int(g)] = patterns[key]
            else:
                kept[g], relations[int(g)] = patterns[key]
        rank = kept.sum(axis=1)
        few = ~single & ~empty & (samples <= rank)
        for code, mask in ((SINGLE, single), (NO_READS, empty & ~single), (TOO_FEW, few)):
            fit.status[rows[mask[gene]]] = code
        fit.residual_df[rows] = np.where(single | empty, np.nan, samples - rank)[gene]
        usable = ~(single | empty | few)
        if strict:
            for g in np.flatnonzero(single):
                gene_error[int(g)] = "only one transcript"
            if gene_error:
                usable[list(gene_error)] = False
                for i in np.flatnonzero(np.isin(gene, list(gene_error))):
                    fit.errors[int(rows[i])] = gene_error[int(gene[i])]
        subsets, subset = np.unique(kept, axis=0, return_inverse=True)
        subset = subset.reshape(-1)
        for index, columns in enumerate(subsets):
            chosen = np.flatnonzero((usable & (subset == index))[gene])
            for offset in range(0, len(chosen), limit):
                local = chosen[offset:offset + limit]
                g, target = gene[local], rows[local]
                part, status = _fit_rows(
                    values[local] + 1, totals[g] - values[local] + 1, observed[g],
                    design[:, columns], max_iter=max_iter, tolerance=tolerance,
                    divergent=divergent, strict=strict,
                )
                fit.errors.update({int(target[i]): text for i, text in part.errors.items()})
                fit.status[target] = status
                fit.iterations[target] = part.iterations
                good = status != NOT_CONVERGED
                fit.dispersion[target[good]] = part.dispersion[good]
                if columns.all():
                    fit.coefficients[target[good]] = part.beta[good]
                    fit.factor[target[good]] = part.factor[good]
                    continue
                for i in np.flatnonzero(good):
                    solution, factor = np.zeros(p), np.eye(p)
                    solution[columns] = part.beta[i]
                    factor[np.ix_(columns, columns)] = part.factor[i]
                    row = int(target[i])
                    fit.partial[row] = PartialFit(columns, relations[int(g[i])], solution, factor)
                    if status[i] == OK:
                        fit.status[row] = PARTIAL
    return fit

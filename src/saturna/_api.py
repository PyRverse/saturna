# SPDX-License-Identifier: GPL-3.0-or-later
"""Public bulk DTU APIs with explicit design and sample-alignment checks."""

import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike, NDArray
from scipy.stats import t as student_t

from ._contrasts import read_contrasts
from ._design import model_matrix
from ._empirical import EmpiricalNullError, empirical_pvalues, estimate_empirical_null
from ._glm import (
    CONDITION_LIMIT,
    MISSING,
    OK,
    BatchFit,
    ModelFitError,
    PartialFit,
    covariance,
    fit_transcripts,
    independent_columns,
    is_estimable,
    solve_lower_transposed,
)
from ._labels import check_names, match_rows
from ._moderation import ModerationResult, moderate_variances

NOT_ESTIMABLE = "contrast_not_estimable"


@dataclass(frozen=True)
class DTUFit:
    """Fitted transcript models; each row corresponds to transcript_ids in order.

    status is "ok" for an ordinary fit. docs/support.md lists the other values and
    which of them have missing results. Coefficients that the data of a transcript do
    not identify are missing. If the design has redundant columns, the later ones are
    dropped and named in dropped_coefficients. Their coefficients are missing, and so are
    those of the kept columns they depend on, because the design cannot separate them.

    If the design was a formula, it is kept in formula, and reference_levels gives the
    reference level of each category in it. The level is None for a category that has a
    column for every level, as in "~ 0 + group".
    """

    coefficients: NDArray[np.float64]
    covariance_unscaled: NDArray[np.float64]
    dispersion: NDArray[np.float64]
    residual_df: NDArray[np.float64]
    variance_posterior: NDArray[np.float64]
    df_posterior: NDArray[np.float64]
    iterations: NDArray[np.int64]
    transcript_ids: tuple[str, ...]
    gene_ids: tuple[str, ...]
    coefficient_names: tuple[str, ...]
    moderation: ModerationResult
    information_factor: NDArray[np.float64]
    status: NDArray[np.str_]
    dropped_coefficients: tuple[str, ...] = ()
    formula: str | None = None
    reference_levels: dict[str, str | None] | None = None
    _kept: NDArray[np.bool_] | None = None
    _relations: NDArray[np.float64] | None = None
    _partial: dict[int, PartialFit] | None = None
    _solution: NDArray[np.float64] | None = None


def _elementwise_counts(counts: ArrayLike) -> NDArray[np.float64]:
    original = np.asarray(counts, dtype=object)
    for value in original.flat:
        if isinstance(value, (bool, np.bool_)) or not isinstance(
            value, (int, float, np.integer, np.floating)
        ):
            raise ValueError("counts must contain real numbers, without booleans or strings")
        if isinstance(value, (int, np.integer)):
            try:
                converted = float(value)
            except OverflowError as error:
                raise ValueError("Integer count exceeds float64 precision") from error
            if not np.isfinite(converted) or int(converted) != int(value):
                raise ValueError("Integer count exceeds float64 precision")
    return original.astype(float)


def _counts_array(counts: ArrayLike) -> NDArray[np.float64]:
    """Convert to float64 and reject anything that is not an exact, real count.

    Numeric arrays are checked by dtype. Lists, object arrays and integers that may
    not fit in float64 are checked value by value.
    """
    if hasattr(counts, "tocsr"):
        raise ValueError("Sparse counts are not supported; convert them to a dense array")
    if isinstance(counts, pd.DataFrame):
        kinds = {getattr(dtype, "kind", "O") if isinstance(dtype, np.dtype) else "O"
                 for dtype in counts.dtypes}
        # A mixed table would turn integers into floats before they can be checked.
        array = (counts.to_numpy() if len(kinds) == 1 and kinds <= {"f", "i", "u"}
                 else counts.to_numpy(dtype=object))
    else:
        array = counts if isinstance(counts, np.ndarray) else np.asarray(counts, dtype=object)
    if array.dtype.kind == "f":
        values = np.asarray(array, dtype=float)
    elif array.dtype.kind in "iu" and array.size and (
        int(array.max()) <= 2**53 and int(array.min()) >= -(2**53)
    ):
        values = array.astype(float)
    else:
        values = _elementwise_counts(array)
    if values.ndim != 2 or 0 in values.shape:
        raise ValueError("counts must be a nonempty transcript-by-sample matrix")
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("counts must be finite and nonnegative; missing values are unsupported")
    return values


def _spans_constant(design: NDArray) -> bool:
    """Whether some combination of the columns is the same nonzero number in every sample."""
    used = design[:, np.any(design != 0, axis=0)]
    scaled = used / np.max(np.abs(used), axis=0)
    constant = np.full(len(design), 1 / np.sqrt(len(design)))
    left = constant - scaled @ np.linalg.lstsq(scaled, constant, rcond=None)[0]
    return bool(np.linalg.norm(left) < 1e-6)


def fit_dtu(
    counts: ArrayLike | pd.DataFrame,
    gene_ids: ArrayLike | pd.Series,
    design: ArrayLike | pd.DataFrame | str,
    *, samples: pd.DataFrame | None = None,
    transcript_ids: ArrayLike | None = None,
    max_iter: int = 100,
    tolerance: float = 1e-8,
    on_failure: Literal["status", "raise"] = "status",
    divergent: Literal["refit", "satuRn"] = "refit",
) -> DTUFit:
    """Fit quasi-binomial usage models and nonrobust empirical-Bayes moderation.

    Counts are transcripts x independent bulk samples. design is either a samples x
    coefficients matrix, which must include any desired intercept explicitly, or a formula
    such as "~ group + batch" with its variables in the table samples. The formula gives the
    columns of R's model.matrix and needs the optional package formulaic. Text categories
    are sorted by character code; the first one is the reference. Use
    pandas.Categorical to choose another order. The fit reports the reference levels.

    If counts is a DataFrame, the rows of a labelled design, samples or gene_ids are matched
    to it by name. If counts is an array, a gene_ids Series whose index holds names from
    transcript_ids is matched to those. Everything else is taken in the given order.

    A transcript that cannot be fitted gets missing values and a status, takes no part in
    moderation and does not stop the run; one warning gives the number of transcripts per
    status.
    Redundant design columns are dropped with a warning, the later ones first. A contrast
    has a value only if it does not depend on which of them was dropped.

    on_failure="raise" stops at the first transcript that has a zero dispersion, an
    ill-conditioned or rank-deficient model, or no usable fit, and rejects redundant
    design columns.

    divergent chooses what happens when iterative fitting runs away. "refit" finds the
    finite maximum with step-halving. "satuRn" keeps the numbers satuRn 1.20.0 reports,
    including their effect on the variance prior, and stops after R's 25 iterations.
    Those numbers are rounding artefacts and can differ between machines.
    """
    values = _counts_array(counts)
    m, n = values.shape
    if not isinstance(max_iter, int) or isinstance(max_iter, bool) or max_iter < 1:
        raise ValueError("max_iter must be a positive integer")
    if not np.isfinite(tolerance) or not 0 < tolerance < 1:
        raise ValueError("tolerance must be finite and strictly between zero and one")
    if on_failure not in ("status", "raise"):
        raise ValueError("on_failure must be 'status' or 'raise'")
    if divergent not in ("refit", "satuRn"):
        raise ValueError("divergent must be 'refit' or 'satuRn'")
    strict = on_failure == "raise"
    if isinstance(design, str) and not isinstance(samples, pd.DataFrame):
        raise ValueError("A formula needs samples, a DataFrame with one row per sample")
    if samples is not None and not isinstance(design, str):
        raise ValueError("samples is only used with a formula, such as design='~ group'")
    if isinstance(counts, pd.DataFrame):
        check_names(counts.index, "Count rows", "transcript")
        if counts.columns.has_duplicates:
            check_names(counts.columns, "Count columns", "sample")
        if isinstance(design, pd.DataFrame):
            design = match_rows(design, counts.columns, "the design", "the counts", "sample")
        if samples is not None:
            samples = match_rows(samples, counts.columns, "the sample table", "the counts",
                                 "sample")
        if isinstance(gene_ids, pd.Series):
            gene_ids = match_rows(gene_ids, counts.index, "the gene mapping index", "the counts",
                                  "transcript")
        if transcript_ids is not None:
            raise ValueError("Use the DataFrame index for transcript IDs")
        transcript_ids = counts.index
    raw_ids = np.asarray(transcript_ids if transcript_ids is not None else range(m), dtype=object)
    if raw_ids.shape != (m,) or pd.isna(raw_ids).any():
        raise ValueError("transcript_ids must contain one nonmissing identifier per row")
    ids = tuple(str(x) for x in raw_ids)
    if len(ids) != m or len(set(ids)) != m:
        raise ValueError("transcript_ids must be unique and match count rows")
    if (transcript_ids is not None and isinstance(gene_ids, pd.Series)
            and list(gene_ids.index) != list(range(len(gene_ids)))
            and not set(gene_ids.index).isdisjoint(raw_ids)):
        gene_ids = match_rows(gene_ids, raw_ids, "the gene mapping index", "transcript_ids",
                              "transcript")
    mapping = np.asarray(gene_ids, dtype=object)
    if mapping.shape != (m,) or pd.isna(mapping).any():
        raise ValueError("gene_ids must supply one nonmissing gene identifier per transcript")
    genes = tuple(str(x) for x in mapping)
    if len(pd.unique(mapping)) != len(set(genes)):
        raise ValueError("Distinct gene identifiers must remain distinct when converted to strings")
    formula, references = None, None
    if isinstance(design, str):
        if len(samples) != n:
            raise ValueError(f"The sample table has {len(samples)} rows for {n} count columns")
        formula, built = design, model_matrix(design, samples)
        design, references = built.matrix, built.reference_levels
        for note in built.notes:
            warnings.warn(note, UserWarning, stacklevel=2)
    matrix = np.asarray(design, dtype=float)
    if matrix.ndim != 2 or matrix.shape[0] != n or matrix.shape[1] < 1:
        raise ValueError("design must be a sample-by-coefficient matrix")
    if not np.all(np.isfinite(matrix)):
        raise ValueError("design must contain finite numeric values")
    p = matrix.shape[1]
    if strict:
        kept, relations = np.ones(p, dtype=bool), np.zeros((p, p))
        full_rank = np.linalg.matrix_rank(matrix) == p
    else:
        kept, relations = independent_columns(matrix)
        full_rank = kept.any()
    if n <= kept.sum() or not full_rank:
        raise ValueError(
            "design must have full column rank and positive residual degrees of freedom"
        )
    names = tuple(str(x) for x in (
        design.columns if isinstance(design, pd.DataFrame) else range(p)
    ))
    if len(set(names)) != len(names):
        raise ValueError("Design coefficient names must be unique")
    if not _spans_constant(matrix):
        advice = ("Remove '0 +' or '- 1' from the formula" if formula is not None
                  else "Add a column of ones")
        warnings.warn("The design has no intercept and cannot represent a constant usage. "
                      f"{advice}, unless this is intended", UserWarning, stacklevel=2)
    dropped = tuple(name for name, keep in zip(names, kept, strict=True) if not keep)
    # Kept columns that no dropped column depends on; the others are confounded.
    clear = kept & ~np.any(relations != 0, axis=0)
    if dropped:
        message = (f"Dropped redundant design columns {list(dropped)}: they are combinations "
                   "of earlier columns, so their coefficients are missing")
        confounded = [names[j] for j in np.flatnonzero(kept & ~clear)]
        if confounded:
            message += (f". So are those of {confounded}, which cannot be separated from them; "
                        "a contrast is tested only if the design identifies it")
        warnings.warn(message, UserWarning, stacklevel=2)
    norms = np.linalg.norm(matrix[:, kept], axis=0)
    if not strict and np.linalg.cond(matrix[:, kept] / norms) > CONDITION_LIMIT:
        warnings.warn("Design columns are nearly collinear; results may be inaccurate",
                      UserWarning, stacklevel=2)
    codes, _ = pd.factorize(np.asarray(genes, dtype=object))
    fit = fit_transcripts(values, codes, matrix[:, kept], max_iter=max_iter,
                          tolerance=tolerance, divergent=divergent, strict=strict)
    if fit.errors:
        _raise_first(fit, codes, genes, ids)
    fitted = np.isfinite(fit.dispersion)
    moderation = _moderate(fit.dispersion, fit.residual_df, fitted, strict)
    _warn_status(fit.status, stacklevel=3)

    coefficients = np.full((m, p), np.nan)
    unscaled, factors = np.full((m, p, p), np.nan), np.full((m, p, p), np.nan)
    square = np.ix_(kept, kept)
    whole = np.flatnonzero(np.isfinite(fit.factor).all(axis=(1, 2)))
    coefficients[:, kept] = fit.coefficients
    factors[(slice(None), *square)] = fit.factor
    unscaled[np.ix_(whole, kept, kept)] = covariance(fit.factor[whole])
    for row, part in fit.partial.items():
        # Report a coefficient only if the retained samples identify it by itself.
        alone = part.kept & ~np.any(part.relations != 0, axis=0)
        full = np.flatnonzero(kept)[alone]
        coefficients[row, full] = part.solution[alone]
        inverse = covariance(part.factor[None])[0]
        unscaled[np.ix_([row], full, full)] = inverse[np.ix_(alone, alone)]
    coefficients[:, ~clear] = np.nan
    unscaled[:, ~clear] = np.nan
    unscaled[:, :, ~clear] = np.nan
    return DTUFit(
        coefficients, unscaled, fit.dispersion, fit.residual_df, moderation.posterior,
        np.where(fitted, fit.residual_df + moderation.prior_df, np.nan), fit.iterations,
        ids, genes, names, moderation,
        factors, fit.status, dropped, formula, references,
        kept, relations, fit.partial, fit.coefficients if dropped else None,
    )


def _raise_first(fit: BatchFit, codes: NDArray, genes: tuple, ids: tuple) -> None:
    """Raise for the first failure, going through genes in order of appearance."""
    row = min(fit.errors, key=lambda i: (codes[i], i))
    message = fit.errors[row]
    if message == "only one transcript":
        raise ValueError(
            f"Gene {genes[row]!r} has only one transcript; filter single-isoform genes"
        )
    if message == "insufficient samples":
        raise ModelFitError(
            f"Gene {genes[row]!r} has insufficient samples with nonzero gene totals"
        )
    raise ModelFitError(f"Transcript {ids[row]!r}: {message}")


def _moderate(
    dispersion: NDArray, df: NDArray, fitted: NDArray, strict: bool
) -> ModerationResult:
    """Moderate the fitted transcripts only; the others stay missing.

    limma stops if it cannot estimate the prior. Unless strict, the variances are then
    used without moderation.
    """
    posterior = np.full(dispersion.shape, np.nan)
    if not fitted.any():
        return ModerationResult(posterior, np.nan, np.nan, "none")
    try:
        result = moderate_variances(dispersion[fitted], df[fitted])
    except (ValueError, RuntimeError) as error:
        if strict:
            raise
        warnings.warn(f"Variances were not moderated: {error}", UserWarning, stacklevel=3)
        values = dispersion[fitted]
        result = ModerationResult(values, values, 0.0, "unmoderated")
    posterior[fitted] = result.posterior
    prior = result.prior_variance
    if result.method == "unmoderated":
        prior = posterior.copy()
    return ModerationResult(posterior, prior, result.prior_df, result.method)


def _status_counts(status: NDArray) -> dict[str, int]:
    values, counts = np.unique(status, return_counts=True)
    return {str(value): int(count) for value, count in zip(values, counts, strict=True)}


def _warn_status(status: NDArray, stacklevel: int) -> None:
    counts = _status_counts(status[status != OK])
    if counts:
        missing = sum(counts.get(value, 0) for value in MISSING)
        listed = ", ".join(f"{count} {value}" for value, count in counts.items())
        warnings.warn(
            f"{sum(counts.values())} of {status.size} transcripts need attention, "
            f"{missing} of them without results: {listed}. See the status column",
            UserWarning, stacklevel=stacklevel)


def _bh(pvalues: NDArray) -> NDArray:
    adjusted = np.full(pvalues.shape, np.nan)
    valid = np.flatnonzero(np.isfinite(pvalues))
    order = valid[np.argsort(pvalues[valid], kind="stable")]
    if order.size:
        ranked = pvalues[order] * order.size / np.arange(1, order.size + 1)
        adjusted[order] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    return adjusted


def _contrast_values(fitted: DTUFit, contrast: NDArray) -> tuple[NDArray, NDArray, NDArray]:
    """Estimate, unscaled variance and estimability of one contrast for every transcript."""
    rows, p = fitted.coefficients.shape
    kept = fitted._kept if fitted._kept is not None else np.ones(p, dtype=bool)
    solution = fitted._solution
    coefficients = fitted.coefficients[:, kept] if solution is None else solution.copy()
    factors = fitted.information_factor[np.ix_(np.arange(rows), kept, kept)]
    weights = np.tile(contrast[kept], (rows, 1))
    estimable = np.ones(rows, dtype=bool)
    # Dropping a redundant column must not turn a confounded contrast into a testable one.
    if not kept.all() and not is_estimable(contrast, kept, fitted._relations):
        estimable[:] = False
    for row, part in (fitted._partial or {}).items():
        coefficients[row], factors[row] = part.solution, part.factor
        estimable[row] &= is_estimable(contrast[kept], part.kept, part.relations)
        # Dropped columns are zero in this solution; the kept ones carry their effect.
        weights[row, ~part.kept] = 0
    # Direct triangular solves avoid cancellation in c' (X'WX)^-1 c when
    # design columns are nearly collinear. The full covariance is for inspection.
    unscaled = np.sum(solve_lower_transposed(factors, weights) ** 2, axis=1)
    return coefficients @ contrast[kept], unscaled, estimable


def test_dtu(
    fitted: DTUFit,
    contrast: ArrayLike | pd.Series | str | pd.DataFrame | Mapping | Sequence[str],
    *, empirical: bool | Literal["auto"] = "auto",
) -> pd.DataFrame | dict[str, pd.DataFrame]:
    """Test one or several coefficient contrasts and return transcript-level statistics.

    One contrast is a vector with a number per coefficient, a Series indexed by coefficient
    name, or text such as "(groupB + groupC)/2 - groupA". Names with characters other than
    letters, digits, "." and "_" go in backticks: "`groupB:batchx` - `(Intercept)`". Text
    that is exactly a coefficient name needs none. The result is one table.

    Several contrasts are a DataFrame (coefficients x contrasts), a dict from name to
    vector, Series or text, or a list of texts, which are then also the names. The result
    is a dict from name to table.

    `auto` runs empirical calibration for >=500 valid tests, as in satuRn1.20.0.
    `False` explicitly requests only the regular moderated test. `True` requires
    >=500 valid tests. All BH corrections are across this contrast's transcripts with
    a result. If empirical calibration fails, `auto` warns, leaves the empirical columns
    of this contrast missing and records the reason in attrs["empirical_null"]; `True`
    raises, also if only one of several contrasts fails.

    The status column repeats the status of the fit. It is "contrast_not_estimable",
    with missing results, where the samples of a gene do not identify this contrast.
    """
    if not isinstance(fitted, DTUFit):
        raise TypeError("fitted must be the result of fit_dtu")
    vectors = read_contrasts(contrast, fitted.coefficient_names)
    if not (type(empirical) is bool or isinstance(empirical, str) and empirical == "auto"):
        raise ValueError("empirical must be True, False, or 'auto'")
    if not isinstance(vectors, dict):
        return _test_contrast(fitted, vectors, empirical)
    results = {}
    for name, vector in vectors.items():
        results[name] = _test_contrast(fitted, vector, empirical, f"Contrast {name!r}: ")
    return results


def _test_contrast(
    fitted: DTUFit, vector: NDArray, empirical: bool | Literal["auto"], label: str = ""
) -> pd.DataFrame:
    """Test one contrast. label starts its warnings and errors if there are several."""
    # Normalize before the quadratic form: squaring an otherwise finite contrast
    # can overflow/underflow and change the test. Scale only reported quantities.
    contrast_scale = np.max(np.abs(vector))
    normalized = vector / contrast_scale
    normalized_estimates, unscaled, estimable = _contrast_values(fitted, normalized)
    fitted_rows = np.isfinite(fitted.variance_posterior)
    status = np.where(fitted_rows & ~estimable, NOT_ESTIMABLE, fitted.status)
    # Without moderation a zero dispersion has no usable standard error.
    valid = fitted_rows & estimable & (fitted.variance_posterior > 0)
    normalized_estimates = np.where(valid, normalized_estimates, np.nan)
    normalized_error = np.sqrt(
        np.where(valid, unscaled, np.nan) * np.where(valid, fitted.variance_posterior, np.nan)
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        statistic = normalized_estimates / normalized_error
    with np.errstate(over="ignore", under="ignore"):
        estimates = normalized_estimates * contrast_scale
        standard_error = normalized_error * contrast_scale
    if (not np.all(np.isfinite(estimates[valid]))
            or not np.all(np.isfinite(standard_error[valid]))
            or np.any(standard_error[valid] == 0)):
        raise ValueError(
            f"{label}Contrast scale cannot be reported safely in float64; rescale the contrast"
        )
    pvalues = 2 * student_t.sf(np.abs(statistic), fitted.df_posterior)
    result = pd.DataFrame({
        "gene_id": fitted.gene_ids,
        "estimate": estimates,
        "standard_error": standard_error,
        "df": fitted.df_posterior,
        "statistic": statistic,
        "pvalue": pvalues,
        "fdr": _bh(pvalues),
        "empirical_pvalue": np.nan,
        "empirical_fdr": np.nan,
        "status": status.astype(object),
    }, index=pd.Index(fitted.transcript_ids, name="transcript_id"))
    eligible = int(np.count_nonzero(np.isfinite(pvalues))) >= 500
    if empirical is True or (empirical == "auto" and eligible):
        try:
            null = estimate_empirical_null(pvalues, statistic)
            corrected = empirical_pvalues(pvalues, statistic, null)
        except (ValueError, ArithmeticError, RuntimeError) as error:
            if empirical is True:
                if label:
                    raise EmpiricalNullError(f"{label}{error}") from error
                raise
            warnings.warn(f"{label}Empirical correction failed and was not applied: {error}",
                          UserWarning, stacklevel=3)
            result.attrs["empirical_null"] = {"applied": False, "reason": str(error)}
        else:
            result["empirical_pvalue"] = corrected
            result["empirical_fdr"] = _bh(corrected)
            result.attrs["empirical_null"] = {
                "location": null.location, "scale": null.scale,
                "observations": null.observations, "method": null.method,
            }
    elif empirical == "auto":
        warnings.warn(f"{label}Fewer than 500 valid tests: empirical correction was not applied",
                      UserWarning, stacklevel=3)
        result.attrs["empirical_null"] = {"applied": False, "reason": "fewer than 500 valid tests"}
    else:
        result.attrs["empirical_null"] = {"applied": False, "reason": "explicitly disabled"}
    result.attrs["effect_scale"] = "natural-log odds ratio for the specified contrast"
    result.attrs["moderation"] = fitted.moderation.method
    result.attrs["status_counts"] = _status_counts(status)
    if fitted.reference_levels is not None:
        result.attrs["reference_levels"] = dict(fitted.reference_levels)
    lost = int(np.count_nonzero(status == NOT_ESTIMABLE))
    if lost:
        warnings.warn(
            f"{label}The contrast is not estimable for {lost} of {status.size} transcripts",
            UserWarning, stacklevel=3)
    return result


test_dtu.__test__ = False


def dtu(
    counts: ArrayLike | pd.DataFrame, gene_ids: ArrayLike | pd.Series,
    design: ArrayLike | pd.DataFrame | str,
    contrast: ArrayLike | pd.Series | str | pd.DataFrame | Mapping | Sequence[str],
    *, empirical: bool | Literal["auto"] = "auto", **fit_options,
) -> pd.DataFrame | dict[str, pd.DataFrame]:
    """Fit and test DTU contrasts; see fit_dtu and test_dtu for supported inputs."""
    return test_dtu(fit_dtu(counts, gene_ids, design, **fit_options), contrast, empirical=empirical)

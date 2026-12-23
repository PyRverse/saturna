# SPDX-License-Identifier: GPL-3.0-or-later
# Adapted from limma 3.68.5: fitFDist.R, fitFDistUnequalDF1.R, squeezeVar.R.
# Original algorithms: Gordon Smyth, Belinda Phipson, Lizhong Chen.
# Upstream license: GPL (>= 2); distributed here under GPL-3.0-or-later.
# Python adaptation and modifications: PyRverse contributors, 2026.
# See NOTICE.md and docs/provenance.md for source revisions and scope.
"""Nonrobust empirical-Bayes dispersion moderation without a covariate trend."""

import warnings
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.optimize import brentq
from scipy.special import digamma, gammaln, polygamma


@dataclass(frozen=True)
class ModerationResult:
    posterior: NDArray[np.float64]
    prior_variance: float | NDArray[np.float64]
    prior_df: float
    method: str


def _log_minus_digamma(value: ArrayLike) -> NDArray[np.float64]:
    x = np.asarray(value, dtype=float)
    # Avoid cancellation at very large shape parameters.
    with np.errstate(invalid="ignore", divide="ignore"):
        ordinary = np.log(x) - digamma(x)
        asymptotic = 1 / (2 * x) + 1 / (12 * x**2) - 1 / (120 * x**4)
    return np.where(x > 1e6, asymptotic, ordinary)


def _inverse_trigamma(value: float) -> float:
    if value > 1e7:
        return float(1 / np.sqrt(value))
    if value < 1e-6:
        return 1 / value
    return float(brentq(lambda x: float(polygamma(1, x)) - value, 1e-12, 1 / value + 1))


def _minimize(function: Callable[[float], float], lower: float, upper: float) -> float:
    """Brent's bounded minimizer (fmin, public domain) with the constants of R's optimize().

    The estimate is only as precise as the stopping rule, so using the same rule keeps
    the unequal-df prior closer to limma than another optimizer would.
    """
    golden = (3 - np.sqrt(5)) / 2
    relative, absolute = np.sqrt(np.finfo(float).eps), np.finfo(float).eps ** 0.25 / 3
    best = second = third = lower + golden * (upper - lower)
    f_best = f_second = f_third = function(best)
    step = previous = 0.0
    for _ in range(1000):
        middle = (lower + upper) / 2
        tolerance = relative * abs(best) + absolute
        if abs(best - middle) <= 2 * tolerance - (upper - lower) / 2:
            if not np.isfinite(f_best):
                break
            return best
        numerator = denominator = older = 0.0
        if abs(previous) > tolerance:  # parabola through the three best points
            r = (best - second) * (f_best - f_third)
            q = (best - third) * (f_best - f_second)
            numerator = (best - third) * q - (best - second) * r
            denominator = 2 * (q - r)
            if denominator > 0:
                numerator = -numerator
            denominator = abs(denominator)
            older, previous = previous, step
        if (abs(numerator) >= abs(denominator * older / 2)
                or numerator <= denominator * (lower - best)
                or numerator >= denominator * (upper - best)):
            previous = (upper if best < middle else lower) - best
            step = golden * previous
        else:
            step = numerator / denominator
            trial = best + step
            if trial - lower < 2 * tolerance or upper - trial < 2 * tolerance:
                step = tolerance if best < middle else -tolerance
        trial = best + (step if abs(step) >= tolerance else np.copysign(tolerance, step))
        value = function(trial)
        if value <= f_best:
            lower, upper = (lower, best) if trial < best else (best, upper)
            third, second, best = second, best, trial
            f_third, f_second, f_best = f_second, f_best, value
            continue
        lower, upper = (trial, upper) if trial < best else (lower, trial)
        if value <= f_second or second == best:
            third, second, f_third, f_second = second, trial, f_second, value
        elif value <= f_third or third == best or third == second:
            third, f_third = trial, value
    raise RuntimeError("Unequal-df dispersion moderation did not converge")


def _equal_df_prior(variances: NDArray, df: NDArray) -> tuple[float, float]:
    if variances.size == 1:
        return float(variances[0]), 0.0
    median = float(np.median(variances))
    if median == 0:
        warnings.warn("More than half of the residual variances are exactly zero: "
                      "moderation is unreliable", UserWarning, stacklevel=4)
        median = 1.0
    positive = np.maximum(variances, median * 1e-5)
    adjusted_log = np.log(positive) + _log_minus_digamma(df / 2)
    excess = float(np.var(adjusted_log, ddof=1) - np.mean(polygamma(1, df / 2)))
    if excess <= 0:
        return float(np.mean(positive)), np.inf
    prior_df = 2 * _inverse_trigamma(excess)
    scale = np.exp(np.mean(adjusted_log) - _log_minus_digamma(prior_df / 2))
    return float(scale), float(prior_df)


def _unequal_df_prior(variances: NDArray, df: NDArray) -> tuple[float, float]:
    positive_values = variances[variances > 0]
    if positive_values.size < 2:
        raise ValueError("Unequal-df moderation needs at least two positive dispersions")
    positive = np.maximum(variances, 1e-12 * np.median(positive_values))
    d1 = df / 2
    weights = 1 / polygamma(1, d1)
    adjusted = np.log(positive) + _log_minus_digamma(d1)
    mean = float(np.sum(weights * adjusted) / weights.sum())
    d1x = d1 * positive

    def objective(parameter: float) -> float:
        d2 = parameter / (1 - parameter)
        scale = np.exp(mean - _log_minus_digamma(d2))
        product = d2 * scale
        terms = -(d1 + d2) * np.log1p(d1x / product) - d1 * np.log(product)
        terms += gammaln(d1 + d2) - gammaln(d2)
        return float(-2 * terms.sum())

    # The parameterization and bounds are limma's.
    minimum = _minimize(objective, 0.5, 0.9998)
    d2 = minimum / (1 - minimum)
    return float(np.exp(mean - _log_minus_digamma(d2))), float(2 * d2)


def moderate_variances(variances: ArrayLike, df: ArrayLike) -> ModerationResult:
    """Moderate finite nonnegative variances using limma 3.68.5's nonrobust policy.

    Equal degrees of freedom use moment estimation; unequal positive degrees of
    freedom use the weighted likelihood estimator. As in limma, a variance with zero
    degrees of freedom does not inform the prior and its posterior is the prior
    variance, and zero variances are offset only while estimating the prior. Covariate
    trends, robust moderation, missing variances and negative degrees of freedom are
    not supported. For fewer than three features, return unmoderated variances.
    """
    values = np.asarray(variances, dtype=float)
    degrees = np.broadcast_to(np.asarray(df, dtype=float), values.shape).copy()
    if values.ndim != 1 or not values.size:
        raise ValueError("variances must be a nonempty one-dimensional array")
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("variances must be finite and nonnegative")
    informative = degrees > 0
    if not np.all(np.isfinite(degrees)) or np.any(degrees < 0) or not informative.any():
        raise ValueError("degrees of freedom must be finite, nonnegative and not all zero")
    if values.size < 3:
        return ModerationResult(values.copy(), values.copy(), 0.0, "unmoderated")
    used = degrees[informative]
    equal = np.all(used == used[0])
    scale, prior_df = (_equal_df_prior if equal else _unequal_df_prior)(
        values[informative], used
    )
    if np.isinf(prior_df):
        posterior = np.full(values.shape, scale)
    else:
        weighted = np.where(informative, degrees * values, 0) + prior_df * scale
        with np.errstate(invalid="ignore"):
            posterior = weighted / (degrees + prior_df)
    return ModerationResult(posterior, scale, prior_df, "equal_df" if equal else "unequal_df")

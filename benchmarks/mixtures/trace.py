"""Separate calibration differences from BH propagation using shared inputs."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from run import HERE, OUT, simulate
from scipy.optimize import root
from scipy.stats import norm

from saturna import test_dtu
from saturna._api import _bh
from saturna._empirical import EmpiricalNull, _truncated_normal_mle, empirical_pvalues

# Regenerated Python nulls must match the archived run before the trace is used.
REPRODUCTION_TOLERANCE = 1e-8


def central_statistics(p, t):
    """Return the finite z scores used by both null estimators."""
    z = norm.ppf(p / 2) * np.sign(t)
    return z[np.isfinite(z) & (np.abs(z) < 10)]


def second_stage_interval(z):
    """Return Saturna's second-stage truncation interval for central z scores."""
    width = 4.3 * np.exp(-0.26 * np.log10(z.size))
    median = np.median(z)
    spread = np.diff(np.quantile(z, [0.25, 0.75]))[0] / (2 * norm.ppf(0.75))
    loc, sd = _truncated_normal_mle(
        z, median - width * spread, median + width * spread, (median, spread)
    )
    return loc - width * sd, loc + width * sd


def moment_residuals(params, central, lower, upper):
    """Truncated-normal conditional moments minus sample moments on one interval."""
    center, scale = params
    a, b = (lower - center) / scale, (upper - center) / scale
    mass = norm.cdf(b) - norm.cdf(a)
    values = (central - center) / scale
    mean = (norm.pdf(a) - norm.pdf(b)) / mass
    second = 1 + (a * norm.pdf(a) - b * norm.pdf(b)) / mass
    return [values.mean() - mean, np.mean(values**2) - second]


def solve_moments(central, lower, upper, start, label):
    fit = root(moment_residuals, start, args=(central, lower, upper))
    residual = moment_residuals(fit.x, central, lower, upper)
    if not fit.success or np.max(np.abs(residual)) > 1e-10:
        raise ArithmeticError(f"{label} interval moment equations did not converge")
    return fit.x


def score_check(p, t, py, ref, bounds):
    """Check each solution on its own second-stage truncation interval."""
    z = central_statistics(p, t)
    lower, upper = second_stage_interval(z)
    r_lower, r_upper = bounds
    mask = (z >= lower) & (z <= upper)
    np.testing.assert_array_equal(mask, (z >= r_lower) & (z <= r_upper))
    central = z[mask]
    py_root = solve_moments(central, lower, upper, py, "Python")
    r_root = solve_moments(central, r_lower, r_upper, ref, "R")
    return {
        "interval_effect": np.max(np.abs(py_root - r_root)),
        "central": central.size,
        "py_distance": np.max(np.abs(py_root - np.asarray(py))),
        "r_distance": np.max(np.abs(r_root - np.asarray(ref))),
    }


def inspect(seed, result, ref):
    p, t = result.pvalue.to_numpy(), result.statistic.to_numpy()
    py = result.attrs["empirical_null"]
    pair = ref.location.iloc[0], ref.scale.iloc[0]
    shared = empirical_pvalues(p, t, EmpiricalNull(*pair, len(p)))
    np.testing.assert_array_equal(ref.id, np.arange(len(p)))
    np.testing.assert_allclose(shared, ref.p, atol=1e-12, rtol=0)
    np.testing.assert_allclose(_bh(ref.p.to_numpy()), ref.bh, atol=1e-12, rtol=0)
    np.testing.assert_allclose(_bh(shared), ref.bh, atol=1e-12, rtol=0)
    check = score_check(
        p, t, (py["location"], py["scale"]), pair, (ref.lower.iloc[0], ref.upper.iloc[0])
    )
    order = np.argsort(ref.p.to_numpy(), kind="stable")
    ranked = ref.p.to_numpy()[order] * len(p) / np.arange(1, len(p) + 1)
    errors = np.abs(result.empirical_fdr.to_numpy() - ref.bh.to_numpy())
    rows = []
    for i in np.flatnonzero(errors > 3e-8 + 3e-6 * ref.bh.to_numpy()):
        pos = np.flatnonzero(order == i)[0]
        j = pos + ranked[pos:].argmin()
        driver = order[j]
        rows.append(
            dict(
                seed=seed,
                transcript=i,
                driver=driver,
                rank=j + 1,
                p_delta=result.empirical_pvalue.iloc[driver] - ref.p.iloc[driver],
                bh_error=errors[i],
                tolerance=3e-8 + 3e-6 * ref.bh.iloc[i],
                **check,
            )
        )
    return rows


if __name__ == "__main__":
    import subprocess

    archive = pd.read_csv(HERE / "replicates.csv", keep_default_na=False)
    failures = archive.query("bh_outside > 0")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        results = {}
        for row in failures.itertuples():
            fit = simulate(row.seed, {"null": 0.0, "weak": 0.03, "mixed": 0.15}[row.case])
            results[row.seed] = test_dtu(fit, [0, 1])
            null = results[row.seed].attrs["empirical_null"]
            difference = max(abs(null["location"] - float(row.py_location)),
                             abs(null["scale"] - float(row.py_scale)))
            print(f"Seed {row.seed}: regenerated null differs from archive by {difference:.3g}")
            if difference > REPRODUCTION_TOLERANCE:
                raise RuntimeError(f"Seed {row.seed} does not reproduce the archived Python null")
            results[row.seed][["pvalue", "statistic"]].to_csv(
                folder / f"input-{row.seed}.csv", index_label="id"
            )
        subprocess.run(["Rscript", "--vanilla", HERE / "reference.R", folder], check=True)
        rows = []
        for seed, result in results.items():
            rows.extend(inspect(seed, result, pd.read_csv(folder / f"ref-{seed}.csv")))
    frame = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    frame.to_csv(OUT / "trace.csv", index=False)
    print(frame.to_string(index=False))
    raise SystemExit(int(bool(rows)))

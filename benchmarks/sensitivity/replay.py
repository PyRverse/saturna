"""Replay empirical-null differences on archived families without changing the gates."""

import argparse
import gzip
import hashlib
import io
import json
import subprocess
from dataclasses import dataclass, replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.stats import norm, truncnorm

from benchmarks.gse172421.compare import EMPIRICAL_TOLERANCE, FDR_THRESHOLD, REGULAR_TOLERANCE
from benchmarks.mixtures.run import simulate
from saturna import test_dtu
from saturna._api import _bh
from saturna._empirical import EmpiricalNull, _truncated_normal_mle, empirical_pvalues

BENCHMARKS = Path(__file__).resolve().parents[1]
REPORTS = BENCHMARKS.parent / "reports"


@dataclass(frozen=True)
class BH:
    p: np.ndarray
    q: np.ndarray
    rank: np.ndarray
    driver: np.ndarray


def adjust(p):
    """Retain the first minimizing rank in each suffix, including across tied p."""
    if not np.all(np.isfinite(p) & (p >= 0) & (p <= 1)):
        raise ValueError("Expected a complete probability family")
    order = np.argsort(p, kind="stable")
    positions = np.arange(len(p))
    scaled = p[order] * len(p) / (positions + 1)
    minima = np.minimum.accumulate(scaled[::-1])[::-1]
    candidates = np.where(scaled == minima, positions, len(p))
    drivers = np.minimum.accumulate(candidates[::-1])[::-1]
    inverse = np.empty_like(order)
    inverse[order] = positions
    q = _bh(p)
    np.testing.assert_array_equal(q, np.minimum(1, scaled[drivers[inverse]]))
    return BH(p, q, inverse + 1, order[drivers[inverse]])


def outside(values, baseline):
    return ~np.isclose(values, baseline, **EMPIRICAL_TOLERANCE)


def compare(ids, actual, ref):
    def nearest(side, method):
        if not side.any():
            return None
        q = method(actual.q[side])
        return dict(value=float(q), ids=ids[actual.q == q].tolist())

    calls, original = actual.q < FDR_THRESHOLD, ref.q < FDR_THRESHOLD
    changes = np.flatnonzero(actual.rank != ref.rank)
    return dict(
        p_max=float(np.max(abs(actual.p - ref.p))),
        bh_max=float(np.max(abs(actual.q - ref.q))),
        p_outside=int(outside(actual.p, ref.p).sum()),
        bh_outside=int(outside(actual.q, ref.q).sum()),
        rank_changes={ids[i]: [int(ref.rank[i]), int(actual.rank[i])] for i in changes},
        driver_changes={
            ids[i]: [ids[ref.driver[i]], ids[actual.driver[i]]]
            for i in np.flatnonzero(actual.driver != ref.driver)
        },
        calls=int(calls.sum()),
        lost=ids[original & ~calls].tolist(),
        gained=ids[calls & ~original].tolist(),
        below=nearest(calls, np.max),
        at_or_above=nearest(~calls, np.min),
    )


def window(ids, z, bounds, r_pair, py_pair):
    """Evaluate both pairs on exactly the same interval and selected observations."""
    lo, hi = bounds
    mask = (z >= lo) & (z <= hi) & (np.abs(z) < 10)

    def nll(mu, sd):
        a, b = (lo - mu) / sd, (hi - mu) / sd
        return float(-truncnorm.logpdf(z[mask], a, b, loc=mu, scale=sd).mean())

    return dict(
        bounds=[float(lo), float(hi)],
        selected=int(mask.sum()),
        ids_sha256=hashlib.sha256("\n".join(ids[mask]).encode()).hexdigest(),
        mean_nll=dict(r=nll(*r_pair), python=nll(*py_pair)),
    ), mask


def read_checked(path, expected):
    raw = gzip.decompress(path.read_bytes())
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}")
    return pd.read_csv(io.BytesIO(raw), dtype=str, index_col="transcript_id")


def initial(regular):
    p, t = regular
    z = norm.ppf(p / 2) * np.sign(t)
    central = z[np.isfinite(z) & (abs(z) < 10)]
    width = 4.3 * np.exp(-0.26 * np.log10(len(central)))
    start = (
        np.median(central),
        np.diff(np.quantile(central, [0.25, 0.75]))[0] / (2 * norm.ppf(0.75)),
    )
    return z, width, start


def interval(pair, width):
    mu, sd = pair
    return mu - width * sd, mu + width * sd


def fit_trace(ids, regular, r_regular, py_pair, r_pair, r_bounds):
    z, width, start = initial(regular)
    rz, r_width, r_start = initial(r_regular)
    bounds = interval(start, width)
    py_first = _truncated_normal_mle(z, *bounds, start)
    second = interval(py_first, width)
    refit = _truncated_normal_mle(z, *second, py_first)
    lo, hi = r_bounds
    r_first = (lo + hi) / 2, (hi - lo) / (2 * r_width)
    stages, membership = {}, {}
    for stage, py_fit, r_fit, py_limits, r_limits in (
        ("first", py_first, r_first, bounds, interval(r_start, r_width)),
        ("second", py_pair, r_pair, second, r_bounds),
    ):
        py, pmask = window(ids, z, py_limits, r_fit, py_fit)
        r, rmask = window(ids, rz, r_limits, r_fit, py_fit)
        membership[stage + "_python"] = pmask
        membership[stage + "_r"] = rmask
        stages[stage] = dict(
            python_fit=py_fit,
            r_fit=r_fit,
            python_window=py,
            r_window=r,
            selection_changes=ids[pmask != rmask].tolist(),
        )
    stages["second"]["python_refit"] = refit
    return stages, membership


def check_refit(archived, refit):
    """Keep the refit criterion separate from replay on the two frozen pairs."""
    error = float(np.max(np.abs(np.subtract(archived, refit))))
    return dict(max_error=error, passed=error <= 1e-8)


def calibrate(regular, pair):
    return adjust(empirical_pvalues(*regular, EmpiricalNull(*pair, len(regular[0]))))


def controlled_example(n, py_pair, r_pair):
    """Artificial rank-one boundary with fixed nulls and n-1 central statistics."""
    cutoff = norm.isf(FDR_THRESHOLD / (2 * n))
    z = np.mean([mu + sd * cutoff for mu, sd in (py_pair, r_pair)])
    p = np.ones(n)
    p[0] = 2 * norm.sf(z)
    regular = p, -np.ones(n)
    return dict(
        z=float(z),
        regular_p=float(p[0]),
        r_bh=float(calibrate(regular, r_pair).q[0]),
        python_bh=float(calibrate(regular, py_pair).q[0]),
    )


def failure_rows(ids, variants):
    """Decompose each native miss, keeping the original R reference and denominator."""
    native, ref = variants["native"], variants["reference"]
    failed = outside(native.q, ref.q)
    driver = ref.driver[failed]
    rank = ref.rank[driver]
    multiplier = len(ids) / rank
    base = variants["r_replay"].q[failed]
    location = variants["location_only"].q[failed] - base
    scale = variants["scale_only"].q[failed] - base
    both = variants["both"].q[failed]
    delta_p = native.p[driver] - ref.p[driver]
    delta_q = native.q[failed] - ref.q[failed]
    return pd.DataFrame(
        dict(
            id=ids[failed],
            rank=ref.rank[failed],
            driver=ids[driver],
            driver_rank=rank,
            multiplier=multiplier,
            driver_p_delta=delta_p,
            bh_delta=delta_q,
            tolerance=EMPIRICAL_TOLERANCE["atol"] + EMPIRICAL_TOLERANCE["rtol"] * ref.q[failed],
            multiplier_residual=delta_q - multiplier * delta_p,
            r_replay=base - ref.q[failed],
            location=location,
            scale=scale,
            interaction=both - base - location - scale,
            regular=native.q[failed] - both,
        )
    )


def diagnose(ids, regular, r_regular, py_pair, r_pair, r_bounds, r_p, r_bh):
    for ours, theirs in zip(regular, r_regular, strict=True):
        np.testing.assert_allclose(ours, theirs, **REGULAR_TOLERANCE)
    stages, selected = fit_trace(ids, regular, r_regular, py_pair, r_pair, r_bounds)
    ref = adjust(r_p)
    np.testing.assert_allclose(ref.q, r_bh, atol=1e-12, rtol=0)
    variants = dict(
        reference=replace(ref, q=r_bh),
        native=calibrate(regular, py_pair),
        shared_r=calibrate(regular, r_pair),
        r_replay=calibrate(r_regular, r_pair),
        location_only=calibrate(r_regular, (py_pair[0], r_pair[1])),
        scale_only=calibrate(r_regular, (r_pair[0], py_pair[1])),
        both=calibrate(r_regular, py_pair),
    )
    rows = failure_rows(ids, variants)
    native_failed = outside(variants["native"].q, r_bh)
    scale_failed = outside(variants["scale_only"].q, r_bh)
    refit_pair = stages["second"]["python_refit"]
    fresh = calibrate(regular, refit_pair)
    fresh_failed = outside(fresh.q, r_bh)
    summary = dict(
        n=len(ids),
        refit=dict(
            **check_refit(py_pair, refit_pair),
            comparison=compare(ids, fresh, variants["reference"]),
            new_failures=ids[fresh_failed & ~native_failed].tolist(),
            resolved_failures=ids[native_failed & ~fresh_failed].tolist(),
        ),
        only_scale_failures=ids[scale_failed & ~native_failed].tolist(),
        only_native_failures=ids[native_failed & ~scale_failed].tolist(),
        stages=stages,
        r_bh_recompute_max=float(np.max(abs(ref.q - r_bh))),
        variants={k: compare(ids, v, variants["reference"]) for k, v in variants.items()},
        drivers=int(rows.driver.nunique()),
        worst_failure=rows.loc[rows.bh_delta.abs().idxmax()].to_dict(),
        max_abs_contributions=rows.loc[:, "multiplier_residual":].abs().max().to_dict(),
    )
    return summary, rows, pd.DataFrame(dict(id=ids, **selected))


def skin():
    folder = BENCHMARKS / "gtex-skin/archive"
    report = json.loads((REPORTS / "validated/gtex-skin-2026-12-21.json").read_text())
    runtime = json.loads((folder / "runtime.json").read_text())
    digest = json.loads((folder / "screen.json").read_text())["regular_sha256"]
    py = read_checked(folder / "regular.csv.gz", digest)
    r = read_checked(folder / "results.csv.gz", runtime["results_sha256"])
    if not py.index.is_unique or not py.gene_id.equals(r.gene_id):
        raise ValueError("Transcript or gene IDs changed")
    pair = report["empirical_null"]
    py_pair = pair["location"]["saturna"], pair["scale"]["saturna"]
    r_pair = pair["location"]["satuRn"], pair["scale"]["satuRn"]
    summary, rows, selected = diagnose(
        py.index.to_numpy(),
        (py.pvalue.to_numpy(float), py.statistic.to_numpy(float)),
        (r.pval.to_numpy(float), r.t.to_numpy(float)),
        py_pair,
        r_pair,
        runtime["empirical_null"]["second_stage_window"],
        r.empirical_pval.to_numpy(float),
        r.empirical_FDR.to_numpy(float),
    )
    np.testing.assert_array_equal(rows.id, report["quantities"]["empirical_fdr"]["outside_ids"])
    summary["sha256"] = dict(regular=digest, results=runtime["results_sha256"])
    first = runtime["empirical_null"]["first_stage"]
    np.testing.assert_allclose(
        summary["stages"]["first"]["r_fit"],
        [first["location"], first["scale"]],
        rtol=0,
        atol=1e-14,
    )
    summary["controlled_example"] = controlled_example(len(py), py_pair, r_pair)
    return summary, rows, selected


def mixture_controls():
    folder = BENCHMARKS / "mixtures"
    archive = pd.read_csv(folder / "replicates.csv", keep_default_na=False, dtype=str)
    failures = archive[archive.bh_outside.astype(float) > 0]
    trace = pd.read_csv(folder / "trace.csv", index_col="seed")
    with TemporaryDirectory() as temp:
        root = Path(temp)
        inputs = {}
        for row in failures.itertuples():
            fit = simulate(int(row.seed), {"null": 0.0, "weak": 0.03}[row.case])
            regular = test_dtu(fit, [0, 1], empirical=False)[["pvalue", "statistic"]]
            regular.to_csv(root / f"input-{row.seed}.csv", index_label="id")
            inputs[row.seed] = regular
        subprocess.run(["Rscript", "--vanilla", folder / "reference.R", root], check=True)
        for row in failures.itertuples():
            seed = row.seed
            path = root / f"ref-{seed}.csv"
            ref = pd.read_csv(path, dtype={"id": str})
            py = inputs[seed]
            np.testing.assert_array_equal(ref.id, py.index)
            py_pair = float(row.py_location), float(row.py_scale)
            r_pair = float(row.r_location), float(row.r_scale)
            np.testing.assert_allclose(
                ref[["location", "scale"]].to_numpy(),
                np.tile(r_pair, (len(ref), 1)),
                atol=1e-14,
                rtol=0,
            )
            regular = py.pvalue.to_numpy(), py.statistic.to_numpy()
            summary, rows, selected = diagnose(
                py.index.to_numpy().astype(str),
                regular,
                regular,
                py_pair,
                r_pair,
                (ref.lower.iloc[0], ref.upper.iloc[0]),
                ref.p.to_numpy(),
                ref.bh.to_numpy(),
            )
            previous = trace.loc[int(seed)]
            np.testing.assert_array_equal(rows.id, [str(int(previous.transcript))])
            np.testing.assert_array_equal(rows.driver_rank, [int(previous["rank"])])
            native = summary["variants"]["native"]
            np.testing.assert_allclose(
                [native["p_max"], native["bh_max"]],
                [float(row.p_max), float(row.bh_max)],
                atol=1e-12,
                rtol=0,
            )
            summary["sha256"] = {
                name: hashlib.sha256((root / f"{name}-{seed}.csv").read_bytes()).hexdigest()
                for name in ("input", "ref")
            }
            yield seed, (summary, rows, selected)


def run(out, mixtures=False):
    out.mkdir(parents=True, exist_ok=True)
    families = {"skin": skin()}
    if mixtures:
        families.update(mixture_controls())
    summaries = {name: inputs[0] for name, inputs in families.items()}
    for index, filename in ((1, "failures"), (2, "selection")):
        frame = pd.concat([data[index].assign(family=name) for name, data in families.items()])
        frame.to_csv(out / f"{filename}.csv", index=False)
    (out / "summary.json").write_text(json.dumps(summaries, indent=2, allow_nan=False) + "\n")
    failed = False
    for name, summary in summaries.items():
        native = summary["variants"]["native"]
        print(name, native["bh_outside"], "BH failures,", summary["drivers"], "drivers")
        failed |= bool(
            native["p_outside"] or native["bh_outside"] or native["lost"] or native["gained"]
        )
    drift = {
        name: s["refit"]["max_error"] for name, s in summaries.items() if not s["refit"]["passed"]
    }
    if drift:
        print("Refit outside 1e-8:", drift)
        return 2
    return int(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mixtures", action="store_true", help="Include pinned R controls")
    args = parser.parse_args()
    raise SystemExit(run(REPORTS / "latest/sensitivity", args.mixtures))

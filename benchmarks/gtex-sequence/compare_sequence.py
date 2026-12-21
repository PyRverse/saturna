"""Compare Saturna with the committed satuRn reference for one ordered GTEx candidate.

Budgets come unchanged from benchmarks/gse172421/compare.py. Numerical agreement,
decision agreement and coverage are reported separately. Exit 1 if any fails.
"""

import argparse
import gzip
import hashlib
import io
import json
import platform
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import saturna
from benchmarks.gse172421 import compare as gate
from saturna._glm import ModelFitError

HERE = Path(__file__).resolve().parent
COEFFICIENTS = ["coef_intercept", "coef_site"]


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read_inputs(work, name):
    expected = json.loads((HERE / "hashes.json").read_text())[name]
    for filename in ("counts.csv", "design.csv", "excluded.csv"):
        if digest((work / name / filename).read_bytes()) != expected[filename]:
            raise ValueError(f"Unexpected input: {name}/{filename}")
    counts = pd.read_csv(work / name / "counts.csv", index_col=0, dtype=str)
    genes = counts.pop("gene_id")
    counts = counts.astype(float)
    if digest(counts.to_numpy(dtype="<f8").tobytes()) != expected["binary64"]:
        raise ValueError("Count values differ from the R input check")
    design = pd.read_csv(work / name / "design.csv", index_col=0).astype(float)
    return counts, genes, design


def read_reference(name):
    archive = HERE / "archive" / name
    runtime = json.loads((archive / "runtime.json").read_text())
    raw = gzip.decompress((archive / "results.csv.gz").read_bytes())
    if digest(raw) != runtime["results_sha256"] or runtime["candidate"] != name:
        raise ValueError("Stale reference")
    reference = pd.read_csv(io.BytesIO(raw), index_col=0, dtype=str)
    numeric = reference.columns.difference(["model_type", "gene_id"])
    reference[numeric] = reference[numeric].astype(float)
    return reference, runtime


def nearest_ties(frame, column):
    values = frame[column]
    below, above = values[values < 0.05], values[values >= 0.05]
    report = {}
    for side, value in (
        ("below", below.max() if len(below) else None),
        ("at_or_above", above.min() if len(above) else None),
    ):
        report[side] = value if value is None else dict(
            value=float(value), distance=float(abs(value - 0.05)),
            ids=list(frame.index[values == value]),
        )  # fmt: skip
    return report


def evaluate(result, reference, runtime):
    report = gate.evaluate(result, reference, runtime, coefficient="coef_site")
    if "calls" not in report:  # rows are not aligned, nothing else is comparable
        return report | dict(
            numerical_passed=False, decisions_passed=False, coverage_passed=False
        )
    report["guard_failures"] = {
        tool: list(
            frame.index[frame[COEFFICIENTS].abs().gt(30).any(axis=1) | (frame.dispersion > 1e6)]
        )
        for tool, frame in (("saturna", result), ("satuRn", reference))
    }
    decisions = {f"Identical {kind} rejection sets at BH < 0.05" for kind in gate.FAMILIES}
    numerical = [ok for name, ok in report["criteria"].items() if name not in decisions]
    report["numerical_passed"] = all(numerical) and not any(report["guard_failures"].values())
    report["decisions_passed"] = all(c["identical"] for c in report["calls"].values())
    report["coverage_passed"] = report["coverage"]["informative"]
    report["passed"] = (
        report["numerical_passed"] and report["decisions_passed"] and report["coverage_passed"]
    )
    report["all_nearest_ties"] = {
        kind: {"saturna": nearest_ties(result, ours), "satuRn": nearest_ties(reference, theirs)}
        for kind, (ours, theirs) in gate.FAMILIES.items()
    }
    return report


def main(work, name, out):
    counts, genes, design = read_inputs(work, name)
    reference, runtime = read_reference(name)
    out.mkdir(parents=True, exist_ok=True)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            result = gate.run_saturna(counts, genes, design)
        except ModelFitError as error:
            report = dict(
                passed=False, numerical_passed=False, decisions_passed=False,
                coverage_passed=bool(runtime["qualification"]["qualifies"]),
                saturna_error=str(error),
                rejected_models=gate.rejected_models(counts, genes, design),
            )  # fmt: skip
        else:
            text = result.to_csv(float_format="%.17g", lineterminator="\n")
            (out / "saturna.csv").write_text(text, newline="\n")
            report = evaluate(result, reference, runtime)
            report["saturna_sha256"] = digest(text.encode())
    report = dict(candidate=name, qualification=runtime["qualification"]) | report
    report["reference_sha256"] = runtime["results_sha256"]
    report["warnings"] = {
        "saturna": sorted({str(w.message) for w in caught}),
        "satuRn_fit": runtime["fit_warnings"], "satuRn_test": runtime["test_warnings"],
    }  # fmt: skip
    report["python_runtime"] = dict(
        python=platform.python_version(), saturna=saturna.__version__, numpy=np.__version__,
        scipy=scipy.__version__, pandas=pd.__version__,
        blas=np.show_config(mode="dicts")["Build Dependencies"]["blas"].get("version"),
    )  # fmt: skip
    (out / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for key in ("numerical_passed", "decisions_passed", "coverage_passed", "passed"):
        print(f"{name} {key}: {report[key]}")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(main(args.input, args.candidate, args.output))

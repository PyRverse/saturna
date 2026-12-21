"""Compare full fits after the skin screen. Reuse the frozen GSE172421 budgets."""

import argparse
import gzip
import hashlib
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from regular_skin import read_inputs, screen

from benchmarks.gse172421 import compare as gate

HERE = Path(__file__).resolve().parent


def nearest_all(frame, column):
    values = frame[column]

    def nearest(side, method):
        if side.empty:
            return None
        value = float(getattr(side, method)())
        return dict(value=value, distance=abs(value - 0.05), ids=list(side.index[side == value]))

    return dict(
        below=nearest(values[values < 0.05], "max"),
        at_or_above=nearest(values[values >= 0.05], "min"),
    )


def evaluate(result, reference, runtime):
    report = gate.evaluate(result, reference, runtime, coefficient="coef_lower_leg")
    report["guard_failures"] = {}
    for name, frame in (("saturna", result), ("satuRn", reference)):
        bad = frame[["coef_intercept", "coef_lower_leg"]].abs().gt(30).any(axis=1) | (
            frame["dispersion"] > 1e6
        )
        report["guard_failures"][name] = list(frame.index[bad])
    report["numerical_passed"] = report["passed"] and not any(report["guard_failures"].values())
    report["coverage"] = gate.coverage(
        reference.index.to_numpy(), reference.empirical_FDR.to_numpy()
    )
    report["passed"] = report["numerical_passed"] and report["coverage"]["informative"]
    report["all_nearest_ties"] = {
        kind: {"saturna": nearest_all(result, ours), "satuRn": nearest_all(reference, theirs)}
        for kind, (ours, theirs) in gate.FAMILIES.items()
    }
    return report


def main(work, out):
    counts, genes, design = read_inputs(work)
    summary = json.loads((out / "screen.json").read_text())
    if not summary["passed"] or not (0 < summary["scale"] < 1.3) or summary["central"] < 500:
        raise ValueError("Regular screen did not pass")
    if hashlib.sha256((out / "regular.csv").read_bytes()).hexdigest() != summary["regular_sha256"]:
        raise ValueError("Stale screen results")
    regular = pd.read_csv(out / "regular.csv", index_col=0, dtype=str)
    replay = screen(regular.pvalue.to_numpy(float), regular.statistic.to_numpy(float))
    if not replay["passed"] or not regular.index.equals(counts.index):
        raise ValueError("Screen replay failed")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = gate.run_saturna(counts, genes, design)
    if not result.index.equals(counts.index) or not result.gene_id.equals(genes):
        raise ValueError("Input IDs changed")
    result.to_csv(out / "saturna.csv", float_format="%.17g")
    if not np.array_equal(
        result[regular.columns[1:]].to_numpy(float), regular.iloc[:, 1:].to_numpy(float)
    ):
        raise ValueError("Regular fit changed during empirical comparison")
    return compare_reference(result, out, caught)


def compare_reference(result, out, caught):
    runtime = json.loads((HERE / "archive/runtime.json").read_text())
    path = HERE / "archive/results.csv.gz"
    raw = gzip.decompress(path.read_bytes())
    if hashlib.sha256(raw).hexdigest() != runtime["results_sha256"]:
        raise ValueError("Stale reference")
    reference = pd.read_csv(path, index_col=0, dtype=str)
    numeric = reference.columns.difference(["model_type", "gene_id"])
    reference[numeric] = reference[numeric].astype(float)
    report = evaluate(result, reference, runtime)
    report["warnings"] = [str(w.message) for w in caught]
    report["saturna_sha256"] = hashlib.sha256((out / "saturna.csv").read_bytes()).hexdigest()
    (out / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(report["criteria"], report["coverage"]["informative"])
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(main(args.input, args.output))

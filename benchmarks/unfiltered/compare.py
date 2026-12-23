"""Compare Saturna with satuRn on inputs that keep transcripts it cannot fit normally.

The limits are those written in README.md. Exit status 0 means all of them were met.
"""

import argparse
import gzip
import hashlib
import json
import platform
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import saturna

HERE = Path(__file__).resolve().parent
PASILLA, GSE = HERE.parent / "pasilla", HERE.parent / "gse172421"
REGULAR = {"rtol": 2e-8, "atol": 2e-10}
EMPIRICAL = {"rtol": 3e-6, "atol": 3e-8}
NULL_LIMIT = 1e-5
FIT = ("dispersion", "residual_df", "variance_posterior", "df_posterior")
TEST = {"estimate": "estimates", "standard_error": "se", "statistic": "t", "pvalue": "pval",
        "fdr": "regular_FDR"}
CALIBRATED = {"empirical_pvalue": "empirical_pval", "empirical_fdr": "empirical_FDR"}


def read(path):
    path = path if path.exists() else path.with_suffix(".csv.gz")
    raw = gzip.open(path, "rt") if path.suffix == ".gz" else open(path)
    with raw as handle:
        return pd.read_csv(handle, index_col=0, na_values=["NA"], low_memory=False)


def load(name, folder):
    """Counts, genes, design and, for each contrast, satuRn's table and fitted null."""
    if name == "pasilla":
        counts, design = read(PASILLA / "inputs/counts.csv"), read(PASILLA / "inputs/design.csv")
        counts = counts.drop(columns="analysis_set")
        runtime = json.loads((PASILLA / "reference/runtime.json").read_text())
        null = runtime["analyses"]["unrestricted"]["empirical_null"]
        contrasts = {"knockdown": ([0, 1, 0], read(PASILLA / "reference/unrestricted.csv"), null)}
    elif name == "gse172421":
        expected = json.loads((GSE / "manifest.json").read_text())["external_sha256"]
        for file in ("counts.csv", "design.csv"):
            if hashlib.sha256((folder / file).read_bytes()).hexdigest() != expected[file]:
                raise ValueError(f"{file} is not the input the reference was made from")
        counts, design = read(folder / "counts.csv"), read(folder / "design.csv")
        runtime = json.loads((GSE / "reference/runtime.json").read_text())
        contrasts = {"HCC827": ([0, 1], read(GSE / "reference/results.csv"),
                                runtime["empirical_null"])}
    else:
        counts, design = read(folder / "counts.csv"), read(folder / "design.csv")
        runtime = json.loads((folder / "runtime.json").read_text())
        contrasts = {label: (vector, read(folder / f"{label}.csv"), runtime["null"][label])
                     for label, vector in (("Contrast1", [0, -1, 1]), ("Contrast2", [-1, 0, 1]))}
    return counts, counts.pop("gene_id"), design.astype(float), contrasts


def difference(ours, theirs, limits):
    ours, theirs = np.asarray(ours, dtype=float), np.asarray(theirs, dtype=float)
    both = np.isfinite(ours) & np.isfinite(theirs)
    error, size = np.abs(ours - theirs)[both], np.abs(theirs[both])
    outside = error > limits["atol"] + limits["rtol"] * size
    return {"max_absolute": float(error.max()),
            "max_relative": float((error[size > 0] / size[size > 0]).max()),
            "outside_limit": int(outside.sum()),
            "missing_only_in_saturna": int((np.isnan(ours) & ~np.isnan(theirs)).sum()),
            "missing_only_in_satuRn": int((~np.isnan(ours) & np.isnan(theirs)).sum())}


def calls(ours, theirs):
    a, b = np.asarray(ours) < 0.05, np.asarray(theirs) < 0.05
    return {"saturna": int(a.sum()), "satuRn": int(b.sum()), "both": int((a & b).sum())}


def compare_fit(fitted, reference, rows=slice(None)):
    table = {f"coef_{name}": difference(fitted.coefficients[rows, j],
                                        reference[f"coef_{name}"][rows], REGULAR)
             for j, name in enumerate(fitted.coefficient_names)}
    return table | {name: difference(getattr(fitted, name)[rows], reference[name][rows], REGULAR)
                    for name in FIT}


def compare_contrast(result, reference, null):
    quantities = {ours: difference(result[ours], reference[theirs], REGULAR)
                  for ours, theirs in TEST.items()}
    calibrated = {ours: difference(result[ours], reference[theirs], EMPIRICAL)
                  for ours, theirs in CALIBRATED.items()}
    fitted = result.attrs["empirical_null"]
    return {"tested": {"saturna": int(result["pvalue"].notna().sum()),
                       "satuRn": int(reference["pval"].notna().sum())},
            "quantities": quantities, "empirical_quantities": calibrated,
            "regular_calls": calls(result["fdr"], reference["regular_FDR"]),
            "empirical_calls": calls(result["empirical_fdr"], reference["empirical_FDR"]),
            "null_difference": {key: abs(fitted[key] - null[key]) for key in ("location", "scale")}}


def agrees(table):
    return all(not (row["outside_limit"] or row["missing_only_in_saturna"]
                    or row["missing_only_in_satuRn"]) for row in table.values())


def same(counts):
    return counts["saturna"] == counts["satuRn"] == counts["both"]


def run(name, folder, divergent):
    counts, genes, design, contrasts = load(name, folder)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        start = time.process_time()
        fitted = saturna.fit_dtu(counts, genes, design, divergent=divergent)
        seconds = time.process_time() - start
        results = {label: saturna.test_dtu(fitted, vector)
                   for label, (vector, _, _) in contrasts.items()}
    first = next(iter(contrasts.values()))[1]
    assert all(list(r.index) == list(contrasts[k][1].index) for k, r in results.items())
    status, number = np.unique(fitted.status, return_counts=True)
    ordinary = fitted.status != "refitted"
    report = {
        "divergent": divergent, "transcripts": len(counts), "samples": counts.shape[1],
        "fit_cpu_seconds": round(seconds, 2),
        "status": {str(k): int(v) for k, v in zip(status, number, strict=True)},
        "warnings": [str(w.message) for w in caught],
        "fit": compare_fit(fitted, first),
        "contrasts": {label: compare_contrast(results[label], reference, null)
                      for label, (_, reference, null) in contrasts.items()},
    }
    tests = report["contrasts"].values()
    if ordinary.all():
        report["criteria"] = {
            "regular quantities and missing values": agrees(report["fit"]) and all(
                agrees(t["quantities"]) for t in tests),
            "regular calls": all(same(t["regular_calls"]) for t in tests),
            "empirical calls": all(same(t["empirical_calls"]) for t in tests),
            "empirical null within 1e-5": all(
                v < NULL_LIMIT for t in tests for v in t["null_difference"].values()),
        }
    else:
        own = compare_fit(fitted, first, ordinary)
        report["not_refitted"] = own
        report["criteria"] = {"coefficients and dispersions of transcripts not refitted": agrees(
            {k: v for k, v in own.items() if k.startswith("coef_") or k == "dispersion"})}
    report["empirical values within the older budget (reported only)"] = all(
        agrees(t["empirical_quantities"]) for t in tests)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=["pasilla", "gse172421", "vignette"])
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path, default=Path("reports/latest/unfiltered"))
    args = parser.parse_args()
    if args.name != "pasilla" and args.input is None:
        parser.error(f"{args.name} needs --input; see README.md")
    modes = ["satuRn", "refit"] if args.name == "gse172421" else ["refit"]
    runs = [run(args.name, args.input, mode) for mode in modes]
    report = {
        "name": args.name, "passed": all(all(r["criteria"].values()) for r in runs),
        "python_runtime": {"python": platform.python_version(), "saturna": saturna.__version__,
                           "numpy": np.__version__, "scipy": scipy.__version__},
        "runs": runs,
    }
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / f"{args.name}.json"
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8",
                    newline="\n")
    print(json.dumps(report, indent=1))
    raise SystemExit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()

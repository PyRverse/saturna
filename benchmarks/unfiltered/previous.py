"""Compare two versions of Saturna on inputs that the older one accepts.

Run `fit` once with each version, then `compare` the two files; see README.md. A change
is given in absolute terms and as a fraction of the limit against satuRn in README.md.
"""

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import saturna

ROOT = Path(__file__).resolve().parents[2]
SYNTHETIC = {"balanced": [0, 1], "unequal_df": [0, 1], "empirical": [0, 1],
             "covariate": [0, 1, 0.5]}
FOLDERS = ("gse172421", "artery", "skin", "heart")
FIT = ("coefficients", "covariance_unscaled", "dispersion", "residual_df",
       "variance_posterior", "df_posterior")
TEST = ("estimate", "standard_error", "df", "statistic", "pvalue", "fdr",
        "empirical_pvalue", "empirical_fdr")


def read(folder):
    counts = pd.read_csv(folder / "counts.csv", index_col=0)
    return counts, pd.read_csv(folder / "design.csv", index_col=0).astype(float)


def inputs(folders):
    """Yield name, counts, genes, design and contrast."""
    for name, contrast in SYNTHETIC.items():
        counts, design = read(ROOT / "datasets" / name)
        yield name, counts, counts.pop("gene_id"), design, contrast
    counts, design = read(ROOT / "benchmarks/pasilla/inputs")
    counts = counts[counts.pop("analysis_set") == "primary"]
    genes = counts["gene_id"]
    yield "pasilla", counts.drop(columns="gene_id"), genes, design, [0, 1, 0]
    for name in FOLDERS:
        if folders[name] is None:
            continue
        counts, design = read(folders[name])
        if name == "gse172421":
            excluded = (ROOT / "benchmarks/gse172421/posthoc-genes.txt").read_text().split()
            counts = counts[~counts["gene_id"].isin(excluded)]
        genes = counts["gene_id"]
        yield name, counts.drop(columns="gene_id"), genes, design, [0, 1]


def fit(path, folders):
    arrays = {}
    for name, counts, genes, design, contrast in inputs(folders):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            fitted = saturna.fit_dtu(counts, genes, design)
            result = saturna.test_dtu(fitted, contrast)
        arrays |= {f"{name}/{key}": getattr(fitted, key) for key in FIT}
        arrays |= {f"{name}/{key}": result[key].to_numpy(dtype=float) for key in TEST}
        print(name, counts.shape, flush=True)
    np.savez_compressed(path, **arrays)


def compare(old, new):
    if set(old.files) != set(new.files):
        raise ValueError("The two files cover different inputs")
    report = {}
    for name in dict.fromkeys(key.split("/")[0] for key in old.files):
        a, b = ({key: data[f"{name}/{key}"] for key in FIT + TEST} for data in (old, new))
        quantities, changed = {}, 0
        for key in FIT + TEST:
            if not np.array_equal(np.isnan(a[key]), np.isnan(b[key])):
                raise ValueError(f"{name}: missing values of {key} changed")
            if np.isnan(a[key]).all():
                continue
            limit = ((3e-8 + 3e-6 * np.abs(a[key])) if key.startswith("empirical")
                     else (2e-10 + 2e-8 * np.abs(a[key])))
            change = np.abs(a[key] - b[key])
            quantities[key] = {"max_absolute": float(np.nanmax(change)),
                               "max_fraction_of_limit": float(np.nanmax(change / limit))}
        calls = {}
        for label, key in (("regular", "fdr"), ("empirical", "empirical_fdr")):
            before, after = a[key] < 0.05, b[key] < 0.05
            calls[f"{label}_calls"] = [int(before.sum()), int(after.sum())]
            changed += int((before != after).sum())
        report[name] = calls | {"calls_changed": changed, "quantities": quantities}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("fit")
    run.add_argument("output", type=Path)
    for name in FOLDERS:
        run.add_argument(f"--{name}", type=Path, help="folder with counts.csv and design.csv")
    check = commands.add_parser("compare")
    check.add_argument("old", type=Path)
    check.add_argument("new", type=Path)
    args = parser.parse_args()
    if args.command == "fit":
        fit(args.output, vars(args))
    else:
        print(json.dumps(compare(np.load(args.old), np.load(args.new)), indent=2))


if __name__ == "__main__":
    main()

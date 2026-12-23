"""Run the satuRn vignette in Python and compare every step with R; see README.md.

Exit status 0 means that all limits in README.md were met.
"""

import argparse
import json
import platform
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import saturna

REGULAR = {"rtol": 2e-8, "atol": 2e-10}
EMPIRICAL = {"rtol": 3e-6, "atol": 3e-8}
NULL_LIMIT, PLOT_LIMIT = 1e-5, 1e-9
COLUMNS = {"estimate": "estimates", "standard_error": "se", "df": "df", "statistic": "t",
           "pvalue": "pval", "fdr": "regular_FDR"}
CALIBRATED = {"empirical_pvalue": "empirical_pval", "empirical_fdr": "empirical_FDR"}
HSD, TNC, TMEM = ("VISp.L5_IT_VISp_Hsd11b1_Endou", "ALM.L5_IT_ALM_Tnc",
                  "ALM.L5_IT_ALM_Tmem163_Dmrtb1")
CONTRASTS = {"Contrast1": f"group{HSD} - group{TNC}", "Contrast2": f"group{HSD} - group{TMEM}"}
FIGURE = ["ENSMUST00000081554", "ENSMUST00000195963", "ENSMUST00000132062"]


def workflow(folder):
    """The steps of the vignette, as a user would write them."""
    counts = pd.read_csv(folder / "counts.csv", index_col=0)
    cells = pd.read_csv(folder / "cells.csv", index_col="sample_name")
    tx2gene = pd.read_csv(folder / "tx2gene.csv", index_col="isoform_id")["gene_id"]

    counts.index = counts.index.str.replace(r"\..*", "", regex=True)
    counts = counts[counts.index.isin(tx2gene.index)]
    genes = tx2gene[counts.index]
    several = genes.duplicated(keep=False)
    counts, genes = counts[several], genes[several]
    keep = saturna.filter_transcripts(counts, group=cells["brain_region"], min_count=10,
                                      min_total_count=30, large_n=20, min_prop=0.7)
    counts, genes = counts[keep], genes[keep]

    cells["group"] = cells["brain_region"] + "." + cells["cluster"]
    start = time.process_time()
    fit = saturna.fit_dtu(counts, genes, "~ 0 + group", samples=cells)
    seconds = time.process_time() - start
    return keep, counts, genes, cells, fit, saturna.test_dtu(fit, CONTRASTS), seconds


def difference(ours, theirs, limits):
    error, size = np.abs(ours - theirs), np.abs(theirs)
    both = error.notna()
    return {"max_absolute": float(error[both].max()),
            "max_relative": float((error / size)[both & (size > 0)].max()),
            "outside_limit": int((error > limits["atol"] + limits["rtol"] * size).sum()),
            "missing_in_one_only": int((ours.isna() != theirs.isna()).sum())}


def compare_calls(ours, theirs):
    a, b = ours < 0.05, theirs < 0.05
    return {"saturna": int(a.sum()), "satuRn": int(b.sum()),
            "only_in_saturna": list(a.index[a & ~b]), "only_in_satuRn": list(a.index[b & ~a])}


def compare_plots(folder, counts, cells, fit, result):
    """Largest difference between the numbers in both sets of usage plots."""
    import matplotlib

    matplotlib.use("Agg")
    plotted = pd.read_csv(folder / "plotted.csv")
    chosen = list(dict.fromkeys(plotted["isoform_id"]))
    figure = saturna.plot_dtu(counts, fit, result, cells["group"], transcripts=chosen,
                              levels=[HSD, TNC], summary="fitted")
    top = saturna.plot_dtu(counts, fit, result, cells["group"], levels=[HSD, TNC], top=6)
    top = [ax.get_title(loc="left").split("\n")[0] for ax in top.axes]
    worst = dict.fromkeys(("usage", "gene_total", "fitted_usage"), 0.0)
    for ax, transcript in zip(figure.axes, chosen, strict=True):
        table = plotted[plotted["isoform_id"] == transcript]
        marks = {name: [c for c in ax.collections if c.get_label() == name]
                 for name in ("samples", "fitted mean")}
        for index, label in enumerate(("violin1", "violin2")):
            rows = table[(table["group"] == label) & table["usage"].notna()]
            points, fitted = marks["samples"][index], marks["fitted mean"][index]
            pairs = {"usage": (points.get_offsets()[:, 1], rows["usage"]),
                     "gene_total": ((points.get_sizes() - 12) / 90
                                    * table.loc[table["usage"].notna(), "total"].max(),
                                    rows["total"]),
                     "fitted_usage": (fitted.get_offsets()[:, 1], rows["fitted"].iloc[:1])}
            for name, (ours, theirs) in pairs.items():
                # Both are sorted: the order of the cells within a group is not compared.
                gap = np.abs(np.sort(ours) - np.sort(theirs)).max()
                worst[name] = max(worst[name], float(gap))
    return {"transcripts": len(chosen), "max_absolute": worst,
            "same_top_six": top == chosen[3:9] if len(chosen) == 9 else set(top) <= set(chosen)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="folder written by reference.R")
    parser.add_argument("--output", type=Path, default=Path("reports/latest/vignette.json"))
    args = parser.parse_args()
    runtime = json.loads((args.input / "runtime.json").read_text())
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        keep, counts, genes, cells, fit, results, seconds = workflow(args.input)
    kept_in_r = pd.read_csv(args.input / "keep.csv", index_col=0)["keep"]
    status = pd.Series(fit.status, index=fit.transcript_ids)

    contrasts = {}
    for name, result in results.items():
        theirs = pd.read_csv(args.input / f"{name}.csv", index_col=0)
        ours = result.loc[theirs.index]
        null = result.attrs["empirical_null"]
        top = [table[column].dropna().sort_values(kind="stable").index[:10].tolist()
               for table, column in ((ours, "empirical_pvalue"), (theirs, "empirical_pval"))]
        contrasts[name] = {
            "tested": {"saturna": int(result["pvalue"].notna().sum()),
                       "satuRn": int(theirs["pval"].notna().sum())},
            "regular": {a: difference(ours[a], theirs[b], REGULAR) for a, b in COLUMNS.items()},
            "empirical": {a: difference(ours[a], theirs[b], EMPIRICAL)
                          for a, b in CALIBRATED.items()},
            "regular_calls": compare_calls(ours["fdr"], theirs["regular_FDR"]),
            "empirical_calls": compare_calls(ours["empirical_fdr"], theirs["empirical_FDR"]),
            "null": {key: {"saturna": null[key], "satuRn": runtime["null"][name][key]}
                     for key in ("location", "scale")},
            "top_ten": {"saturna": top[0], "satuRn": top[1]},
        }
    extra = status.drop(theirs.index)
    plots = compare_plots(args.input, counts, cells, fit, results["Contrast1"])
    tables = contrasts.values()
    criteria = {
        "1 same filter": bool((keep == kept_in_r.loc[keep.index]).all()
                              and len(keep) == len(kept_in_r)),
        "2 same transcripts tested": bool((extra == "single_transcript").all()) and all(
            row["missing_in_one_only"] == 0 for t in tables for row in t["regular"].values()),
        "3 regular values": all(
            row["outside_limit"] == 0 for t in tables for row in t["regular"].values()),
        "4 same calls": not any(
            t[kind][side] for t in tables for kind in ("regular_calls", "empirical_calls")
            for side in ("only_in_saturna", "only_in_satuRn")),
        "5 empirical null": all(abs(value["saturna"] - value["satuRn"]) < NULL_LIMIT
                                for t in tables for value in t["null"].values()),
        "6 same top ten": all(t["top_ten"]["saturna"] == t["top_ten"]["satuRn"] for t in tables),
        "7 plotted values": plots["same_top_six"] and all(
            value < PLOT_LIMIT for value in plots["max_absolute"].values()),
    }
    report = {
        "passed": all(criteria.values()), "criteria": criteria,
        "older budget for empirical values met (no criterion)": all(
            row["outside_limit"] == 0 for t in tables for row in t["empirical"].values()),
        "reference": {"R": runtime["R"], "packages": runtime["packages"]},
        "python": {"python": platform.python_version(), "saturna": saturna.__version__,
                   "numpy": np.__version__, "scipy": scipy.__version__,
                   "pandas": pd.__version__},
        "fit_cpu_seconds": {"saturna": round(seconds, 2), "satuRn": runtime["fit_cpu_seconds"]},
        "transcripts": {
            "after dropping genes with one transcript": len(keep),
            "kept by the filter": {"saturna": int(keep.sum()), "satuRn": int(kept_in_r.sum())},
            "in satuRn's table": len(theirs), "single_transcript in Saturna": len(extra)},
        "status": {str(k): int(v) for k, v in status.value_counts().items()},
        "warnings": [str(w.message) for w in caught],
        "contrasts": contrasts, "plots": plots,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=1, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")
    print(json.dumps(report, indent=1))
    raise SystemExit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()

"""Compare stage_wise_test with stageR on four real data sets; see README.md."""

import argparse
import json
import platform
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import saturna

BENCHMARKS = Path(__file__).resolve().parents[1]
RTOL, ATOL = 1e-10, 1e-11
KINDS = {"regular": "pval", "empirical": "empirical_pval"}
ALPHAS = (0.05, 0.2)
HSD, TNC, TMEM = "VISp.L5_IT_VISp_Hsd11b1_Endou", "ALM.L5_IT_ALM_Tnc", \
    "ALM.L5_IT_ALM_Tmem163_Dmrtb1"


def prepare(work, vignette):
    """Write satuRn's p-values, transcript and gene of each data set."""
    work.mkdir(parents=True, exist_ok=True)
    tables = {
        "pasilla": pd.read_csv(BENCHMARKS / "pasilla/reference/primary.csv", index_col=0),
        "gse172421": pd.read_csv(BENCHMARKS / "gse172421/reference/results.csv.gz", index_col=0),
        "heart": pd.read_csv(BENCHMARKS / "gtex-sequence/archive/heart/results.csv.gz",
                             index_col=0)}
    genes = pd.read_csv(vignette / "tx2gene.csv", index_col="isoform_id")["gene_id"]
    for name in ("Contrast1", "Contrast2"):
        table = pd.read_csv(vignette / f"{name}.csv", index_col=0)
        tables[f"vignette-{name}"] = table.assign(gene_id=genes[table.index])
    for name, table in tables.items():
        table = table[["gene_id", *KINDS.values()]].set_axis(["gene_id", *KINDS], axis=1)
        table.to_csv(work / f"{name}.csv", index_label="transcript_id", float_format="%.17g",
                     na_rep="NA", lineterminator="\n")


def read(folder, drop=()):
    counts = pd.read_csv(folder / "counts.csv", index_col=0).drop(columns=list(drop))
    design = pd.read_csv(folder / "design.csv", index_col=0).astype(float)
    return counts, counts.pop("gene_id"), design


def own_results(work, gse, gtex, vignette):
    """Saturna's results from the counts of each data set."""
    counts, genes, design = read(BENCHMARKS / "pasilla/inputs")
    counts = counts[counts.pop("analysis_set") == "primary"]
    yield "pasilla", saturna.dtu(counts, genes[counts.index], design, "knockdown")
    yield "gse172421", saturna.dtu(*read(gse), "HCC827", divergent="satuRn")
    yield "heart", saturna.dtu(*read(gtex / "heart"), "site")
    counts = pd.read_csv(vignette / "counts.csv", index_col=0)
    counts.index = counts.index.str.replace(r"\..*", "", regex=True)
    cells = pd.read_csv(vignette / "cells.csv", index_col="sample_name")
    kept = pd.read_csv(work / "vignette-Contrast1.csv", index_col=0)
    group = cells["brain_region"] + "." + cells["cluster"]
    design = pd.get_dummies(group).astype(float)
    results = saturna.dtu(counts.loc[kept.index], kept["gene_id"], design, {
        "vignette-Contrast1": f"{HSD} - {TNC}", "vignette-Contrast2": f"{HSD} - {TMEM}"})
    yield from results.items()


def difference(ours, theirs):
    error = (ours - theirs).abs()
    return {"max_absolute": float(error.max()) if error.notna().any() else 0.0,
            "outside_limit": int((error > ATOL + RTOL * theirs.abs()).sum()),
            "missing_in_one_only": int((ours.isna() != theirs.isna()).sum())}


def compare_calls(ours, theirs, label, alpha):
    """Significant genes and transcripts of both tools."""
    report = {}
    gene, transcript = theirs[f"gene_{label}"] <= alpha, theirs[f"transcript_{label}"] <= alpha
    names = ours["gene_id"]
    for level, a, b in (("genes", set(names[ours["gene_significant"]]), set(names[gene])),
                        ("transcripts", set(ours.index[ours["transcript_significant"]]),
                         set(ours.index[transcript]))):
        report[level] = {"saturna": len(a), "stageR": len(b), "only_in_saturna": sorted(a - b),
                         "only_in_stageR": sorted(b - a)}
    return report


def differs(calls):
    return any(row["only_in_saturna"] or row["only_in_stageR"] for row in calls.values())


def compare(work, gse, gtex, vignette, output):
    report = {"same_pvalues": {}, "whole_analysis": {}, "vignette_code": {}}
    passed = {"A": True, "B": True}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        own = dict(own_results(work, gse, gtex, vignette))
    for name, result in own.items():
        inputs = pd.read_csv(work / f"{name}.csv", index_col=0)
        theirs = pd.read_csv(work / "stageR" / f"{name}.csv", index_col=0)
        assert list(inputs.index) == list(theirs.index) == list(result.index)
        shared = inputs.rename(columns={"regular": "pvalue", "empirical": "empirical_pvalue"})
        for kind in KINDS:
            for alpha in ALPHAS:
                label, key = f"{kind}_{alpha}", f"{name}, {kind}, {alpha}"
                same = saturna.stage_wise_test(shared, alpha, pvalues=kind)
                gene = theirs[f"gene_{label}_tested"].where(inputs[kind].notna())
                row = {"gene_fdr": difference(same["gene_fdr"], gene),
                       "transcripts": difference(same["transcript_pvalue_adjusted"],
                                                 theirs[f"transcript_{label}_tested"]),
                       "calls": compare_calls(same, theirs, f"{label}_tested", alpha)}
                passed["A"] &= not differs(row["calls"]) and not any(
                    row[part][check] for part in ("gene_fdr", "transcripts")
                    for check in ("outside_limit", "missing_in_one_only"))
                report["same_pvalues"][key] = row
                full = saturna.stage_wise_test(result, alpha, pvalues=kind)
                calls = compare_calls(full, theirs, f"{label}_tested", alpha)
                passed["B"] &= not differs(calls)
                report["whole_analysis"][key] = {
                    **calls, "closest_gene_to_alpha": float((gene - alpha).abs().min())}
                if inputs[kind].isna().any():
                    gap = same["gene_fdr"] - theirs[f"gene_{label}_vignette"]
                    report["vignette_code"][key] = {
                        "genes_without_result": int(
                            inputs["gene_id"][inputs[kind].isna()].nunique()),
                        "largest_change_of_gene_fdr": float(gap.abs().max()),
                        "calls": compare_calls(same, theirs, f"{label}_vignette", alpha)}
    runtime = json.loads((work / "stageR/runtime.json").read_text())
    report = {"passed": bool(np.all(list(passed.values()))),
              "criteria": {"A same p-values": bool(passed["A"]),
                           "B whole analysis": bool(passed["B"])},
              "reference": runtime,
              "python": {"python": platform.python_version(), "saturna": saturna.__version__,
                         "numpy": np.__version__, "scipy": scipy.__version__,
                         "pandas": pd.__version__}, **report}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=1, allow_nan=False) + "\n", encoding="utf-8",
                      newline="\n")
    print(json.dumps(report, indent=1))
    raise SystemExit(0 if report["passed"] else 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("prepare")
    command.add_argument("work", type=Path)
    command.add_argument("vignette", type=Path)
    command = commands.add_parser("compare")
    for name in ("work", "gse", "gtex", "vignette"):
        command.add_argument(name, type=Path)
    command.add_argument("--output", type=Path, default=Path("reports/latest/stagewise.json"))
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.work, args.vignette)
    else:
        compare(args.work, args.gse, args.gtex, args.vignette, args.output)


if __name__ == "__main__":
    main()

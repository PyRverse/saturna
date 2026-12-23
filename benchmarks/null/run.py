"""Count false calls in simulated studies without differences; see README.md."""

import argparse
import json
import platform
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import binomtest

import saturna

# Median and log SD of the gene mean, median and log SD of the precision, log SD of depth.
SETTINGS = {"ordinary": (300, 1.0, 60, 0.8, 0.2), "noisy": (60, 1.0, 20, 1.0, 0.4)}
SIZES, REPLICATES, IN_R = (3, 5, 10), 500, 20
GENES, MOST = 500, 5
LEVELS = (0.05, 0.01, 0.001)
KINDS = {"regular": ("pvalue", "fdr"), "empirical": ("empirical_pvalue", "empirical_fdr")}
REGULAR_LIMIT, NULL_LIMIT = {"rtol": 2e-8, "atol": 2e-10}, 1e-5


def simulate(setting, size, index):
    """One data set without differences: counts, genes and the group of each sample."""
    mean, mean_sd, precision, precision_sd, depth_sd = SETTINGS[setting]
    rng = np.random.default_rng([20261223, list(SETTINGS).index(setting), size, index])
    present = np.arange(MOST) >= MOST - rng.integers(2, MOST + 1, GENES)[:, None]
    average = rng.gamma(2, size=(GENES, MOST)) * present
    average /= average.sum(axis=1, keepdims=True)
    precision = np.exp(rng.normal(np.log(precision), precision_sd, GENES))
    mean = np.exp(rng.normal(np.log(mean), mean_sd, GENES))
    depth = np.exp(rng.normal(0, depth_sd, 2 * size))
    expected = np.outer(mean, depth)
    totals = rng.negative_binomial(5, 5 / (5 + expected))
    # Gamma draws with zero shape are zero; the tiny amount avoids dividing by zero.
    shape = np.repeat((average * precision[:, None])[:, None], 2 * size, axis=1)
    usage = rng.gamma(shape) + 1e-300 * present[:, None]
    usage /= usage.sum(axis=2, keepdims=True)
    counts = rng.multinomial(totals, usage).transpose(0, 2, 1)[present]
    names = [f"g{gene}.{k}" for gene, k in zip(*np.nonzero(present), strict=True)]
    genes = pd.Series([name.split(".")[0] for name in names], index=names)
    counts = pd.DataFrame(counts, index=names, columns=[f"s{i}" for i in range(2 * size)])
    return counts, genes, pd.Series(np.repeat(["a", "b"], size), index=counts.columns)


def analyse(counts, genes, group, divergent="refit"):
    keep = saturna.filter_transcripts(counts, group=group)
    design = pd.DataFrame({"intercept": 1.0, "b": (group == "b").astype(float)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        fit = saturna.fit_dtu(counts[keep], genes[keep], design, divergent=divergent)
        return saturna.test_dtu(fit, "b")


def describe(result):
    null = result.attrs["empirical_null"]
    row = {"tested": int(result["pvalue"].notna().sum()),
           "refitted": int((result["status"] == "refitted").sum()),
           "location": null.get("location"), "scale": null.get("scale")}
    for kind, (pvalue, fdr) in KINDS.items():
        values = result[pvalue].dropna()
        for level in LEVELS:
            row[f"{kind}_below_{level}"] = float((values < level).mean()) if len(values) else None
        row[f"{kind}_calls"] = int((result[fdr] < 0.05).sum()) if len(values) else None
    return row


def summarise(table):
    rows = []
    for (setting, size), part in table.groupby(["setting", "per_group"], sort=False):
        row = {"setting": setting, "per_group": int(size), "data_sets": len(part),
               "mean_tested": float(part["tested"].mean()),
               "with_refitted": int((part["refitted"] > 0).sum()),
               "mean_scale": float(part["scale"].mean()),
               "scale_range": [float(part["scale"].min()), float(part["scale"].max())]}
        for kind in KINDS:
            part_kind = part.dropna(subset=[f"{kind}_calls"])
            calls, n = part_kind[f"{kind}_calls"], len(part_kind)
            any_call = int((calls > 0).sum())
            interval = binomtest(any_call, n).proportion_ci(0.95, method="exact")
            shares = {}
            for level in LEVELS:
                values = part_kind[f"{kind}_below_{level}"]
                error = values.std(ddof=1) / np.sqrt(n)
                shares[str(level)] = {
                    "mean": float(values.mean()), "standard_error": float(error),
                    "range": [float(values.min()), float(values.max())],
                    "too_large": bool(values.mean() - 2 * error > level)}
            row[kind] = {"with_results": n, "share_of_pvalues_below": shares,
                         "data_sets_with_a_call": any_call, "rate": any_call / n,
                         "interval": [float(interval.low), float(interval.high)],
                         "rate_too_large": bool(interval.low > 0.05),
                         "mean_calls": float(calls.mean()), "most_calls": int(calls.max())}
        rows.append(row)
    return rows


def write_json(path, value):
    path.write_text(json.dumps(value, indent=1, allow_nan=False) + "\n", encoding="utf-8",
                    newline="\n")


def run_simulation(output, replicates):
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    for setting in SETTINGS:
        for size in SIZES:
            for index in range(replicates):
                rows.append({"setting": setting, "per_group": size, "index": index,
                             **describe(analyse(*simulate(setting, size, index)))})
            print(setting, size, "done", flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output / "data-sets.csv", index=False, float_format="%.6g",
                 lineterminator="\n")
    write_json(output / "summary.json", {
        "protocol": "benchmarks/null/README.md",
        "python": {"python": platform.python_version(), "saturna": saturna.__version__,
                   "numpy": np.__version__, "scipy": scipy.__version__},
        "summary": summarise(table)})


def subset():
    return [(setting, size, index) for setting in SETTINGS for size in SIZES
            for index in range(IN_R)]


def export(work):
    for setting, size, index in subset():
        folder = work / f"{setting}-{size}-{index}"
        folder.mkdir(parents=True, exist_ok=True)
        counts, genes, _ = simulate(setting, size, index)
        counts.insert(0, "gene_id", genes)
        counts.to_csv(folder / "counts.csv", index_label="isoform_id", lineterminator="\n")


def compare_one(ours, theirs, null):
    """Whether one data set meets the limits, and the calls that differ."""
    single = ours["status"].isin(["single_transcript", "no_reads"])
    same_rows = list(ours.index[~single]) == list(theirs.index)
    ours = ours.loc[theirs.index]
    limit = REGULAR_LIMIT["atol"] + REGULAR_LIMIT["rtol"] * theirs["pval"].abs()
    calls = {}
    for kind, (_, fdr) in KINDS.items():
        a, b = ours[fdr] < 0.05, theirs[f"{kind}_FDR"] < 0.05
        calls[kind] = {"both": int((a & b).sum()), "only_in_saturna": list(a.index[a & ~b]),
                       "only_in_satuRn": list(a.index[b & ~a])}
    fitted = ours.attrs["empirical_null"]
    gaps = {key: abs(fitted[key] - null[key]) for key in ("location", "scale")}
    error = (ours["pvalue"] - theirs["pval"]).abs()
    checks = {"same rows": same_rows,
              "same missing values": bool((ours["pvalue"].isna() == theirs["pval"].isna()).all()),
              "regular p-values": bool(not (error > limit).any()),
              "empirical null": max(gaps.values()) < NULL_LIMIT,
              "calls": not any(c["only_in_saturna"] or c["only_in_satuRn"]
                               for c in calls.values())}
    return checks, calls, {"pvalue": float(error.max()), **gaps, "empirical_pvalue": float(
        (ours["empirical_pvalue"] - theirs["empirical_pval"]).abs().max())}


def compare(work, output):
    output.mkdir(parents=True, exist_ok=True)
    failures, changed, refitted = [], [], 0
    worst = dict.fromkeys(("pvalue", "location", "scale", "empirical_pvalue"), 0.0)
    total = {kind: 0 for kind in KINDS}
    filters = True
    runtime = json.loads((work / "runtime.json").read_text())
    for setting, size, index in subset():
        name = f"{setting}-{size}-{index}"
        data = simulate(setting, size, index)
        kept = pd.read_csv(work / name / "keep.csv", index_col=0)["keep"]
        filters &= bool((saturna.filter_transcripts(data[0], group=data[2]) == kept).all())
        theirs = pd.read_csv(work / name / "result.csv", index_col=0)
        null = runtime["null"][name]
        ours = analyse(*data)
        if (ours["status"] == "refitted").any():
            refitted += 1
            _, calls, _ = compare_one(ours, theirs, null)
            if any(c["only_in_saturna"] or c["only_in_satuRn"] for c in calls.values()):
                changed.append({"data_set": name, "calls": calls})
            ours = analyse(*data, divergent="satuRn")
        checks, calls, gaps = compare_one(ours, theirs, null)
        for kind in KINDS:
            total[kind] += calls[kind]["both"] + len(calls[kind]["only_in_satuRn"])
        for key, value in gaps.items():
            worst[key] = max(worst[key], value)
        if not all(checks.values()):
            failures.append({"data_set": name, "checks": checks, "calls": calls, "gaps": gaps})
    report = {"passed": filters and not failures, "data_sets": len(subset()),
              "reference": {key: runtime[key] for key in ("R", "packages")},
              "same_filter": filters, "failures": failures, "largest_difference": worst,
              "calls_in_satuRn": total, "with_refitted_transcripts": refitted,
              "calls_changed_by_refitting": changed}
    write_json(output / "compare.json", report)
    print(json.dumps(report, indent=1))
    raise SystemExit(0 if report["passed"] else 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("simulate")
    command.add_argument("output", type=Path)
    command.add_argument("--replicates", type=int, default=REPLICATES)
    commands.add_parser("export").add_argument("work", type=Path)
    command = commands.add_parser("compare")
    command.add_argument("work", type=Path)
    command.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "simulate":
        run_simulation(args.output, args.replicates)
    elif args.command == "export":
        export(args.work)
    else:
        compare(args.work, args.output)


if __name__ == "__main__":
    main()

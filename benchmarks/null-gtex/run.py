"""Count false calls between random halves of real samples; see README.md."""

import argparse
import csv
import gzip
import json
import platform
import runpy
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr

import saturna

HERE = Path(__file__).resolve().parent
simulated = runpy.run_path(str(HERE.parent / "null/run.py"))
skin = runpy.run_path(str(HERE.parent / "gtex-skin/prepare_skin.py"))
TISSUE, LEAST_RIN, SAMPLES = "Heart - Left Ventricle", 7, 250
SIZES, SPLITS, IN_R = (5, 10), 200, 5
PLANNED = [f"{size}-{index}" for size in SIZES for index in range(IN_R)]
DIGESTS = {"counts.gz": "79542dae769a228ec48665a001c9f22681a934e5f778e69f4b8945bf16cc0324",
           "samples.txt": "74f6ab4c34ed2648d708a0ae6e6dff324f6c86ea723ae7d1c37d76f5221148f0"}
NOT_COMPARED = ["partially_estimable", "contrast_not_estimable", "too_few_samples"]


def prepare(work):
    """Copy the columns of the chosen samples out of the large table."""
    for name, digest in DIGESTS.items():
        skin["check_hash"](work / name, digest)
    with gzip.open(work / "counts.gz", "rt") as handle:
        next(handle)
        next(handle)
        header = next(handle).strip().split("\t")
    with (work / "samples.txt").open(encoding="utf-8") as handle:
        rows = {row["SAMPID"]: row for row in csv.DictReader(handle, delimiter="\t")}
    chosen = [i for i, name in enumerate(header[2:], 3)
              if rows[name]["SMTSD"] == TISSUE and rows[name]["SMRIN"]
              and float(rows[name]["SMRIN"]) >= LEAST_RIN]
    names = [header[i - 1] for i in chosen]
    if len(names) != SAMPLES or len({skin["donor"](name) for name in names}) != SAMPLES:
        raise ValueError("Expected 250 samples from 250 donors")
    fields = "1,2," + ",".join(map(str, chosen))
    with ((work / "tissue.tsv").open("wb") as target,
          subprocess.Popen(["gzip", "-dc", work / "counts.gz"], stdout=subprocess.PIPE) as source):
        subprocess.run(["cut", "-f", fields], stdin=source.stdout, stdout=target, check=True)
    if source.returncode:
        raise ValueError("Reading counts.gz failed")
    table = pd.read_csv(work / "tissue.tsv", sep="\t", skiprows=2, index_col=0)
    genes = table.pop("gene_id")
    table = table[sorted(table)]
    np.savez(work / "tissue.npz", counts=table.to_numpy(dtype=float), samples=list(table),
             transcripts=list(table.index), genes=list(genes))


def load(work):
    with np.load(work / "tissue.npz") as data:
        counts = pd.DataFrame(data["counts"], index=data["transcripts"], columns=data["samples"])
        return counts, pd.Series(data["genes"], index=counts.index)


def draw(counts, size, index):
    """The samples of one split, renamed so that no sample ID leaves this function."""
    rng = np.random.default_rng([20261223, size, index])
    chosen = rng.choice(counts.shape[1], 2 * size, replace=False)
    data = counts.iloc[:, chosen].set_axis([f"s{i}" for i in range(1, 2 * size + 1)], axis=1)
    group = pd.Series(np.repeat(["a", "b"], size), index=data.columns)
    return data, group


def run_splits(work, output, sizes, splits):
    output.mkdir(parents=True, exist_ok=True)
    counts, genes = load(work)
    for size in sizes:
        rows = []
        for index in range(splits):
            data, group = draw(counts, size, index)
            result = simulated["analyse"](data, genes, group)
            rows.append({"setting": "heart", "per_group": size, "index": index,
                         **simulated["describe"](result),
                         **{f"status_{name}": int(n)
                            for name, n in result["status"].value_counts().items()}})
            print(size, index, rows[-1]["regular_calls"], rows[-1]["empirical_calls"], flush=True)
        pd.DataFrame(rows).to_csv(output / f"splits-{size}.csv", index=False,
                                  float_format="%.6g", lineterminator="\n")


def summarise(table):
    summary = simulated["summarise"](table)
    for row in summary:
        part = table[table["per_group"] == row["per_group"]]
        for kind in ("regular", "empirical"):
            calls = part[f"{kind}_calls"].dropna()
            row[kind]["quartiles_of_calls"] = [float(calls.quantile(q)) for q in (.25, .5, .75)]
        row["rank_correlation_of_scale_and_regular_calls"] = float(
            spearmanr(part["scale"], part["regular_calls"], nan_policy="omit").statistic)
    return summary


def report(output):
    """Put the splits of both sizes into one table and summarise them."""
    table = pd.concat([pd.read_csv(output / f"splits-{size}.csv") for size in SIZES])
    status = [name for name in table if name.startswith("status_")]
    table[status] = table[status].fillna(0).astype(int)
    table.to_csv(output / "splits.csv", index=False, float_format="%.6g", lineterminator="\n")
    simulated["write_json"](output / "summary.json", {
        "protocol": "benchmarks/null-gtex/README.md",
        "python": {"python": platform.python_version(), "saturna": saturna.__version__,
                   "numpy": np.__version__, "scipy": scipy.__version__},
        "summary": summarise(table)})


def export(work, target, names):
    counts, genes = load(work)
    for name in names:
        data, _ = draw(counts, *map(int, name.split("-")))
        folder = target / name
        folder.mkdir(parents=True, exist_ok=True)
        present = data.sum(axis=1) > 0
        data[present].assign(gene_id=genes).loc[:, ["gene_id", *data]].to_csv(
            folder / "counts.csv", index_label="isoform_id", lineterminator="\n")


def compare_split(ours, theirs, null):
    """Limits 2 to 4 for one split, and which of them count."""
    checks, calls, gaps = simulated["compare_one"](ours, theirs, null)
    status = ours["status"]
    rows = theirs.index[~status[theirs.index].isin(NOT_COMPARED)]
    a, b = ours.loc[rows, "pvalue"], theirs.loc[rows, "pval"]
    limit = simulated["REGULAR_LIMIT"]
    error = (a - b).abs()
    checks["same missing values"] = bool((a.isna() == b.isna()).all())
    checks["regular p-values"] = bool(not (error > limit["atol"] + limit["rtol"] * b).any())
    gaps["pvalue"] = float(error.max())
    gaps["relative_pvalue"] = float((error / b).max())
    df = ours.loc[rows, "df"].dropna()
    other_prior = bool((status == "zero_dispersion").any() and np.ptp(df) > 1e-6)
    judged = {name: value for name, value in checks.items()
              if not (other_prior and name in ("regular p-values", "empirical null"))}
    return {"passed": all(judged.values()), "checks": checks, "other_prior_S5": other_prior,
            "tested_in_satuRn": int(theirs["pval"].notna().sum()), "calls": calls,
            "largest_difference": gaps, "not_compared": int(len(theirs) - len(rows))}


def compare(work, reference, output, names):
    counts, genes = load(work)
    runtime = json.loads((reference / "runtime.json").read_text())
    splits = {}
    for name in names:
        data, group = draw(counts, *map(int, name.split("-")))
        data = data[data.sum(axis=1) > 0]
        kept = pd.read_csv(reference / name / "keep.csv", index_col=0)["keep"]
        theirs = pd.read_csv(reference / name / "result.csv", index_col=0)
        same = bool((saturna.filter_transcripts(data, group=group) == kept).all())
        null = runtime["null"][name]
        ours = simulated["analyse"](data, genes[data.index], group, divergent="satuRn")
        row = compare_split(ours, theirs, null)
        row["same_filter"] = same
        row["passed"] = row["passed"] and same
        default = simulated["analyse"](data, genes[data.index], group)
        row["refitted"] = int((default["status"] == "refitted").sum())
        row["calls_of_default_mode"] = simulated["compare_one"](default, theirs, null)[1]
        splits[name] = row
    result = {"passed": all(row["passed"] for row in splits.values()),
              "reference": {key: runtime[key] for key in ("R", "packages")}, "splits": splits}
    output.mkdir(parents=True, exist_ok=True)
    simulated["write_json"](output / "compare.json", result)
    print(json.dumps(result, indent=1))
    raise SystemExit(0 if result["passed"] else 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("prepare").add_argument("work", type=Path)
    command = commands.add_parser("split")
    command.add_argument("work", type=Path)
    command.add_argument("output", type=Path)
    command.add_argument("--size", type=int, choices=SIZES)
    command.add_argument("--splits", type=int, default=SPLITS)
    commands.add_parser("report").add_argument("output", type=Path)
    command = commands.add_parser("export")
    command.add_argument("work", type=Path)
    command.add_argument("target", type=Path)
    command.add_argument("--only", nargs="+", default=PLANNED, metavar="SIZE-INDEX")
    command = commands.add_parser("compare")
    for name in ("work", "reference", "output"):
        command.add_argument(name, type=Path)
    command.add_argument("--only", nargs="+", default=PLANNED, metavar="SIZE-INDEX")
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.work)
    elif args.command == "split":
        run_splits(args.work, args.output, [args.size] if args.size else SIZES, args.splits)
        if not args.size:
            report(args.output)
    elif args.command == "report":
        report(args.output)
    elif args.command == "export":
        export(args.work, args.target, args.only)
    else:
        compare(args.work, args.reference, args.output, args.only)


if __name__ == "__main__":
    main()

"""Compare R 3.24 with R 3.23 and collect Saturna's comparisons with 3.24; see README.md."""

import argparse
import gzip
import json
import platform
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import saturna

ROOT = Path(__file__).resolve().parents[2]
RTOL, ATOL = 2e-8, 2e-10
CALLS = re.compile(r"(regular|empirical)_FDR$")
# Folders with R output, relative to the repository.
OUTPUTS = ("reference/outputs", "reference/status/outputs", "reference/design/outputs",
           "reference/filter/outputs", "benchmarks/pasilla/reference",
           "benchmarks/gse172421/reference", "benchmarks/gtex-sequence/archive/heart")
# Not made by run.sh: outputs of other scripts, and logs.
SKIPPED = ("posthoc.csv", "posthoc.json", "excluded.csv", "rscript.log")


def read(path):
    raw = gzip.open(path, "rt") if path.suffix == ".gz" else open(path, encoding="utf-8")
    with raw as handle:
        if ".json" in path.name:
            return json.load(handle)
        return pd.read_csv(handle, dtype=str, keep_default_na=False)


def flatten(value, name=""):
    """Every number and text of a JSON file under its path."""
    if isinstance(value, dict):
        for key, item in value.items():
            yield from flatten(item, f"{name}/{key}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from flatten(item, f"{name}/{index}")
    else:
        yield name, str(value)


def columns(path):
    data = read(path)
    if isinstance(data, pd.DataFrame):
        return {name: data[name] for name in data}
    # Versions and session details differ on purpose; the hash is that of the table beside it.
    data = {k: v for k, v in data.items() if k not in ("packages", "session", "results_sha256",
                                                       "edgeR", "R")}
    return {"values": pd.Series(dict(flatten(data)), dtype=object)}


def numbers(texts):
    """Numbers of a column; anything else, such as NA, is missing here."""
    return pd.to_numeric(texts, errors="coerce").to_numpy(dtype=float)


def compare_files(old, new):
    """Differences between two outputs of the same script."""
    a, b = columns(old), columns(new)
    report = {"numbers": 0, "outside_limit": 0, "text_differs": 0, "max_absolute": 0.0,
              "max_relative": 0.0, "calls": 0, "calls_changed": []}
    if a.keys() != b.keys() or any(len(a[k]) != len(b[k]) for k in a):
        raise ValueError(f"{old.name} has another shape")
    for name in a:
        same_text = (a[name].to_numpy() == b[name].to_numpy())
        x, y = numbers(a[name]), numbers(b[name])
        both = np.isfinite(x) & np.isfinite(y)
        # Infinities, missing values and words have to be the same text.
        report["text_differs"] += int((~same_text & ~both).sum())
        error, size = np.abs(x[both] - y[both]), np.abs(x[both])
        report["numbers"] += int(both.sum())
        report["outside_limit"] += int((error > ATOL + RTOL * size).sum())
        if both.any():
            report["max_absolute"] = max(report["max_absolute"], float(error.max()))
            relative = error[size > 0] / size[size > 0]
            report["max_relative"] = max(report["max_relative"], float(relative.max(initial=0)))
        if CALLS.search(name):
            report["calls"] += int((x < 0.05).sum())
            changed = np.flatnonzero((x < 0.05) != (y < 0.05))
            report["calls_changed"] += [f"{name}: {next(iter(a.values()))[i]}" for i in changed]
    return report


def r_against_r(tree, work):
    files = {}
    for folder in OUTPUTS:
        for old in sorted((ROOT / folder).iterdir()):
            if old.name.removesuffix(".gz") in SKIPPED:
                continue
            new = tree / folder / old.name
            if not new.exists():
                new = new.with_name(new.name.removesuffix(".gz"))
            files[f"{folder}/{old.name}"] = compare_files(old, new)
    for name in ("keep.csv", "Contrast1.csv", "Contrast2.csv", "plotted.csv"):
        files[f"vignette/{name}"] = compare_files(work / "vignette-3.23" / name,
                                                  work / "vignette" / name)
    return files


def versions(tree, work):
    """The package versions behind the new output, which must be the same everywhere."""
    found = {}
    for path in [*(tree / folder / "runtime.json" for folder in OUTPUTS),
                 work / "vignette/runtime.json"]:
        for name, version in json.loads(path.read_text())["packages"].items():
            if found.setdefault(name, version) != version:
                raise ValueError(f"{name} {version} and {found[name]} were both used")
    if json.loads((work / "filter/keep.json").read_text())["edgeR"] != found["edgeR"]:
        raise ValueError("The filter was run with another edgeR")
    return dict(sorted(found.items()))


def default_mode_calls(work, gse):
    """Regular calls on GSE172421 that change because two transcripts are refitted (S2)."""
    counts = pd.read_csv(gse / "counts.csv", index_col=0)
    design = pd.read_csv(gse / "design.csv", index_col=0).astype(float)
    result = saturna.dtu(counts, counts.pop("gene_id"), design, "HCC827")
    folder = work / "tree/benchmarks/gse172421/reference"
    theirs = pd.read_csv(folder / "results.csv", index_col=0)
    a, b = result["fdr"] < 0.05, theirs["regular_FDR"] < 0.05
    shown = pd.DataFrame({"saturna_fdr": result["fdr"], "satuRn_fdr": theirs["regular_FDR"]})
    return {"refitted": list(result.index[result["status"] == "refitted"]),
            "saturna": int(a.sum()), "satuRn": int(b.sum()), "both": int((a & b).sum()),
            "cause": "S2: satuRn keeps two runaway fits, whose dispersions near 1e17 change the "
                     "variance prior of every other transcript",
            "only_in_saturna": shown[a & ~b].to_dict("index"),
            "only_in_satuRn": shown[b & ~a].to_dict("index")}


def python_checks(reports):
    """What each comparison script concluded, reduced to the limits in README.md."""
    code = {path.stem: int(path.read_text()) for path in sorted(reports.glob("*.exit"))}
    heart = json.loads((reports / "heart/comparison.json").read_text())
    nulls = [v for k, v in heart["criteria"].items() if "null" in k.lower()]
    regular = [k for k, v in heart["criteria"].items() if not v]
    checks = {
        "fixtures": code["tests"] == 0 and code["parity"] == 0,
        "pasilla, all transcripts": code["pasilla"] == 0,
        "GSE172421": code["gse172421"] == 0,
        "vignette": code["vignette"] == 0,
        "filter": code["filter"] == 0,
        "heart": bool(nulls) and all(nulls) and heart["decisions_passed"]
        and all("empirical" in name.lower() for name in regular),
    }
    log = (reports / "tests.log").read_text().strip().splitlines()[-1]
    details = {"exit_codes": code, "tests": log}
    for name in ("pasilla", "gse172421"):
        details[name] = [{key: run[key] for key in ("divergent", "criteria", "status", "contrasts")}
                         for run in json.loads((reports / f"{name}.json").read_text())["runs"]]
    vignette = json.loads((reports / "vignette.json").read_text())
    details["vignette"] = {key: vignette[key] for key in ("criteria", "contrasts")}
    details["heart"] = {
        "criteria": heart["criteria"], "calls": heart["calls"],
        "empirical_null": heart["empirical_null"],
        "quantities": {name: {k: v for k, v in row.items() if k != "outside_ids"}
                       for name, row in heart["quantities"].items()}}
    return checks, details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="folder used for run.sh and check.sh")
    parser.add_argument("gse", type=Path, help="inputs of benchmarks/gse172421")
    parser.add_argument("--output", type=Path, default=Path("reports/latest/bioc-3.24.json"))
    args = parser.parse_args()
    files = r_against_r(args.work / "tree", args.work)
    checks, details = python_checks(args.work / "reports")
    same = all(row["outside_limit"] == 0 and row["text_differs"] == 0
               and not row["calls_changed"] for row in files.values())
    runtime = json.loads((args.work / "vignette/runtime.json").read_text())
    report = {"passed": same and all(checks.values()),
              "criteria": {"A 3.24 against 3.23": same, "B Saturna against 3.24": checks},
              "reference": {"R": runtime["R"], "packages": versions(args.work / "tree", args.work)},
              "python": {"python": platform.python_version(), "saturna": saturna.__version__,
                         "numpy": np.__version__, "scipy": scipy.__version__,
                         "pandas": pd.__version__},
              "details": details, "gse172421_default_mode": default_mode_calls(args.work, args.gse),
              "r_against_r": files}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=1, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")
    print(json.dumps({k: v for k, v in report.items() if k != "r_against_r"}, indent=1))
    raise SystemExit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()

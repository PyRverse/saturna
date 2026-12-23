"""Compare filter_transcripts with filterByExpr on real count tables; see README.md."""

import argparse
import hashlib
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import saturna

STRICT = {"min_count": 10, "min_total_count": 30, "large_n": 20, "min_prop": 0.7}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="folder written by filter.R")
    parser.add_argument("inputs", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, default=Path("reports/latest/filter.json"))
    args = parser.parse_args()
    reference = json.loads((args.reference / "keep.json").read_text())
    report = {"edgeR": reference["edgeR"], "saturna": saturna.__version__, "data": []}
    passed = True
    for folder, expected in zip(args.inputs, reference["keep"], strict=True):
        counts = pd.read_csv(folder / "counts.csv", index_col=0).drop(columns="gene_id")
        design = pd.read_csv(folder / "design.csv", index_col=0)
        group = design.iloc[:, -1]
        calls = {"group": {"group": group}, "design": {"design": design},
                 "vignette": {"group": group, **STRICT},
                 "high": {"group": group, "min_count": 100}, "none": {}}
        rows = {}
        for name, options in calls.items():
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", "No group or design")
                keep = np.flatnonzero(saturna.filter_transcripts(counts, **options)) + 1
            rows[name] = {"saturna": len(keep), "edgeR": len(expected[name]),
                          "different": len(np.setxor1d(keep, expected[name]))}
            passed &= rows[name]["different"] == 0
        report["data"].append({
            "name": folder.name, "transcripts": len(counts), "samples": counts.shape[1],
            "counts_sha256": hashlib.sha256((folder / "counts.csv").read_bytes()).hexdigest(),
            "kept": rows})
    report["passed"] = bool(passed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(report, indent=1))
    raise SystemExit(0 if passed else 1)


if __name__ == "__main__":
    main()

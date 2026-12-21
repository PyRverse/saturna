"""Rebuild the fixed GTEx skin inputs with GNU cut and gzip. No model fitting."""

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

import numpy as np
import pandas as pd

SITES = ("Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)")
N = 24


def rank(value):
    return hashlib.sha256(value.encode()).digest(), value


def donor(sample):
    return tuple(sample.split("-")[:2])


def artery_donors(rows):
    """Reconstruct the original artery exclusions from metadata alone."""
    used = set()
    for tissue in ("Artery - Aorta", "Artery - Tibial"):
        target = len(used) + 16
        for sample in sorted((s for s, r in rows.items() if r["SMTSD"] == tissue), key=rank):
            used.add(donor(sample))
            if len(used) == target:
                break
        if len(used) != target:
            raise ValueError("Incomplete artery cohort")
    return used


def select(rows, excluded, n=N, sites=SITES):
    batches = defaultdict(lambda: ([], []))
    for sample, row in rows.items():
        site, batch = row["SMTSD"], row["SMGEBTCH"]
        if site in sites and batch and row["SMRIN"] and donor(sample) not in excluded:
            rin = Decimal(row["SMRIN"])
            if rin >= 7:
                batches[batch][sites.index(site)].append((sample, rin))
    used = set(excluded)
    pairs = []
    for batch in sorted(batches, key=rank):
        first, second = batches[batch]
        choices = (
            (abs(x - y), rank(a), rank(b))
            for a, x in first
            for b, y in second
            if donor(a) != donor(b)
            and donor(a) not in used
            and donor(b) not in used
            and abs(x - y) <= Decimal("0.2")
        )
        best = min(choices, default=None)
        if best is not None:
            _, (_, a), (_, b) = best
            used.update((donor(a), donor(b)))
            pairs.append((a, b))
            if len(pairs) == n:
                return [a for a, _ in pairs] + [b for _, b in pairs]
    raise ValueError("Insufficient independent skin donors")


def check_hash(path, expected):
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
            raise ValueError(f"Unexpected input: {path.name}")


def extract(work):
    check_hash(
        work / "counts.gz", "79542dae769a228ec48665a001c9f22681a934e5f778e69f4b8945bf16cc0324"
    )
    check_hash(
        work / "samples.txt", "74f6ab4c34ed2648d708a0ae6e6dff324f6c86ea723ae7d1c37d76f5221148f0"
    )
    with gzip.open(work / "counts.gz", "rt") as handle:
        next(handle)
        next(handle)
        header = next(handle).strip().split("\t")
    ids = set(header[2:])
    with (work / "samples.txt").open(encoding="utf-8") as handle:
        rows = {
            r["SAMPID"]: r for r in csv.DictReader(handle, delimiter="\t") if r["SAMPID"] in ids
        }
    selected = select(rows, artery_donors(rows))
    fields = "1,2," + ",".join(str(header.index(i) + 1) for i in selected)
    with (
        (work / "skin.tsv").open("wb") as dest,
        subprocess.Popen(["gzip", "-dc", work / "counts.gz"], stdout=subprocess.PIPE) as source,
    ):
        subprocess.run(["cut", "-f", fields], stdin=source.stdout, stdout=dest, check=True)
        if source.wait():
            raise ValueError("GCT decompression failed")
    return selected


def filter_rows(data, selected):
    counts = data[selected].astype(float)
    if (
        not data.transcript_id.is_unique
        or (data.transcript_id == "").any()
        or (data.gene_id == "").any()
        or not np.isfinite(counts).all().all()
        or (counts < 0).any().any()
    ):
        raise ValueError("Invalid GTEx matrix")
    expressed = (counts >= 10).sum(axis=1) >= N
    x = counts[expressed]
    genes = data.gene_id[expressed]
    total = x.groupby(genes).transform("sum")
    usage = x / total
    spread = np.ptp(usage.to_numpy().reshape(-1, 2, N), axis=2).max(axis=1)
    constant = pd.Series(spread <= 1e-10, index=x.index).groupby(genes).transform("any")
    reasons = pd.Series("expression", index=data.index)
    reasons.loc[expressed] = np.select(
        [genes.groupby(genes).transform("size") < 2, total.min(axis=1) < 20, constant],
        ["isoforms", "total", "constant"],
        default="",
    )
    return reasons


def prepare(work, selected):
    data = pd.read_csv(work / "skin.tsv", sep="\t", skiprows=2, dtype=str, keep_default_na=False)
    if len(data) != 199324 or len(selected) != 2 * N or len(set(map(donor, selected))) != 2 * N:
        raise ValueError("Unexpected GTEx dimensions or duplicate donors")
    reasons = filter_rows(data, selected)
    keep = reasons == ""
    columns = ["transcript_id", "gene_id"]
    data.loc[~keep, columns].assign(reason=reasons).to_csv(work / "excluded.csv", index=False)
    data.loc[keep, columns + selected].to_csv(work / "counts.csv", index=False)
    pd.DataFrame(dict(sample_id=selected, intercept=1, lower_leg=[0] * N + [1] * N)).to_csv(
        work / "design.csv", index=False
    )
    expected = json.loads(Path(__file__).with_name("hashes.json").read_text())
    for filename in ("counts.csv", "design.csv", "excluded.csv"):
        check_hash(work / filename, expected[filename])
    matrix = data.loc[keep, selected].astype(float).to_numpy(dtype="<f8")
    if hashlib.sha256(matrix.tobytes()).hexdigest() != expected["binary64"]:
        raise ValueError("Unexpected numerical input")
    print(reasons.value_counts())
    print("Retained genes", data.loc[keep, "gene_id"].nunique())


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    prepare(directory, extract(directory))

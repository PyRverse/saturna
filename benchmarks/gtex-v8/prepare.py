"""Rebuild the GTEx v8 protocol inputs outside Git. Requires gzip and GNU cut."""

import csv
import gzip
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from screen import inputs


def select(ids, meta):
    used = set()
    selected = []
    for tissue in ("Artery - Aorta", "Artery - Tibial"):
        group = []
        eligible = (i for i in ids if meta.get(i) == tissue)
        for sample in sorted(eligible, key=lambda s: (hashlib.sha256(s.encode()).digest(), s)):
            donor = tuple(sample.split("-")[:2])
            if donor not in used:
                used.add(donor)
                group.append(sample)
            if len(group) == 16:
                break
        if len(group) != 16:
            raise ValueError("Insufficient donors")
        selected.extend(group)
    return selected


def extract(work):
    for name, digest in (
        ("counts.gz", "79542dae769a228ec48665a001c9f22681a934e5f778e69f4b8945bf16cc0324"),
        ("samples.txt", "74f6ab4c34ed2648d708a0ae6e6dff324f6c86ea723ae7d1c37d76f5221148f0"),
    ):
        with (work / name).open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != digest:
                raise ValueError(f"Unexpected input: {name}")
    with gzip.open(work / "counts.gz", "rt") as handle:
        next(handle)
        next(handle)
        header = next(handle).strip().split("\t")
    with (work / "samples.txt").open() as handle:
        meta = {r["SAMPID"]: r["SMTSD"] for r in csv.DictReader(handle, delimiter="\t")}
    ids = select(header[2:], meta)
    fields = "1,2," + ",".join(str(header.index(i) + 1) for i in ids)
    with (
        (work / "selected.tsv").open("wb") as dest,
        subprocess.Popen(["gzip", "-dc", work / "counts.gz"], stdout=subprocess.PIPE) as source,
    ):
        subprocess.run(["cut", "-f", fields], stdin=source.stdout, stdout=dest, check=True)
        if source.wait():
            raise ValueError("Failed to decompress GCT")
    return ids


def prepare(work, ids):
    data = pd.read_csv(
        work / "selected.tsv", sep="\t", skiprows=2, dtype=str, keep_default_na=False
    )
    counts = data[ids].astype(float)
    if (
        len(data) != 199324
        or not data.transcript_id.is_unique
        or (data.gene_id == "").any()
        or not np.isfinite(counts).all().all()
        or (counts < 0).any().any()
    ):
        raise ValueError("Invalid GTEx matrix")
    expressed = (counts >= 10).sum(axis=1) >= 16
    x = counts[expressed]
    genes = data.gene_id[expressed]
    total = x.groupby(genes).transform("sum")
    u = x / total
    spread = np.ptp(u.to_numpy().reshape(-1, 2, 16), axis=2).max(axis=1)
    reasons = pd.Series("", index=data.index)
    reasons.loc[~expressed] = "expression"
    for reason, failed in (
        ("isoforms", genes.groupby(genes).transform("size") < 2),
        ("total", total.min(axis=1) < 20),
        ("constant", pd.Series(spread <= 1e-10, index=x.index).groupby(genes).transform("any")),
    ):
        reasons.loc[failed[failed].index.intersection(reasons[reasons == ""].index)] = reason
    keep = reasons == ""
    columns = ["transcript_id", "gene_id"]
    data.loc[~keep, columns].assign(reason=reasons).to_csv(work / "excluded.csv", index=False)
    data.loc[keep, columns + ids].to_csv(work / "counts.csv", index=False)
    pd.DataFrame(dict(sample_id=ids, intercept=1, tibial=[0] * 16 + [1] * 16)).to_csv(
        work / "design.csv", index=False
    )
    inputs(work)
    print(reasons.value_counts())


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    prepare(directory, extract(directory))

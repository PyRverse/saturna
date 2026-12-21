"""Rebuild the ordered GTEx candidate inputs. Input construction only, no model fitting."""

import csv
import gzip
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "prepare_skin", HERE.parent / "gtex-skin/prepare_skin.py"
)
skin = importlib.util.module_from_spec(spec)
spec.loader.exec_module(skin)

N = 24
CANDIDATES = {
    "heart": ("Heart - Atrial Appendage", "Heart - Left Ventricle"),
    "esophagus": ("Esophagus - Mucosa", "Esophagus - Muscularis"),
    "muscle-heart": ("Muscle - Skeletal", "Heart - Left Ventricle"),
}
FILES = ("counts.csv", "design.csv", "excluded.csv")


def select_all(rows, used, n=N):
    """Select every candidate in order. No donor is used twice across the sequence."""
    used = set(used)
    chosen = {}
    for name, sites in CANDIDATES.items():
        chosen[name] = skin.select(rows, used, n=n, sites=sites)
        used.update(map(skin.donor, chosen[name]))
    return chosen


def filter_rows(counts, genes, n=N):
    """Return the first failed rule per row, or an empty string for retained rows."""
    if (
        not counts.index.is_unique
        or (counts.index == "").any()
        or (genes == "").any()
        or not np.isfinite(counts.to_numpy()).all()
        or (counts.to_numpy() < 0).any()
    ):
        raise ValueError("Invalid GTEx matrix")
    present = (counts.to_numpy() >= 10).reshape(len(counts), 2, n).sum(axis=2)
    expressed = (present >= n // 2).all(axis=1)
    x, gene = counts[expressed], genes[expressed]
    total = x.groupby(gene).transform("sum")
    # Zero totals give NaN usage; those genes already fail the total rule.
    usage = (x / total.where(total > 0)).to_numpy().reshape(-1, 2, n)
    spread = np.ptp(usage, axis=2).max(axis=1)
    constant = pd.Series(spread <= 1e-10, index=x.index).groupby(gene).transform("any")
    total_failed = (total.min(axis=1) < 20).groupby(gene).transform("any")
    reasons = pd.Series("expression", index=counts.index)
    reasons[expressed] = np.select(
        [gene.groupby(gene).transform("size") < 2, total_failed, constant],
        ["isoforms", "total", "constant"],
        default="",
    )
    return reasons


def extract(work):
    """Verify the pinned downloads, choose donors and copy the needed columns once."""
    skin.check_hash(
        work / "counts.gz", "79542dae769a228ec48665a001c9f22681a934e5f778e69f4b8945bf16cc0324"
    )
    skin.check_hash(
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
    used = skin.artery_donors(rows)
    used.update(map(skin.donor, skin.select(rows, used)))
    chosen = select_all(rows, used)
    wanted = {sample for samples in chosen.values() for sample in samples}
    fields = "1,2," + ",".join(str(i + 1) for i, name in enumerate(header) if name in wanted)
    with (
        (work / "sequence.tsv").open("wb") as dest,
        subprocess.Popen(["gzip", "-dc", work / "counts.gz"], stdout=subprocess.PIPE) as source,
    ):
        subprocess.run(["cut", "-f", fields], stdin=source.stdout, stdout=dest, check=True)
        if source.wait():
            raise ValueError("GCT decompression failed")
    return chosen


def write_candidate(data, samples, out):
    """Write one candidate and return its digests and dimensions."""
    counts = data[samples].astype(float).set_axis(data.transcript_id)
    genes = data.gene_id.set_axis(data.transcript_id)
    reasons = filter_rows(counts, genes)
    keep = (reasons == "").to_numpy()
    out.mkdir(parents=True, exist_ok=True)
    columns = ["transcript_id", "gene_id"]
    data.loc[keep, columns + samples].to_csv(out / "counts.csv", index=False)
    pd.DataFrame(dict(sample_id=samples, intercept=1, site=[0] * N + [1] * N)).to_csv(
        out / "design.csv", index=False
    )
    data.loc[~keep, columns].assign(reason=reasons.to_numpy()[~keep]).to_csv(
        out / "excluded.csv", index=False
    )
    record = {name: hashlib.sha256((out / name).read_bytes()).hexdigest() for name in FILES}
    record["binary64"] = hashlib.sha256(
        counts.to_numpy(dtype="<f8")[keep].tobytes()
    ).hexdigest()
    record["transcripts"] = int(keep.sum())
    record["genes"] = int(genes[keep].nunique())
    record["excluded"] = {k: int(v) for k, v in sorted(reasons[~keep].value_counts().items())}
    return record


def main(work):
    chosen = extract(work)
    data = pd.read_csv(
        work / "sequence.tsv", sep="\t", skiprows=2, dtype=str, keep_default_na=False
    )
    if len(data) != 199324:
        raise ValueError("Unexpected GTEx dimensions")
    observed = {name: write_candidate(data, ids, work / name) for name, ids in chosen.items()}
    print(json.dumps(observed, indent=2))
    if observed != json.loads((HERE / "hashes.json").read_text()):
        raise ValueError("Inputs differ from hashes.json")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

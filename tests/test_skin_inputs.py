"""Metadata matching and whole-gene filters for the GTEx skin protocol."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

script = Path(__file__).parents[1] / "benchmarks/gtex-skin/prepare_skin.py"
spec = importlib.util.spec_from_file_location("prepare_skin", script)
skin = importlib.util.module_from_spec(spec)
spec.loader.exec_module(skin)


def sample(site, rin, batch="one"):
    return {"SMTSD": skin.SITES[site], "SMRIN": rin, "SMGEBTCH": batch}


def test_order_and_best_pair():
    rows = {
        "X-A-1": sample(0, "7.2"),
        "X-B-1": sample(0, "7.1"),
        "X-C-1": sample(1, "7"),
        "X-D-1": sample(0, "7"),
        "X-E-1": sample(0, "6.99"),
        "X-F-1": sample(0, "8", "two"),
        "X-G-1": sample(1, "8.2", "two"),
    }
    excluded = {("X", "D")}
    ids = skin.select(rows, excluded, n=2)
    assert ids == skin.select(dict(reversed(rows.items())), excluded, n=2)
    assert set(zip(ids[:2], ids[2:], strict=True)) == {("X-B-1", "X-C-1"), ("X-F-1", "X-G-1")}
    with pytest.raises(ValueError, match="Insufficient"):
        skin.select(rows, excluded, n=3)


@pytest.mark.parametrize(
    "other,rin,batch",
    [
        ("X-A-2", "7", "one"),
        ("X-B-1", "7.21", "one"),
        ("X-B-1", "7", "two"),
        ("X-B-1", "6.99", "one"),
        ("X-B-1", "", "one"),
    ],
)
def test_disallow_invalid_matches(other, rin, batch):
    with pytest.raises(ValueError, match="Insufficient"):
        skin.select({"X-A-1": sample(0, "7"), other: sample(1, rin, batch)}, set(), n=1)


def test_artery_exclusions_and_reuse_across_batches():
    rows = {
        f"X-{i}-s": {"SMTSD": "Artery - Aorta" if i < 16 else "Artery - Tibial"} for i in range(32)
    }
    assert len(skin.artery_donors(rows)) == 32
    rows = {
        "X-A-1": sample(0, "7"),
        "X-B-1": sample(1, "7"),
        "X-B-2": sample(0, "8", "two"),
        "X-C-1": sample(1, "8", "two"),
    }
    with pytest.raises(ValueError, match="Insufficient"):
        skin.select(rows, set(), n=2)


def test_first_exclusion_and_whole_gene_usage():
    ids = [f"S{i}" for i in range(48)]
    x = np.full((8, 48), 10)
    x[0, 0] = 11
    x[2, :25] = 0
    x[4, 0] = 9
    data = pd.DataFrame(x, columns=ids)
    data["gene_id"] = list("aabbccdd")
    data["transcript_id"] = list("abcdefgh")
    assert skin.filter_rows(data, ids).tolist() == [
        "",
        "",
        "expression",
        "isoforms",
        "total",
        "total",
        "constant",
        "constant",
    ]


def test_changed_file_fails_verification(tmp_path):
    path = tmp_path / "counts.gz"
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="Unexpected input"):
        skin.check_hash(path, "0" * 64)

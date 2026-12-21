"""Frozen regular-only screen and deterministic sampling for GTEx."""

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import norm

FOLDER = Path(__file__).parents[1] / "benchmarks/gtex-v8"
sys.path.insert(0, str(FOLDER))
try:
    from prepare import select
    from screen import inputs, screen
finally:
    sys.path.pop(0)


def test_screen():
    def run(z):
        return screen(2 * norm.sf(abs(z)), z)

    central = np.repeat([-0.7, 0.7], 250)
    result = run(np.r_[central, 11.0])
    assert result["central"] == 500
    assert result["scale"] == pytest.approx(0.7 / norm.ppf(0.75))
    assert result["passed"]
    assert not run(central[:-1])["passed"]
    assert not run(np.zeros(500))["passed"]
    assert not run(2 * central)["passed"]


def test_distinct_donors_and_fixed_order():
    meta = {
        f"study-{i}-{j}": tissue
        for i in range(32)
        for j, tissue in enumerate(["Artery - Aorta", "Artery - Tibial"])
    }
    chosen = select(meta, meta)
    assert chosen == select(list(reversed(meta)), meta)
    assert len({s.split("-")[1] for s in chosen}) == 32
    assert [s[-1] for s in chosen] == ["0"] * 16 + ["1"] * 16
    with pytest.raises(ValueError, match="Insufficient donors"):
        select(list(meta)[:-2], meta)


def test_input_hash_before_reading(tmp_path):
    (tmp_path / "counts.csv").write_text("changed")
    with pytest.raises(ValueError, match="Unexpected input"):
        inputs(tmp_path)


@pytest.mark.skipif(not (FOLDER / "archive/regular.csv.gz").exists(), reason="Git archive only")
def test_archived_screen():
    import gzip
    import hashlib
    import io
    import json

    import pandas as pd
    from scipy.stats import false_discovery_control

    archive = FOLDER / "archive"
    report = json.loads((archive / "screen.json").read_text())
    raw = gzip.decompress((archive / "regular.csv.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == report["regular_sha256"]
    frame = pd.read_csv(io.BytesIO(raw), dtype=str)
    assert frame.transcript_id.is_unique and len(frame) == 46895
    assert frame.gene_id.nunique() == 10089
    p = frame.pvalue.to_numpy(float)
    np.testing.assert_allclose(false_discovery_control(p), frame.fdr.to_numpy(float), rtol=1e-12)
    replay = screen(p, frame.statistic.to_numpy(float))
    assert replay["central"] == report["central"] == 46895
    assert replay["scale"] == pytest.approx(report["scale"], abs=1e-12)
    assert replay["passed"] is report["passed"] is False
    excluded = pd.read_csv(archive / "excluded.csv.gz")
    assert len(excluded) + len(frame) == 199324
    assert excluded.transcript_id.is_unique
    assert not set(frame.transcript_id).intersection(excluded.transcript_id)
    assert (excluded.reason == "expression").sum() == 199324 - 55551

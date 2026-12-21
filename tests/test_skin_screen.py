"""Screen failures must stop the skin protocol before empirical calibration."""

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

folder = Path(__file__).parents[1] / "benchmarks/gtex-skin"
spec = importlib.util.spec_from_file_location("regular_skin", folder / "regular_skin.py")
skin = importlib.util.module_from_spec(spec)
spec.loader.exec_module(skin)


def case():
    genes = pd.Series(["g"] * 500, name="gene_id")
    counts = pd.DataFrame(index=genes.index)
    t = np.repeat([-0.7, 0.7], 250)
    result = pd.DataFrame(
        dict(
            gene_id=genes,
            statistic=t,
            pvalue=2 * norm.sf(abs(t)),
            fdr=1.0,
            empirical_fdr=np.nan,
            empirical_pvalue=np.nan,
        )
    )
    fit = SimpleNamespace(
        coefficients=np.zeros((500, 2)),
        dispersion=np.ones(500),
        residual_df=np.full(500, 46),
        variance_posterior=np.ones(500),
    )
    return result, fit, counts, genes


def test_guard_limits_and_order():
    result, fit, counts, genes = case()
    fit.coefficients[0, 0] = -30
    fit.dispersion[1] = 1e6
    assert skin.check_regular(result, fit, counts, genes)[1]["passed"]
    fit.coefficients[0, 0] = -30.01
    fit.dispersion[1] += 1
    fit.variance_posterior[2] = np.nan
    _, report = skin.check_regular(result, fit, counts, genes)
    assert not report["passed"] and report["flagged"] == [0, 1, 2]
    with pytest.raises(ValueError, match="reordered"):
        skin.check_regular(result.iloc[::-1], fit, counts, genes)


def test_stop_before_empirical(tmp_path, monkeypatch):
    result, fit, counts, genes = case()
    result["pvalue"] = 2 * norm.sf(2 * abs(result.statistic))
    monkeypatch.setattr(skin, "read_inputs", lambda _: (counts, genes, None))
    monkeypatch.setattr(skin, "fit_dtu", lambda *args: fit)

    def regular_only(model, contrast, *, empirical):
        assert empirical is False and contrast == [0, 1]
        return result

    monkeypatch.setattr(skin, "test_dtu", regular_only)
    assert skin.run(tmp_path, tmp_path) == 1
    assert (tmp_path / "regular.csv").is_file()
    assert (tmp_path / "screen.json").is_file()


def test_tampered_inputs(tmp_path):
    (tmp_path / "counts.csv").write_text("changed")
    with pytest.raises(ValueError, match="Unexpected input"):
        skin.read_inputs(tmp_path)


@pytest.mark.skipif(not (folder / "archive/regular.csv.gz").exists(), reason="Git archive only")
def test_regular_archive():
    import gzip
    import hashlib
    import io
    import json

    from scipy.stats import false_discovery_control

    archive = folder / "archive"
    summary = json.loads((archive / "screen.json").read_text())
    raw = gzip.decompress((archive / "regular.csv.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == summary["regular_sha256"]
    frame = pd.read_csv(io.BytesIO(raw), dtype=str)
    assert frame.transcript_id.is_unique and len(frame) == 50862
    assert frame.gene_id.nunique() == 10798
    p = frame.pvalue.to_numpy(float)
    q = frame.fdr.to_numpy(float)
    np.testing.assert_allclose(false_discovery_control(p), q, rtol=1e-12)
    assert int((q < 0.05).sum()) == summary["regular_calls"]
    replay = skin.screen(p, frame.statistic.to_numpy(float))
    assert replay["central"] == summary["central"]
    assert replay["scale"] == pytest.approx(summary["scale"], abs=1e-12)
    assert (replay["passed"] and not summary["flagged"]) == summary["passed"]
    hashes = json.loads((folder / "hashes.json").read_text())
    excluded = gzip.decompress((archive / "excluded.csv.gz").read_bytes())
    assert hashlib.sha256(excluded).hexdigest() == hashes["excluded.csv"]
    excluded = pd.read_csv(io.BytesIO(excluded))
    assert excluded.transcript_id.is_unique and len(excluded) + len(frame) == 199324
    assert set(frame.transcript_id).isdisjoint(excluded.transcript_id)

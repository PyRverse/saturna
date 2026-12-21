"""Test skin coverage separately from numerical and convergence checks."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control

folder = Path(__file__).parents[1] / "benchmarks/gtex-skin"
sys.path.insert(0, str(folder))
try:
    import compare_skin as comparison
finally:
    sys.path.pop(0)


def pair(q):
    q = np.array(q)
    p = q * np.arange(1, len(q) + 1) / len(q)
    ids = pd.Index([f"t{i}" for i in range(len(p))], name="transcript_id")
    cols = dict(
        gene_id="g",
        dispersion=1.0,
        residual_df=46.0,
        variance_posterior=1.0,
        coef_intercept=0.0,
        coef_lower_leg=1.0,
        df=48.0,
    )
    bh = false_discovery_control(p)
    ours = pd.DataFrame(
        dict(
            **cols,
            estimate=1.0,
            standard_error=1.0,
            statistic=1.0,
            pvalue=p,
            fdr=bh,
            empirical_pvalue=p,
            empirical_fdr=bh,
        ),
        index=ids,
    )
    null = {"observations": len(q), "location": 0.0, "scale": 1.0}
    ours.attrs.update(moderation_prior={"df": 2.0, "variance": 1.0}, empirical_null=null)
    reference = pd.DataFrame(
        dict(
            **cols,
            model_type="glm",
            estimates=1.0,
            se=1.0,
            t=1.0,
            pval=p,
            regular_FDR=bh,
            empirical_pval=p,
            empirical_FDR=bh,
        ),
        index=ids,
    )
    return ours, reference, dict(prior_df=2.0, prior_variance=1.0, empirical_null=null)


def test_coverage_and_all_ties():
    report = comparison.evaluate(*pair([0.045] * 4 + [0.05] * 4))
    assert report["passed"]
    nearest = report["all_nearest_ties"]["empirical"]["satuRn"]
    assert nearest["below"]["ids"] == ["t0", "t1", "t2", "t3"]
    assert nearest["at_or_above"]["value"] == 0.05
    assert nearest["at_or_above"]["ids"] == ["t4", "t5", "t6", "t7"]


@pytest.mark.parametrize("q", [[0.05, 0.055], [0.045, 0.049], [0.01, 0.2]])
def test_agreement_without_coverage_fails(q):
    report = comparison.evaluate(*pair(q))
    assert report["numerical_passed"] and not report["passed"]


def test_convergence_and_tolerance_are_independent():
    ours, ref, info = pair([0.049, 0.055])
    ours.loc["t0", "coef_lower_leg"] = ref.loc["t0", "coef_lower_leg"] = 31
    report = comparison.evaluate(ours, ref, info)
    assert report["coverage"]["informative"] and not report["passed"]
    assert report["guard_failures"]["satuRn"] == ["t0"]
    ours.loc["t0", "coef_lower_leg"] = 0
    report = comparison.evaluate(ours, ref, info)
    assert not report["criteria"]["coef_lower_leg within tolerance"]


def test_zero_reference_and_absolute_error():
    ours, ref, info = pair([0.049, 0.051])
    ours.loc["t0", "coef_intercept"] = 1e-8
    report = comparison.evaluate(ours, ref, info)
    metrics = report["quantities"]["coef_intercept"]
    assert metrics["max_relative_error"] is None
    assert metrics["outside_ids"] == ["t0"]
    assert not report["numerical_passed"]
    assert any("n/a" in line for line in comparison.gate._agreement_lines(report))


def test_discordant_call_within_tolerance():
    ours, ref, info = pair([0.049999999, 0.051])
    ours.loc["t0", "empirical_pvalue"] = 0.025
    ours["empirical_fdr"] = false_discovery_control(ours.empirical_pvalue.to_numpy())
    report = comparison.evaluate(ours, ref, info)
    assert report["quantities"]["empirical_fdr"]["passed"]
    assert report["calls"]["empirical"]["satuRn_only"] == ["t0"]
    assert report["coverage"]["informative"] and not report["passed"]


@pytest.mark.skipif(not (folder / "archive/results.csv.gz").exists(), reason="Git archive only")
def test_reference_archive():
    import gzip
    import hashlib
    import io
    import json

    archive = folder / "archive"
    info = json.loads((archive / "runtime.json").read_text())
    raw = gzip.decompress((archive / "results.csv.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == info["results_sha256"]
    assert info["packages"]["satuRn"] == "1.20.0"
    frame = pd.read_csv(io.BytesIO(raw), index_col=0, dtype=str)
    regular = pd.read_csv(archive / "regular.csv.gz", index_col=0, dtype=str)
    assert frame.index.equals(regular.index) and frame.gene_id.equals(regular.gene_id)
    for p, q in (("pval", "regular_FDR"), ("empirical_pval", "empirical_FDR")):
        np.testing.assert_allclose(
            false_discovery_control(frame[p].to_numpy(float)), frame[q].to_numpy(float), rtol=1e-12
        )

    report = json.loads(
        (folder.parents[1] / "reports/validated/gtex-skin-2026-12-21.json").read_text()
    )
    observed = comparison.gate.coverage(frame.index.to_numpy(), frame.empirical_FDR.to_numpy(float))
    assert observed == report["coverage"] and not observed["informative"]
    assert not report["passed"] and not report["numerical_passed"]
    assert len(report["quantities"]["empirical_fdr"]["outside_ids"]) == 1507
    assert report["calls"]["empirical"]["identical"]

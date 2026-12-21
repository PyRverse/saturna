"""Archived GTEx heart evidence and the separation of its three outcomes."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control

from saturna._empirical import empirical_pvalues, estimate_empirical_null

ROOT = Path(__file__).parents[1]
folder = ROOT / "benchmarks/gtex-sequence"


def load(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT))
    spec = importlib.util.spec_from_file_location(
        "compare_sequence", folder / "compare_sequence.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def comparison(monkeypatch):
    return load(monkeypatch)


def pair(q):
    p = np.array(q) * np.arange(1, len(q) + 1) / len(q)
    index = pd.Index([f"t{i}" for i in range(len(p))], name="transcript_id")
    bh = false_discovery_control(p)
    shared = dict(
        gene_id="g", dispersion=1.0, residual_df=46.0, variance_posterior=1.0,
        coef_intercept=0.0, coef_site=1.0, df=48.0,
    )  # fmt: skip
    ours = pd.DataFrame(
        dict(**shared, estimate=1.0, standard_error=1.0, statistic=1.0, pvalue=p, fdr=bh,
             empirical_pvalue=p, empirical_fdr=bh), index=index,
    )  # fmt: skip
    reference = pd.DataFrame(
        dict(**shared, model_type="glm", estimates=1.0, se=1.0, t=1.0, pval=p, regular_FDR=bh,
             empirical_pval=p, empirical_FDR=bh), index=index,
    )  # fmt: skip
    null = dict(observations=len(q), location=0.0, scale=1.0)
    ours.attrs.update(moderation_prior=dict(df=2.0, variance=1.0), empirical_null=null)
    return ours, reference, dict(prior_df=2.0, prior_variance=1.0, empirical_null=null)


def outcomes(report):
    return tuple(report[f"{k}_passed"] for k in ("numerical", "decisions", "coverage"))


def test_each_outcome_fails_alone(comparison):
    report = comparison.evaluate(*pair([0.049, 0.051]))
    assert outcomes(report) == (True, True, True) and report["passed"]

    report = comparison.evaluate(*pair([0.01, 0.2]))
    assert outcomes(report) == (True, True, False) and not report["passed"]

    ours, reference, info = pair([0.049, 0.051])
    ours["empirical_pvalue"] *= 1 + 1e-4
    ours["empirical_fdr"] = false_discovery_control(ours.empirical_pvalue.to_numpy())
    report = comparison.evaluate(ours, reference, info)
    assert outcomes(report) == (False, True, True) and not report["passed"]

    ours, reference, info = pair([0.049999999, 0.051])
    ours.loc["t0", "empirical_pvalue"] = 0.025
    ours["empirical_fdr"] = false_discovery_control(ours.empirical_pvalue.to_numpy())
    report = comparison.evaluate(ours, reference, info)
    assert outcomes(report) == (True, False, True) and not report["passed"]
    assert report["calls"]["empirical"]["satuRn_only"] == ["t0"]


def test_guards_and_row_order_fail_the_comparison(comparison):
    ours, reference, info = pair([0.049, 0.051])
    ours.loc["t0", "coef_site"] = reference.loc["t0", "coef_site"] = 31
    report = comparison.evaluate(ours, reference, info)
    assert report["guard_failures"] == {"saturna": ["t0"], "satuRn": ["t0"]}
    assert not report["numerical_passed"]
    ours, reference, info = pair([0.049, 0.051])
    attrs = ours.attrs
    ours = ours.iloc[::-1]
    ours.attrs = attrs
    assert outcomes(comparison.evaluate(ours, reference, info)) == (False, False, False)


archive_only = pytest.mark.skipif(
    not (folder / "archive/heart/results.csv.gz").exists(), reason="Git archive only"
)


@archive_only
def test_archived_reference_qualifies_and_matches_the_report(comparison):
    reference, runtime = comparison.read_reference("heart")
    frozen = json.loads((folder / "hashes.json").read_text())["heart"]
    assert (len(reference), reference.gene_id.nunique()) == (frozen["transcripts"], frozen["genes"])
    assert runtime["packages"]["satuRn"] == "1.20.0"
    observed = comparison.gate.coverage(
        reference.index.to_numpy(), reference.empirical_FDR.to_numpy()
    )
    assert (observed["in_[0.045,0.05)"], observed["in_[0.05,0.055]"]) == (22, 27)
    assert runtime["qualification"]["qualifies"]
    report = json.loads((ROOT / "reports/validated/gtex-heart-2026-12-21.json").read_text())
    assert report["coverage"] == observed
    assert report["reference_sha256"] == runtime["results_sha256"]
    # The numerical failure is retained, not waived.
    assert outcomes(report) == (False, True, True) and not report["passed"]
    failed = {k: v["outside_tolerance"] for k, v in report["quantities"].items() if not v["passed"]}
    assert failed == {"empirical_pvalue": 1692, "empirical_fdr": 4379}


@archive_only
def test_refitted_null_reproduces_every_real_data_decision(comparison):
    """Runs the current empirical code on R's regular statistics near the threshold."""
    reference, runtime = comparison.read_reference("heart")
    null = estimate_empirical_null(reference.pval, reference.t)
    for key in ("location", "scale"):
        assert abs(getattr(null, key) - runtime["empirical_null"][key]) < 1e-5
    adjusted = false_discovery_control(empirical_pvalues(reference.pval, reference.t, null))
    np.testing.assert_array_equal(adjusted < 0.05, reference.empirical_FDR < 0.05)
    assert (adjusted < 0.05).sum() == 270

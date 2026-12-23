"""Compare the handling of difficult transcripts with committed satuRn output.

The limits and the allowed differences were fixed in reference/status/README.md first.
"""

import hashlib
import json
import platform
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose
from scipy.stats import false_discovery_control

from saturna import fit_dtu, test_dtu
from saturna._moderation import moderate_variances

HERE = Path(__file__).resolve().parents[1] / "reference/status"
RUNTIME = json.loads((HERE / "outputs/runtime.json").read_text())
LIMITS = {"rtol": 2e-8, "atol": 2e-10}
RESULTS = {"estimate": "estimates", "standard_error": "se", "statistic": "t", "pvalue": "pval"}


def load_input(name):
    counts = pd.read_csv(HERE / f"inputs/{name}-counts.csv", index_col=0)
    return counts, counts.pop("gene_id")


def load_design(name):
    return pd.read_csv(HERE / f"outputs/{name}-design.csv", index_col=0)


def load_output(name):
    return pd.read_csv(HERE / f"outputs/{name}.csv", index_col=0)


def fit(name, **options):
    counts, genes = load_input(RUNTIME["scenarios"][name]["input"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return fit_dtu(counts, genes, load_design(name), **options)


def check_fit(fitted, reference, prior, rows=slice(None), confounded=()):
    expected = reference[[f"coef_{name}" for name in fitted.coefficient_names]].copy()
    expected[[f"coef_{name}" for name in confounded]] = np.nan
    assert_allclose(fitted.coefficients[rows], expected.to_numpy()[rows], **LIMITS)
    for name in ("dispersion", "residual_df", "variance_posterior", "df_posterior"):
        assert_allclose(getattr(fitted, name)[rows], reference[name].to_numpy()[rows],
                        err_msg=name, **LIMITS)
    assert_allclose(fitted.moderation.prior_df, float(prior["df"]), **LIMITS)
    assert_allclose(fitted.moderation.prior_variance, float(prior["variance"]), **LIMITS)


def check_test(fitted, reference, label, contrast, changed=()):
    """Compare one contrast. Rows in changed are checked separately by the caller."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = test_dtu(fitted, contrast)
    expected = reference[[f"{label}_{name}" for name in RESULTS.values()]].copy()
    expected.columns = list(RESULTS)
    same = ~result.index.isin(changed)
    for name in RESULTS:
        assert_allclose(result[name][same], expected[name][same], err_msg=name, **LIMITS)
    pvalues = expected["pvalue"].where(same, result["pvalue"])
    tested = pvalues.notna()
    adjusted = pd.Series(np.nan, index=result.index)
    adjusted[tested] = false_discovery_control(pvalues[tested])
    if not len(changed):
        assert_allclose(adjusted, reference[f"{label}_regular_FDR"], rtol=1e-12)
    assert_allclose(result["fdr"], adjusted, **LIMITS)
    assert ((result["fdr"] < 0.05) == (adjusted < 0.05)).all()
    return result


def test_manifest():
    manifest = json.loads((HERE / "manifest.json").read_text())
    for name, digest in manifest["sha256"].items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    assert manifest["runtime"]["packages"]["satuRn"] == "1.20.0"
    assert manifest["runtime"]["packages"]["limma"] == "3.68.4"


@pytest.mark.parametrize("name", ["structural_filtered", "zero_equal_df", "zero_unequal_df",
                                  "redundant", "depth"])
def test_scenario(name):
    scenario, reference = RUNTIME["scenarios"][name], load_output(name)
    fitted = fit(name)
    rows = np.isin(fitted.transcript_ids, reference.index)
    if name == "structural_filtered":
        full = RUNTIME["scenarios"]["structural"]
        assert full["test_error"] == "argument is of length zero"  # satuRn stops here
        types = load_output("structural")["type"]
        assert (fitted.status[types == "lonelyTranscript"] == "single_transcript").all()
        assert (fitted.status[types == "fitError"] == "no_reads").all()
        assert np.isnan(fitted.coefficients[~rows]).all()
        reference = reference.reindex(fitted.transcript_ids)
    else:
        assert rows.all()
    # S9: copy repeats group B, so satuRn's "B vs A" is the sum of both effects.
    confounded = ["groupB"] if name == "redundant" else []
    check_fit(fitted, reference, scenario["prior"], rows, confounded)
    for label, contrast in scenario["contrasts"].items():
        if confounded and label == "BvA":
            with pytest.warns(UserWarning, match="not estimable for 120 of 120"):
                assert test_dtu(fitted, contrast, empirical=False)["pvalue"].isna().all()
            contrast = [0, 1, 0, 1, 0]
        check_test(fitted, reference, label, contrast)
    if name.startswith("zero"):
        assert list(fitted.status[:6]) == ["zero_dispersion"] * 6
    if name == "redundant":
        assert fitted.dropped_coefficients == ("copy",)


@pytest.mark.parametrize("name", ["groups_intercept", "groups_means"])
def test_unidentified_coefficients(name):
    scenario, reference = RUNTIME["scenarios"][name], load_output(name)
    means = load_output("groups_means")
    fitted = fit(name)
    genes = pd.Series(fitted.gene_ids, index=fitted.transcript_ids)
    no_df = genes.isin(["g4", "g5"])
    assert (fitted.status[no_df] == "too_few_samples").all()
    partial = genes.isin(["g1", "g2", "g3", "g6"])
    assert (fitted.status[partial] == "partially_estimable").all()
    assert set(fitted.status[~partial & ~no_df]) == {"ok"}
    check_fit(fitted, reference, scenario["prior"], np.flatnonzero(~partial & ~no_df))
    # Groups with reads, and so the contrasts each gene can estimate.
    present = {"g1": "BC", "g2": "AB", "g3": "C", "g6": "BC"}
    for label, contrast in scenario["contrasts"].items():
        changed = genes.index[partial | no_df]
        result = check_test(fitted, reference, label, contrast, changed)
        assert result.loc[no_df[no_df].index, list(RESULTS)].isna().all(axis=None)
        for transcript in genes.index[partial]:
            row = result.loc[transcript]
            if set(label) - {"v"} <= set(present[genes[transcript]]):
                expected = means.loc[transcript, [f"{label}_{x}" for x in RESULTS.values()]]
                assert_allclose(row[list(RESULTS)].astype(float), expected.astype(float),
                                **LIMITS)
                assert row["status"] == "partially_estimable"
            else:
                assert row[list(RESULTS)].isna().all()
                assert row["status"] == "contrast_not_estimable"


def test_satuRn_reports_another_comparison_for_an_empty_reference_group():
    intercept, means = load_output("groups_intercept"), load_output("groups_means")
    # g1 has no reads in A. satuRn's "B vs A" is B minus C, with the same p-value.
    assert_allclose(intercept.loc["t1", "BvA_estimates"], -means.loc["t1", "CvB_estimates"])
    assert_allclose(intercept.loc["t1", "BvA_pval"], means.loc["t1", "CvB_pval"])
    assert np.isnan(means.loc["t1", "BvA_pval"])


def test_runaway_fits_are_refitted():
    scenario = RUNTIME["scenarios"]["divergent"]
    fitted = fit("divergent")
    runaway = np.isin(fitted.transcript_ids, scenario["runaway"])
    assert (fitted.status[runaway] == "refitted").all()
    assert (fitted.status[~runaway] == "ok").all()
    reference = load_output("divergent_refitted")
    check_fit(fitted, reference, scenario["refitted_prior"])
    check_test(fitted, reference, "BvA", [0, 1])


@pytest.mark.skipif(sys.platform != "linux" or platform.machine() != "x86_64",
                    reason="satuRn's runaway numbers depend on rounding")
def test_satuRn_mode_reproduces_runaway_fits():
    scenario = RUNTIME["scenarios"]["divergent"]
    fitted = fit("divergent", divergent="satuRn")
    runaway = np.isin(fitted.transcript_ids, scenario["runaway"])
    assert (fitted.status[runaway] == "diverged").all()
    reference = load_output("divergent")
    check_fit(fitted, reference, scenario["prior"])
    check_test(fitted, reference, "BvA", [0, 1])


@pytest.mark.parametrize("name", list(RUNTIME["moderation"]))
def test_moderation_matches_limma(name):
    case = RUNTIME["moderation"][name]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = moderate_variances(case["var"], case["df"])
    assert_allclose(result.posterior, np.array(case["posterior"], dtype=float), **LIMITS)
    assert_allclose(result.prior_df, float(case["prior_df"]), **LIMITS)
    assert_allclose(result.prior_variance, float(case["prior_variance"]), **LIMITS)
    assert any("exactly zero" in str(w.message) for w in caught) == (name == "mostly_zero_equal")

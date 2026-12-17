"""Tests for the GSE172421 comparison gate. They need neither R nor the counts."""

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control, norm
from scipy.stats import t as student_t

from saturna._empirical import empirical_pvalues, estimate_empirical_null

FOLDER = Path(__file__).parents[1] / "benchmarks/gse172421"


def _load_compare():
    sys.path.insert(0, str(FOLDER))
    try:
        spec = importlib.util.spec_from_file_location("gse172421_compare", FOLDER / "compare.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(FOLDER))
    return module


compare = _load_compare()
# The compressed R tables are kept in Git but excluded from the source archive.
needs_reference = pytest.mark.skipif(
    not (FOLDER / "reference/results.csv.gz").exists(),
    reason="R reference tables are not distributed in the sdist; use a Git checkout")


def _pair(n=800, seed=172421):
    """Matching Saturna-like and satuRn-like outputs with informative empirical calls."""
    rng = np.random.default_rng(seed)
    ids = pd.Index([f"T{i:05d}" for i in range(n)], name="transcript_id")
    genes = [f"G{i // 2:05d}" for i in range(n)]
    df = np.full(n, 6.37)
    statistic = np.concatenate([rng.normal(0, 1.0, n - 60), rng.normal(6.5, 1.0, 60)])
    p = 2 * student_t.sf(np.abs(statistic), df)
    null = estimate_empirical_null(p, statistic)
    empirical = empirical_pvalues(p, statistic, null)
    coefficient = rng.normal(0, 1, n)
    se = np.abs(coefficient / statistic)
    common = {"gene_id": genes, "dispersion": rng.gamma(2, 1, n), "residual_df": 4.0,
              "variance_posterior": rng.gamma(2, 1, n), "df": df, "coef_intercept":
              rng.normal(0, 1, n), "coef_HCC827": coefficient}
    result = pd.DataFrame({**common, "estimate": coefficient, "standard_error": se,
                           "statistic": statistic, "pvalue": p,
                           "fdr": false_discovery_control(p), "empirical_pvalue": empirical,
                           "empirical_fdr": false_discovery_control(empirical)}, index=ids)
    result.attrs["moderation_prior"] = {"df": 2.37, "variance": 5.9}
    result.attrs["empirical_null"] = {"location": null.location, "scale": null.scale,
                                      "observations": null.observations}
    reference = pd.DataFrame({**common, "model_type": "glm", "estimates": coefficient,
                              "se": se, "t": statistic, "pval": p,
                              "regular_FDR": false_discovery_control(p),
                              "empirical_pval": empirical,
                              "empirical_FDR": false_discovery_control(empirical)}, index=ids)
    runtime = {"prior_df": 2.37, "prior_variance": 5.9,
               "empirical_null": {"location": null.location, "scale": null.scale,
                                  "observations": null.observations}}
    return result, reference, runtime


def _failed(evaluation):
    return {name for name, ok in evaluation["criteria"].items() if not ok}


def test_identical_outputs_pass():
    result, reference, runtime = _pair()
    evaluation = compare.evaluate(result, reference, runtime)
    assert evaluation["passed"], _failed(evaluation)
    assert evaluation["calls"]["empirical"]["satuRn"] > 0


def _with_empirical(result, p):
    changed = result.copy()
    changed.attrs = result.attrs
    changed["empirical_pvalue"] = p
    changed["empirical_fdr"] = false_discovery_control(p)
    return changed


def test_inverted_empirical_pvalues_fail():
    result, reference, runtime = _pair()
    inverted = _with_empirical(result, 1 - result["empirical_pvalue"].to_numpy())
    failed = _failed(compare.evaluate(inverted, reference, runtime))
    assert {"empirical_pvalue within tolerance", "empirical_fdr within tolerance",
            "Identical empirical rejection sets at BH < 0.05"} <= failed


def test_shuffled_empirical_pvalues_fail():
    result, reference, runtime = _pair()
    shuffled = np.random.default_rng(1).permutation(result["empirical_pvalue"].to_numpy())
    evaluation = compare.evaluate(_with_empirical(result, shuffled), reference, runtime)
    assert not evaluation["passed"]
    assert evaluation["quantities"]["empirical_pvalue"]["outside_tolerance"] > 0


def test_stale_bh_and_shifted_null_fail():
    result, reference, runtime = _pair()
    stale = result.copy()
    stale.attrs = result.attrs
    stale["empirical_fdr"] = stale["empirical_pvalue"]
    failed = _failed(compare.evaluate(stale, reference, runtime))
    assert "BH over all retained transcripts in both tools and families" in failed
    shifted = json.loads(json.dumps(runtime))
    shifted["empirical_null"]["location"] += 2e-5
    failed = _failed(compare.evaluate(result, reference, shifted))
    assert failed == {"Null location and scale differ by less than 1e-5"}


def test_small_regular_difference_is_reported_by_transcript():
    result, reference, runtime = _pair()
    changed = result.copy()
    changed.attrs = result.attrs
    changed.iloc[3, changed.columns.get_loc("dispersion")] *= 1 + 1e-7
    evaluation = compare.evaluate(changed, reference, runtime)
    assert _failed(evaluation) == {"dispersion within tolerance"}
    assert evaluation["quantities"]["dispersion"]["outside_ids"] == ["T00003"]
    table = compare.disagreements(evaluation, changed, reference)
    assert table[["transcript_id", "quantity"]].values.tolist() == [["T00003", "dispersion"]]


def test_reordered_or_dropped_rows_fail():
    result, reference, runtime = _pair()
    assert not compare.evaluate(result.iloc[::-1], reference, runtime)["passed"]
    assert not compare.evaluate(result.iloc[1:], reference, runtime)["passed"]
    missing = result.copy()
    missing.attrs = result.attrs
    missing.iloc[0, missing.columns.get_loc("pvalue")] = np.nan
    assert "Finite fits and no dropped tests" in _failed(
        compare.evaluate(missing, reference, runtime))


def test_coverage_rule_uses_half_open_and_closed_bounds():
    ids = np.array(["a", "b", "c", "d"])
    covered = compare.coverage(ids, np.array([0.045, 0.0499, 0.055, 0.2]))
    assert covered["informative"]
    assert covered["ids_[0.045,0.05)"] == ["a", "b"]
    assert covered["ids_[0.05,0.055]"] == ["c"]
    assert not compare.coverage(ids, np.array([0.0449, 0.05001, 0.0551, 1]))["ids_[0.045,0.05)"]
    assert not compare.coverage(ids, np.array([0.1, 0.2, 0.3, 1]))["informative"]


@needs_reference
def test_committed_reference_is_consistent():
    manifest, _ = compare.verify_manifest()
    reference = compare.load_reference()
    runtime = json.loads((FOLDER / "reference/runtime.json").read_text())
    assert reference.shape[0] == runtime["transcripts"] == 46688
    assert reference["gene_id"].nunique() == runtime["genes"] == 10671
    assert (reference["model_type"] == "glm").all()
    np.testing.assert_allclose(false_discovery_control(reference["pval"]),
                               reference["regular_FDR"], rtol=1e-12, atol=0)
    null = runtime["empirical_null"]
    z = norm.ppf(reference["pval"] / 2) * np.sign(reference["t"])
    replay = 2 * norm.sf(np.abs((z - null["location"]) / null["scale"]))
    np.testing.assert_allclose(replay, reference["empirical_pval"], rtol=1e-12, atol=0)
    excluded = pd.read_csv(FOLDER / "reference/excluded.csv")
    assert excluded.shape[0] == 53304 - 46688
    assert excluded["transcript_id"].isin(reference.index).sum() == 0
    assert set(manifest["external_sha256"]) == {"counts.RDS", "targets.txt", "chm13.gff3",
                                                "counts.csv", "design.csv"}


@needs_reference
def test_inputs_must_match_the_manifest(tmp_path):
    for name in ("counts.csv", "design.csv"):
        (tmp_path / name).write_text("x\n")
    with pytest.raises(RuntimeError, match="Input does not match the manifest"):
        compare.verify_manifest(tmp_path)


def test_rejected_models_lists_every_failing_transcript():
    # Within-group usage of 0 or ~0.97 with large totals makes unguarded IRLS
    # diverge; the synthetic counts are not taken from GSE172421.
    design = pd.DataFrame({"intercept": 1.0, "HCC827": [0, 0, 0, 1, 1, 1.0]},
                          index=[f"s{i}" for i in range(6)])
    diverging = [100, 100, 0, 0, 800, 0]
    rows = {"a1": diverging, "a2": [300, 300, 400, 1000, 50, 3000],
            "b1": [40, 50, 60, 70, 80, 90], "b2": [60, 50, 40, 30, 20, 10],
            "c1": diverging, "c2": [300, 300, 400, 1000, 50, 3000]}
    counts = pd.DataFrame.from_dict(rows, orient="index", columns=design.index, dtype=float)
    genes = pd.Series(["A", "A", "B", "B", "C", "C"], index=counts.index)
    failures = compare.rejected_models(counts, genes, design)
    # In two-isoform genes the complementary transcript diverges too; gene B fits.
    assert [f["transcript_id"] for f in failures] == ["a1", "a2", "c1", "c2"]
    assert {f["error"] for f in failures} <= {
        "Fitted probabilities reached a numerical boundary",
        "Weighted design is too ill-conditioned for this workflow"}
    with pytest.raises(compare.ModelFitError, match="'a1'"):
        compare.run_saturna(counts, genes, design)

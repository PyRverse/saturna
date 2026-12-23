"""Transcripts that cannot be fitted normally, and the batched fit against the scalar one."""

import warnings

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scalar_glm import fit_quasibinomial
from scipy.special import expit, logit

from saturna import EmpiricalNullError, ModelFitError, _api, _glm, dtu, fit_dtu, test_dtu
from saturna._glm import fit_transcripts, independent_columns, is_estimable

RUNAWAY = np.array([[100, 100, 0, 0, 800, 0], [300, 300, 400, 1000, 50, 3000]], dtype=float)
TWO_GROUPS = np.column_stack([np.ones(6), np.repeat([0, 1], 3)])
COVARIATE = np.column_stack([np.ones(6), np.arange(6) % 2, [-8, -1.7, -0.1, 0.1, 1.7, 8]])


def simulate(genes, samples, seed=0, isoforms=2):
    rng = np.random.default_rng(seed)
    total = rng.negative_binomial(5, 0.03, (genes, 1, samples)) + 5
    usage = rng.dirichlet(np.full(isoforms, 5), (genes, samples)).transpose(0, 2, 1)
    counts = np.round(total * usage, 2).reshape(genes * isoforms, samples)
    return counts, np.repeat([f"g{i}" for i in range(genes)], isoforms)


def quiet(function, *args, **options):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return function(*args, **options)


@pytest.mark.parametrize("block", [1, 500, 2**21])
def test_batched_fit_matches_the_scalar_fit(block):
    counts, genes = simulate(40, 9, seed=1, isoforms=3)
    rng = np.random.default_rng(2)
    counts[6:9, [0, 4]] = counts[30:33, 7] = 0
    design = np.column_stack([np.ones(9), np.arange(9) % 2, rng.normal(size=9)])
    order = rng.permutation(len(counts))  # genes need not be contiguous
    counts, codes = counts[order], pd.factorize(genes[order])[0]
    fit = fit_transcripts(counts, codes, design, block_elements=block)
    assert set(fit.status) == {"ok"}
    for row in range(len(counts)):
        total = counts[codes == codes[row]].sum(axis=0)
        keep = total > 0
        scalar = fit_quasibinomial(counts[row, keep] + 1, total[keep] - counts[row, keep] + 1,
                                   design[keep])
        assert_allclose(fit.coefficients[row], scalar.coefficients, rtol=1e-9, atol=1e-12)
        assert_allclose(fit.dispersion[row], scalar.dispersion, rtol=1e-11)
        assert_allclose(fit.factor[row].T @ fit.factor[row],
                        scalar.information_factor.T @ scalar.information_factor, rtol=1e-9)
        assert (fit.residual_df[row], fit.iterations[row]) == (
            scalar.residual_df, scalar.iterations)


def test_difficult_transcripts_do_not_stop_the_run_or_change_the_others():
    counts, genes = simulate(30, 6, seed=3)
    clean = fit_dtu(counts, genes, TWO_GROUPS)
    extra = np.vstack([np.full(6, 7), np.zeros((3, 6)), [[9, 0, 0, 4, 0, 0], [3, 0, 0, 6, 0, 0]]])
    names = ["single", "empty_single", "empty", "empty", "few", "few"]
    with pytest.warns(UserWarning) as caught:
        fitted = fit_dtu(np.vstack([extra, counts]), [*names, *genes], TWO_GROUPS)
    assert [str(w.message) for w in caught] == [
        "6 of 66 transcripts need attention, 6 of them without results: 2 no_reads, "
        "2 single_transcript, 2 too_few_samples. See the status column"]
    assert list(fitted.status[:6]) == ["single_transcript"] * 2 + ["no_reads"] * 2 + [
        "too_few_samples"] * 2
    for name in ("coefficients", "dispersion", "variance_posterior", "df_posterior",
                 "covariance_unscaled"):
        assert np.isnan(getattr(fitted, name)[:6]).all()
        assert_allclose(getattr(fitted, name)[6:], getattr(clean, name), rtol=1e-12)
    result, expected = (test_dtu(x, [0, 1], empirical=False) for x in (fitted, clean))
    assert result.columns[-1] == "status"
    assert result.iloc[:6][["estimate", "standard_error", "df", "statistic", "pvalue",
                            "fdr"]].isna().all(axis=None)
    assert_allclose(result["fdr"].iloc[6:], expected["fdr"], rtol=1e-12)
    assert result.attrs["status_counts"] == {
        "no_reads": 2, "ok": 60, "single_transcript": 2, "too_few_samples": 2}


def test_a_run_without_any_fit_returns_missing_values():
    result = quiet(dtu, np.zeros((2, 6)), ["a", "a"], TWO_GROUPS, [0, 1])
    assert result["pvalue"].isna().all() and (result["status"] == "no_reads").all()


def test_runaway_fit_is_replaced_by_the_group_maximum():
    counts, genes = simulate(30, 6, seed=4)
    counts, genes = np.vstack([RUNAWAY, counts]), ["r", "r", *genes]
    fitted = quiet(fit_dtu, counts, genes, TWO_GROUPS)
    assert list(fitted.status[:2]) == ["refitted"] * 2
    # With one coefficient per group the maximum is the pooled proportion of the group.
    s, f = RUNAWAY + 1, RUNAWAY[::-1] + 1
    pooled = np.column_stack([s[:, :3].sum(1) / (s + f)[:, :3].sum(1),
                              s[:, 3:].sum(1) / (s + f)[:, 3:].sum(1)])
    control, treated = logit(pooled).T
    assert_allclose(fitted.coefficients[:2], np.column_stack([control, treated - control]),
                    rtol=1e-9)
    mean = np.repeat(pooled, 3, axis=1)
    pearson = np.sum((s - (s + f) * mean) ** 2 / ((s + f) * mean * (1 - mean)), axis=1)
    assert_allclose(fitted.dispersion[:2], pearson / 4, rtol=1e-9)
    raw = quiet(fit_dtu, counts, genes, TWO_GROUPS, divergent="satuRn")
    assert list(raw.status[:2]) == ["diverged"] * 2
    assert np.abs(raw.coefficients[:2]).max() > 1e10
    assert_allclose(raw.dispersion[2:], fitted.dispersion[2:], rtol=1e-12)
    assert raw.moderation.prior_df != fitted.moderation.prior_df
    with pytest.raises(ModelFitError, match="numerical boundary|ill-conditioned"):
        fit_dtu(counts, genes, TWO_GROUPS, on_failure="raise")


def test_refit_with_covariates_has_a_zero_score():
    rng = np.random.default_rng(5)
    design = np.column_stack([np.ones(10), rng.normal(size=(10, 2))])
    total = rng.poisson(rng.gamma(0.3, 3000, (400, 10)))
    first = rng.binomial(total, rng.beta(0.1, 0.1, (400, 10)))
    counts = np.stack([first, total - first], axis=1).reshape(800, 10).astype(float)
    codes = np.repeat(np.arange(400), 2)
    fit = fit_transcripts(counts, codes, design)
    rows = np.flatnonzero(fit.status == "refitted")
    assert rows.size > 20
    totals = np.repeat(total, 2, axis=0)[rows]
    keep, size = totals > 0, totals + 2
    mean = expit(fit.coefficients[rows] @ design.T)
    score = ((counts[rows] + 1 - size * mean) * keep) @ design
    # In units of standard errors, taking the binomial variance.
    assert np.max(np.abs(np.linalg.solve(np.swapaxes(fit.factor[rows], 1, 2),
                                         score[:, :, None]))) < 1e-4


def test_refit_needs_step_halving():
    # Undamped Newton steps from zero do not settle for this gene.
    counts = np.array([[0, 0, 0, 0, 21, 0], [50, 1, 2491, 16, 0, 90]], dtype=float)
    fit = fit_transcripts(counts, np.zeros(2, dtype=int), COVARIATE)
    assert list(fit.status) == ["refitted"] * 2
    size = counts.sum(axis=0) + 2
    score = (counts + 1 - size * expit(fit.coefficients @ COVARIATE.T)) @ COVARIATE
    assert np.abs(score).max() < 1e-4


def test_failed_refit_is_missing_and_takes_no_part_in_moderation(monkeypatch):
    counts, genes = simulate(30, 6, seed=16)
    halving = _glm._halving
    monkeypatch.setattr(_glm, "_halving", lambda *args: halving(*args[:-1], 2))
    with pytest.warns(UserWarning, match="2 of them without results: 2 not_converged"):
        fitted = fit_dtu(np.vstack([RUNAWAY, counts]), ["r", "r", *genes], TWO_GROUPS)
    clean = fit_dtu(counts, genes, TWO_GROUPS)
    assert list(fitted.status[:2]) == ["not_converged"] * 2
    for name in ("coefficients", "covariance_unscaled", "dispersion", "variance_posterior",
                 "df_posterior"):
        assert np.isnan(getattr(fitted, name)[:2]).all()
        assert_allclose(getattr(fitted, name)[2:], getattr(clean, name), rtol=1e-12)
    result = test_dtu(fitted, [0, 1], empirical=False)
    assert result["pvalue"].iloc[:2].isna().all()
    assert (result["status"].iloc[:2] == "not_converged").all()


def test_satuRn_mode_stops_after_25_iterations():
    # No change is smaller than a tolerance of zero, so only the limit ends the fit.
    # Whether a runaway fit settles before that depends on rounding.
    counts, genes = simulate(4, 6, seed=16)
    codes = np.unique(genes, return_inverse=True)[1]
    raw = fit_transcripts(counts, codes, TWO_GROUPS, tolerance=0, divergent="satuRn")
    assert set(raw.iterations) == {25}


def test_strict_mode_accepts_converged_fits_beyond_30():
    # The largest linear predictor is about 34, where the scalar fit still converges.
    counts = np.array([[405, 0, 0, 1, 0, 891], [343, 657, 494, 655, 105, 0]], dtype=float)
    design = np.column_stack([np.ones(6), np.arange(6) % 2,
                              [-3.287, 18.115, -38.236, -233.98, -91.75, 118.01]])
    strict = fit_dtu(counts, ["a", "a"], design, on_failure="raise")
    assert set(strict.status) == {"ok"}
    assert 30 < np.abs(strict.coefficients @ design.T).max() < 37
    for row in range(2):
        scalar = fit_quasibinomial(counts[row] + 1, counts[1 - row] + 1, design)
        assert_allclose(strict.coefficients[row], scalar.coefficients, rtol=1e-8)
        assert_allclose(strict.dispersion[row], scalar.dispersion, rtol=1e-8)
    fitted = quiet(fit_dtu, counts, ["a", "a"], design)
    assert set(fitted.status) == {"refitted"}
    assert_allclose(fitted.coefficients, strict.coefficients, rtol=1e-6)


def test_nonconvergence_is_reported_or_refitted():
    counts, genes = simulate(4, 6, seed=6)
    fitted = quiet(fit_dtu, counts, genes, TWO_GROUPS, max_iter=1)
    assert set(fitted.status) == {"refitted"}
    assert_allclose(fitted.coefficients, fit_dtu(counts, genes, TWO_GROUPS).coefficients,
                    rtol=1e-6, atol=1e-8)


def test_contrast_is_missing_only_where_a_gene_cannot_estimate_it():
    counts, genes = simulate(20, 9, seed=7)
    counts[:2, :3] = 0  # no reads in the reference group
    group = np.repeat([0, 1, 2], 3)
    means = (group[:, None] == [0, 1, 2]).astype(float)
    reference = np.column_stack([np.ones(9), means[:, 1:]])
    a, b = quiet(fit_dtu, counts, genes, reference), quiet(fit_dtu, counts, genes, means)
    # Under a reference parametrization nothing but C - B exists for this gene.
    assert np.isnan(a.coefficients[0]).all() and np.isnan(a.covariance_unscaled[0]).all()
    assert_array_equal(np.isnan(b.coefficients[0]), [True, False, False])
    assert_array_equal(np.isnan(b.covariance_unscaled[0]).sum(), 5)
    for with_reference, with_means, exists in (
        ([0, 1, 0], [-1, 1, 0], False), ([0, 0, 1], [-1, 0, 1], False),
        ([0, -1, 1], [0, -1, 1], True), ([1, 0, 1], [0, 0, 1], True),
    ):
        x = quiet(test_dtu, a, with_reference)
        y = quiet(test_dtu, b, with_means)
        numeric = ["estimate", "standard_error", "df", "statistic", "pvalue", "fdr"]
        assert_allclose(x[numeric], y[numeric], rtol=1e-8, atol=1e-10)
        assert np.isfinite(x["pvalue"].iloc[0]) == exists
        assert (x["status"].iloc[0] == "partially_estimable") == exists
        assert np.isfinite(x["pvalue"].iloc[2:]).all()
    with pytest.warns(UserWarning, match="not estimable for 2 of 40"):
        result = test_dtu(a, [0, 1, 0], empirical=False)
    assert result.attrs["status_counts"] == {"contrast_not_estimable": 2, "ok": 38}
    # The reported part of the covariance is that of the two groups with reads.
    part = quiet(fit_dtu, counts[:2, 3:], genes[:2], means[3:, 1:])
    assert_allclose(b.covariance_unscaled[:2, 1:, 1:], part.covariance_unscaled, rtol=1e-9)


def test_refitted_is_shown_before_partially_estimable():
    counts, genes = simulate(20, 9, seed=17)
    counts[:2] = np.column_stack([RUNAWAY, np.zeros((2, 3))])
    means = (np.repeat([0, 1, 2], 3)[:, None] == [0, 1, 2]).astype(float)
    fitted = quiet(fit_dtu, counts, genes, means)
    assert list(fitted.status[:2]) == ["refitted"] * 2
    assert np.isnan(fitted.coefficients[:2, 2]).all()
    result = quiet(test_dtu, fitted, [-1, 0, 1])
    assert (result["status"].iloc[:2] == "contrast_not_estimable").all()


def test_redundant_columns_are_dropped_from_the_right():
    counts, genes = simulate(20, 8, seed=8)
    a = np.repeat([1.0, 0.0], 4)
    design = pd.DataFrame({"intercept": 1.0, "a": a, "b": 1 - a, "zero": 0.0})
    with pytest.warns(UserWarning, match=(
            r"redundant design columns \['b', 'zero'\].*those of \['intercept', 'a'\]")):
        fitted = fit_dtu(counts, genes, design)
    assert fitted.dropped_coefficients == ("b", "zero")
    small = fit_dtu(counts, genes, design[["intercept", "a"]])
    # a + b equals the intercept, so none of the three is identified by itself.
    assert np.isnan(fitted.coefficients).all() and np.isnan(fitted.covariance_unscaled).all()
    expected = quiet(test_dtu, small, [0, 1])
    # a - b is identified by the whole design although b was dropped; a or b alone is not.
    for contrast, sign in (([0, 1, -1, 0], 1), ([0, -1, 1, 0], -1)):
        result = quiet(test_dtu, fitted, contrast)
        assert_allclose(result["estimate"], sign * expected["estimate"], rtol=1e-12)
        assert_allclose(result["pvalue"], expected["pvalue"], rtol=1e-9)
    for contrast in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]):
        result = quiet(test_dtu, fitted, contrast)
        assert result["pvalue"].isna().all()
        assert (result["status"] == "contrast_not_estimable").all()
    with pytest.raises(ValueError, match="full column rank"):
        fit_dtu(counts, genes, design, on_failure="raise")
    with pytest.warns(UserWarning, match="coefficients are missing$"):
        fitted = fit_dtu(counts, genes, design[["intercept", "a", "zero"]])
    assert_allclose(fitted.coefficients[:, :2], small.coefficients)
    assert_allclose(fitted.covariance_unscaled[:, :2, :2], small.covariance_unscaled)


def test_confounded_columns_give_the_same_answer_in_any_order():
    counts, genes = simulate(20, 9, seed=18)
    group = np.repeat([0, 1, 2], 3)
    design = pd.DataFrame({"intercept": 1.0, "B": group == 1, "C": group == 2,
                           "batch": group == 2}, dtype=float)
    contrasts = pd.DataFrame({"B": [0, 1, 0, 0], "C": [0, 0, 1, 0], "batch": [0, 0, 0, 1],
                              "C and batch": [0, 0, 1, 1]}, index=design.columns)
    tables = []
    for order in (list(design), ["intercept", "B", "batch", "C"], ["batch", "C", "B", "intercept"]):
        fitted = quiet(fit_dtu, counts, genes, design[order])
        shown = np.array(fitted.coefficient_names)[np.isfinite(fitted.coefficients).all(axis=0)]
        assert set(shown) == {"intercept", "B"}
        tables.append({name: quiet(test_dtu, fitted, contrasts.loc[order, name])
                       for name in contrasts})
    for table in tables:
        for name in ("C", "batch"):
            assert (table[name]["status"] == "contrast_not_estimable").all()
            assert table[name]["pvalue"].isna().all()
        for name in ("B", "C and batch"):
            assert (table[name]["status"] == "ok").all()
            for column in ("estimate", "standard_error", "pvalue"):
                assert_allclose(table[name][column], tables[0][name][column], rtol=1e-7)


@pytest.mark.parametrize("scale", [1e-9, 1.0, 1e9])
def test_estimability_does_not_depend_on_column_scale(scale):
    rng = np.random.default_rng(9)
    covariate = rng.normal(size=12)
    design = np.column_stack([np.ones(12), covariate * scale, 2 - 3 * covariate, np.arange(12)])
    kept, relations = independent_columns(design)
    assert_array_equal(kept, [True, True, False, True])
    assert is_estimable(np.array([0, 0, 0, 1.0]), kept, relations)
    assert is_estimable(design[3], kept, relations)
    assert not is_estimable(np.array([0, 1.0, 0, 0]), kept, relations)
    assert not is_estimable(np.array([0, 0, 1.0, 0]), kept, relations)


def test_badly_scaled_covariate_gives_the_same_tests():
    counts, genes = simulate(20, 10, seed=10)
    depth = np.random.default_rng(11).uniform(2e7, 6e7, 10)
    group = np.arange(10) % 2
    raw = fit_dtu(counts, genes, np.column_stack([np.ones(10), group, depth]))
    scaled = fit_dtu(counts, genes, np.column_stack([np.ones(10), group, depth / 1e7]))
    x, y = (test_dtu(f, [0, 1, 0], empirical=False) for f in (raw, scaled))
    assert_allclose(x["pvalue"], y["pvalue"], rtol=1e-9)
    with pytest.warns(UserWarning, match="nearly collinear"):
        fit_dtu(counts, genes, np.column_stack([np.ones(10), group, group + depth * 1e-17]))


def test_zero_dispersion_is_kept_and_moderated():
    counts, genes = simulate(30, 6, seed=12)
    counts[1] = counts[0]
    with pytest.warns(UserWarning, match="2 zero_dispersion"):
        fitted = fit_dtu(counts, genes, TWO_GROUPS)
    assert_array_equal(fitted.dispersion[:2], 0)
    result = test_dtu(fitted, [0, 1], empirical=False)
    assert (result["pvalue"].iloc[:2] > 0.999).all()
    # Two transcripts are not moderated, so there is no variance to test with.
    pair = quiet(dtu, counts[:2], genes[:2], TWO_GROUPS, [0, 1])
    assert pair["pvalue"].isna().all() and (pair["status"] == "zero_dispersion").all()


def test_a_prior_that_cannot_be_estimated_does_not_stop_the_run():
    # Unequal df and no positive dispersion: limma stops with "Could not estimate prior df".
    counts, genes = np.full((8, 6), 5.0), np.repeat(list("abcd"), 2)
    counts[:2, 0] = 0
    with pytest.warns(UserWarning) as caught:
        fitted = fit_dtu(counts, genes, TWO_GROUPS)
    assert any("Variances were not moderated" in str(w.message) for w in caught)
    assert fitted.moderation.method == "unmoderated"
    result = quiet(test_dtu, fitted, [0, 1])
    assert result["pvalue"].isna().all() and (result["status"] == "zero_dispersion").all()


def test_five_hundred_tests_counts_valid_tests_only():
    counts, genes = simulate(251, 6, seed=13)
    counts[:4] = 0
    fitted = quiet(fit_dtu, counts, genes, TWO_GROUPS)
    with pytest.warns(UserWarning, match="Fewer than 500 valid tests"):
        result = test_dtu(fitted, [0, 1])
    assert result["empirical_pvalue"].isna().all()
    counts[:2] = [[5, 9, 3, 6, 2, 8], [4, 3, 8, 6, 5, 2]]
    result = quiet(dtu, counts, genes, TWO_GROUPS, [0, 1])
    assert result.attrs["empirical_null"]["observations"] == 500
    assert result["empirical_fdr"].notna().sum() == 500
    assert result["empirical_fdr"].iloc[2:4].isna().all()


def test_empirical_failure_keeps_the_regular_results(monkeypatch):
    counts, genes = simulate(260, 6, seed=14)
    fitted = fit_dtu(counts, genes, TWO_GROUPS)
    regular = test_dtu(fitted, [0, 1], empirical=False)

    def fail(*_):
        raise EmpiricalNullError("no central spread")

    monkeypatch.setattr(_api, "estimate_empirical_null", fail)
    with pytest.warns(UserWarning, match="Empirical correction failed.*no central spread"):
        result = test_dtu(fitted, [0, 1])
    pd.testing.assert_frame_equal(result, regular)
    assert result.attrs["empirical_null"] == {"applied": False, "reason": "no central spread"}
    with pytest.raises(EmpiricalNullError, match="no central spread"):
        test_dtu(fitted, [0, 1], empirical=True)


@pytest.mark.parametrize("convert", [
    np.asarray, lambda x: x.astype(np.int32), lambda x: x.astype(np.uint16),
    lambda x: x.astype(np.float32), lambda x: x.tolist(), lambda x: x.astype(object),
    pd.DataFrame, lambda x: pd.DataFrame(x).astype({0: float}),
    lambda x: pd.DataFrame(x).astype("Int64"), np.asfortranarray,
])
def test_equal_counts_of_any_type_give_equal_results(convert):
    counts = np.round(simulate(5, 6, seed=15)[0]).astype(np.int64)
    genes = np.repeat(range(5), 2)
    expected = fit_dtu(counts, genes, TWO_GROUPS)
    before = counts.copy()
    assert_array_equal(fit_dtu(convert(counts), genes, TWO_GROUPS).coefficients,
                       expected.coefficients)
    assert_array_equal(counts, before)


@pytest.mark.parametrize("bad", [
    np.ones((4, 6), dtype=bool), np.ones((4, 6), dtype=complex), np.full((4, 6), "1"),
    np.full((4, 6), 2**53 + 1), np.full((4, 6), 2**64 - 1, dtype=np.uint64),
    np.full((4, 6), np.nan), np.full((4, 6), -1), pd.DataFrame(np.ones((4, 6), dtype=bool)),
    pd.DataFrame({i: [2**53 + 1] * 4 if i else [0.5] * 4 for i in range(6)}),
])
def test_invalid_arrays_are_rejected_by_type(bad):
    with pytest.raises(ValueError, match="counts|Integer count"):
        fit_dtu(bad, ["a", "a", "b", "b"], TWO_GROUPS)


def test_unknown_options_are_rejected():
    counts, genes = simulate(4, 6)
    for option in ({"on_failure": "ignore"}, {"divergent": "halve"}):
        with pytest.raises(ValueError, match="must be"):
            fit_dtu(counts, genes, TWO_GROUPS, **option)

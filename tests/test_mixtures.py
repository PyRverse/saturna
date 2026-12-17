import numpy as np
import pytest
from scipy.stats import norm

from saturna import EmpiricalNullError, dtu
from saturna._empirical import EmpiricalNull, empirical_pvalues, estimate_empirical_null


@pytest.mark.parametrize("n", [499, 500])
def test_auto_switch_with_valid_bulk_transcripts(n):
    sizes = [2] * ((n - 3) // 2) + [3] if n % 2 else [2] * (n // 2)
    rng = np.random.default_rng(64099)
    x = np.column_stack([np.ones(8), np.repeat([0, 1], 4)])
    y = rng.poisson(100, size=(n, 8))
    genes = np.repeat(np.arange(len(sizes)), sizes)
    if n == 499:
        with pytest.warns(UserWarning, match="Fewer than 500"):
            result = dtu(y, genes, x, [0, 1])
        assert result.empirical_pvalue.isna().all()
    else:
        result = dtu(y, genes, x, [0, 1])
        assert np.isfinite(result.empirical_pvalue).all()
    assert np.isfinite(result.pvalue).sum() == n


def test_extreme_tails_excluded_from_fit_but_transformed():
    p = np.array([0, 1e-250, 2 * norm.sf(11), 1.0])
    observed = empirical_pvalues(p, np.ones(4), EmpiricalNull(0, 1, 500))
    np.testing.assert_allclose(observed, p, rtol=1e-11, atol=0)
    with pytest.raises(EmpiricalNullError, match="tail filtering"):
        estimate_empirical_null(np.zeros(500), np.ones(500))
    with pytest.raises(EmpiricalNullError, match="central spread"):
        estimate_empirical_null(np.full(500, 0.25), np.ones(500))


def test_archived_bh_failures_follow_rank_scaling():
    from pathlib import Path

    import pandas as pd

    folder = Path(__file__).parents[1] / "benchmarks/mixtures"
    archive = pd.read_csv(folder / "replicates.csv")
    trace = pd.read_csv(folder / "trace.csv")
    np.testing.assert_array_equal(trace.seed, archive.loc[archive.bh_outside > 0, "seed"])
    np.testing.assert_array_equal(trace.transcript, trace.driver)
    np.testing.assert_allclose(trace.bh_error, abs(trace.p_delta) * 600 / trace["rank"], atol=1e-12)
    assert (trace.bh_error > trace.tolerance).all()


def _load_trace():
    import importlib.util
    import sys
    from pathlib import Path

    folder = Path(__file__).parents[1] / "benchmarks/mixtures"
    sys.path.insert(0, str(folder))
    try:
        spec = importlib.util.spec_from_file_location("mixtures_trace", folder / "trace.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(folder))
    return module


def _synthetic_trace_inputs(trace, shift):
    """Python and stand-in R outputs that differ only in the fitted null location."""
    import pandas as pd

    from saturna._api import _bh

    rng = np.random.default_rng(64500)
    z = np.concatenate([rng.normal(0.02, 1.05, 560), rng.normal(4.5, 1.0, 40)])
    p, t = 2 * norm.sf(np.abs(z)), -z
    python_null = estimate_empirical_null(p, t)
    python_p = empirical_pvalues(p, t, python_null)
    result = pd.DataFrame({"pvalue": p, "statistic": t, "empirical_pvalue": python_p,
                           "empirical_fdr": _bh(python_p)})
    result.attrs["empirical_null"] = {"location": python_null.location,
                                      "scale": python_null.scale}
    r_null = EmpiricalNull(python_null.location + shift, python_null.scale, z.size)
    r_p = empirical_pvalues(p, t, r_null)
    lower, upper = trace.second_stage_interval(trace.central_statistics(p, t))
    ref = pd.DataFrame({"id": np.arange(z.size), "location": r_null.location,
                        "scale": r_null.scale, "p": r_p, "bh": _bh(r_p),
                        "lower": lower, "upper": upper})
    return result, ref


def test_trace_finds_no_failures_for_identical_nulls():
    trace = _load_trace()
    result, ref = _synthetic_trace_inputs(trace, 0.0)
    assert trace.inspect(1, result, ref) == []


def test_trace_attributes_bh_failures_to_the_null_offset():
    trace = _load_trace()
    shift = 2e-4
    result, ref = _synthetic_trace_inputs(trace, shift)
    rows = trace.inspect(1, result, ref)
    assert rows
    scaled = 0
    for row in rows:
        assert row["bh_error"] > row["tolerance"]
        i, rank, n = row["transcript"], row["rank"], len(ref)
        python_self_set = np.isclose(
            result.empirical_fdr.iloc[i], result.empirical_pvalue.iloc[i] * n / rank,
            rtol=1e-12, atol=0)
        if row["driver"] == i and python_self_set:
            # Both adjusted values are set by this transcript at the same rank.
            assert row["bh_error"] == pytest.approx(abs(row["p_delta"]) * n / rank, rel=1e-9)
            scaled += 1
        # Both roots are solved on the same interval, so only the stand-in R null is off.
        assert row["interval_effect"] < 1e-9
        assert row["py_distance"] < 1e-6
        assert row["r_distance"] == pytest.approx(shift, rel=1e-3)
    assert scaled


def test_trace_rejects_inconsistent_reference():
    trace = _load_trace()
    result, ref = _synthetic_trace_inputs(trace, 2e-4)
    stale = ref.copy()
    stale.loc[0, "bh"] += 1e-9
    with pytest.raises(AssertionError):
        trace.inspect(1, result, stale)
    narrow = ref.copy()
    narrow["upper"] = np.sort(trace.central_statistics(
        result.pvalue.to_numpy(), result.statistic.to_numpy()))[-2] - 0.5
    with pytest.raises(AssertionError):
        trace.inspect(1, result, narrow)


def test_moment_solver_uses_the_bounds_it_is_given():
    trace = _load_trace()
    rng = np.random.default_rng(64501)
    z = rng.normal(0.1, 1.2, 4000)
    central = z[(z >= -2) & (z <= 2)]
    wide = trace.solve_moments(central, -2.0, 2.0, (0.1, 1.2), "test")
    shifted = trace.solve_moments(central, -2.0, 2.5, (0.1, 1.2), "test")
    assert np.max(np.abs(wide - shifted)) > 1e-3
    np.testing.assert_allclose(
        trace.moment_residuals(wide, central, -2.0, 2.0), 0, atol=1e-10)

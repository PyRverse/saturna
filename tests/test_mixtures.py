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

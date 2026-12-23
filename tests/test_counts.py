"""Input checks for counts: exact values, messages for bad data, and sparse matrices."""

import warnings

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_array_equal
from scipy import sparse

from saturna import filter_transcripts, fit_dtu, test_dtu
from saturna._counts import EXACT, read_counts

REAL = "real numbers, without booleans or strings"
PRECISION = "Integer count exceeds float64 precision"
FINITE = "counts must be finite and nonnegative; missing values are unsupported"
SHAPE = "counts must be a nonempty transcript-by-sample matrix"
GOOD = np.array([[1, 0, 3], [4, 5, 0]])


@pytest.mark.parametrize("counts", [
    GOOD, GOOD.tolist(), GOOD.astype(object), GOOD.astype(np.uint8), GOOD.astype(np.float32),
    np.asfortranarray(GOOD), pd.DataFrame(GOOD), pd.DataFrame(GOOD, dtype="Int64"),
    pd.DataFrame(GOOD).astype({0: float}), pd.DataFrame(GOOD).astype({0: "uint64", 1: "int8"}),
    pd.DataFrame(GOOD).astype(pd.SparseDtype("float64", 0)),
])
def test_every_kind_of_table_gives_the_same_values(counts):
    values = read_counts(counts)
    assert values.dtype == np.float64
    assert_array_equal(values, GOOD)


@pytest.mark.parametrize("container", [np.array, np.ndarray.tolist, pd.DataFrame])
@pytest.mark.parametrize("bad,message", [
    (True, REAL), (np.True_, REAL), ("2", REAL), (None, REAL), (1j, REAL), (pd.NA, REAL),
    (EXACT + 1, PRECISION), (-EXACT - 1, PRECISION), (10**400, PRECISION),
    (np.nan, FINITE), (np.inf, FINITE), (-1, FINITE), (-0.5, FINITE),
])
def test_bad_values_keep_their_message(container, bad, message):
    counts = GOOD.astype(object)
    counts[1, 1] = bad
    with pytest.raises(ValueError, match=message):
        read_counts(container(counts) if container is not np.array else counts)


def test_the_first_bad_value_decides_the_message():
    with pytest.raises(ValueError, match=PRECISION):
        read_counts([[EXACT + 1, "a"]])
    with pytest.raises(ValueError, match=REAL):
        read_counts([["a", EXACT + 1]])


@pytest.mark.parametrize("bad", [np.array([[EXACT + 1, 1]]), np.array([[2**64 - 1]], np.uint64)])
def test_large_integers_are_not_rounded(bad):
    with pytest.raises(ValueError, match=PRECISION):
        read_counts(bad)
    with pytest.raises(ValueError, match=PRECISION):
        read_counts(pd.DataFrame(bad).assign(other=0.5))
    with pytest.raises(ValueError, match=PRECISION):
        read_counts(sparse.csr_matrix(bad))
    assert read_counts(np.array([[2**60, EXACT]]))[0, 0] == 2**60


@pytest.mark.parametrize("bad", [np.array([[True]]), np.array([["1"]]), np.array([[1j]])])
def test_arrays_of_another_type(bad):
    with pytest.raises(ValueError, match=REAL):
        read_counts(bad)


@pytest.mark.parametrize("bad", [[1, 2], [[[1]]], np.empty((0, 3)), pd.DataFrame(index=[1]),
                                 sparse.csr_matrix((0, 3))])
def test_shape(bad):
    with pytest.raises(ValueError, match=SHAPE):
        read_counts(bad)


@pytest.mark.parametrize("bad,message", [(np.nan, FINITE), (-1.0, FINITE), (np.inf, FINITE)])
def test_bad_sparse_values(bad, message):
    with pytest.raises(ValueError, match=message):
        read_counts(sparse.coo_matrix(([bad], ([0], [1])), shape=(2, 3)))
    with pytest.raises(ValueError, match=REAL):
        read_counts(sparse.csr_matrix(GOOD > 0))


@pytest.mark.parametrize("dtype", [int, float])
def test_array_subclasses(dtype):
    counts, genes, design = simulated(60)
    counts = counts.astype(dtype)
    masked = np.ma.masked_array(counts, mask=counts < 3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        warnings.simplefilter("ignore", PendingDeprecationWarning)  # np.matrix
        expected = fit_dtu(counts, genes, design).coefficients
        kept = filter_transcripts(counts, group=design[:, 1])
        assert 0 < kept.sum() < len(kept)
        for same in (np.asmatrix(counts), sparse.csr_matrix(counts).todense(),
                     np.ma.masked_array(counts)):
            assert_array_equal(fit_dtu(same, genes, design).coefficients, expected)
            assert_array_equal(filter_transcripts(same, group=design[:, 1]), kept)
    with pytest.raises(ValueError, match=FINITE):
        fit_dtu(masked, genes, design)
    with pytest.raises(ValueError, match=FINITE):
        filter_transcripts(masked, group=design[:, 1])


def simulated(transcripts=600, samples=8):
    rng = np.random.default_rng(3)
    counts = rng.poisson(rng.gamma(1, 4, (transcripts, 1)), (transcripts, samples))
    genes = np.repeat(np.arange(transcripts // 3), 3)
    order = rng.permutation(transcripts)  # the rows of a gene need not be together
    return counts[order], genes[order], np.column_stack([np.ones(samples), [0, 1] * (samples // 2)])


@pytest.mark.parametrize("kind", [sparse.csr_matrix, sparse.csc_matrix, sparse.coo_matrix,
                                  sparse.csr_array])
def test_sparse_results_are_identical(kind):
    counts, genes, design = simulated()
    assert (counts == 0).any()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        dense, thin = (fit_dtu(c, genes, design) for c in (counts, kind(counts)))
        expected, result = (test_dtu(fit, [0, 1]) for fit in (dense, thin))
    pd.testing.assert_frame_equal(result, expected, check_exact=True)
    assert_array_equal(thin.coefficients, dense.coefficients)
    assert result["empirical_pvalue"].notna().any()


def test_sparse_input_is_not_changed_and_repeated_entries_are_added():
    counts = sparse.coo_matrix(([1, 2, 4], ([0, 0, 1], [0, 0, 1])), shape=(2, 2))
    rows = sparse.csr_matrix((np.array([1, 2, 4]), np.array([0, 0, 1]), np.array([0, 2, 3])))
    assert_array_equal(read_counts(counts).toarray(), [[3, 0], [0, 4]])
    assert_array_equal(read_counts(rows).toarray(), [[3, 0], [0, 4]])
    assert read_counts(rows).nnz == 2
    assert rows.nnz == 3 and rows.dtype.kind == "i"

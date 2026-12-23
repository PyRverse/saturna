"""Samples, transcripts and coefficients are matched by name."""

import numpy as np
import pandas as pd
import pytest

from saturna import fit_dtu, test_dtu
from saturna._labels import matching_order

NAMES = [f"s{i}" for i in range(8)]


@pytest.fixture
def data():
    rng = np.random.default_rng(4)
    transcripts = [f"t{i}" for i in range(12)]
    counts = pd.DataFrame(rng.poisson(50, (12, 8)), index=transcripts, columns=NAMES)
    genes = pd.Series([f"g{i // 2}" for i in range(12)], index=transcripts)
    design = pd.DataFrame({"intercept": 1.0, "treated": np.repeat([0, 1], 4),
                           "age": rng.normal(size=8)}, index=NAMES)
    return counts, genes, design


def results(counts, genes, design):
    return test_dtu(fit_dtu(counts, genes, design), [0, 1, 0], empirical=False)


def test_other_orders_give_identical_numbers(data):
    counts, genes, design = data
    expected = results(counts, genes.to_numpy(), design.to_numpy())
    pd.testing.assert_frame_equal(results(*data), expected, check_exact=True)
    rng = np.random.default_rng(1)
    shuffled = results(counts, genes.iloc[rng.permutation(12)], design.iloc[rng.permutation(8)])
    pd.testing.assert_frame_equal(shuffled, expected, check_exact=True)


def test_contrast_series_is_matched_by_name(data):
    fitted = fit_dtu(*data)
    expected = test_dtu(fitted, [0, 1, 0.5], empirical=False)
    series = pd.Series({"age": 0.5, "intercept": 0, "treated": 1})
    pd.testing.assert_frame_equal(test_dtu(fitted, series, empirical=False), expected)
    for bad in (series.rename({"age": "sex"}), series.iloc[:2], series.set_axis(["age"] * 3),
                series.reset_index(drop=True)):
        with pytest.raises(ValueError, match="Contrast index"):
            test_dtu(fitted, bad)


def test_contrast_series_for_unnamed_coefficients(data):
    counts, genes, design = data
    fitted = fit_dtu(counts, genes, design.to_numpy())
    expected = test_dtu(fitted, [0, 1, 0], empirical=False)
    series = pd.Series([0, 1, 0])
    pd.testing.assert_frame_equal(test_dtu(fitted, series, empirical=False), expected)
    with pytest.raises(ValueError, match="different order.*0, 1, 2"):
        test_dtu(fitted, series.iloc[::-1])


@pytest.mark.parametrize("change,message", [
    (lambda x: x.rename({"s1": "S1"}), r"only in the counts: 's1'; only in the design: 'S1'"),
    (lambda x: x.iloc[:-1], "only in the counts: 's7'"),
    (lambda x: x.rename({"s1": "s2"}), "must be unique; repeated: 's2'"),
    (lambda x: x.rename({"s1": None}), "missing sample labels at positions 1"),
    (lambda x: x.reset_index(drop=True), "may be row numbers"),
    (lambda x: x.set_axis([f"x{i}" for i in range(8)]), "'s4' and 3 more"),
])
def test_wrong_sample_labels_raise(data, change, message):
    counts, genes, design = data
    with pytest.raises(ValueError, match=message):
        fit_dtu(counts, genes, change(design))


def test_wrong_transcript_labels_raise(data):
    counts, genes, design = data
    for bad in (genes.rename({"t1": "x"}), genes.reset_index(drop=True)):
        with pytest.raises(ValueError, match="transcript labels.*differ"):
            fit_dtu(counts, bad, design)
    with pytest.raises(ValueError, match="Count rows.*unique.*'t0'"):
        fit_dtu(counts.rename({"t1": "t0"}), genes, design)
    with pytest.raises(ValueError, match="Count columns.*unique.*'s0'"):
        fit_dtu(counts.rename(columns={"s1": "s0"}), genes, design)


def test_default_labels_are_accepted_only_in_the_same_order(data):
    counts, genes, design = data
    counts, design = counts.set_axis(range(8), axis=1), design.reset_index(drop=True)
    pd.testing.assert_frame_equal(results(counts, genes, design), results(*data))
    for pair in ((counts, design.iloc[::-1]), (counts.iloc[:, ::-1], design)):
        with pytest.raises(ValueError, match="different order.*row numbers"):
            fit_dtu(pair[0], genes, pair[1])


def test_unlabelled_input_is_positional(data):
    counts, genes, design = data
    expected = results(*data)
    actual = results(counts.to_numpy(), genes.iloc[::-1].to_numpy()[::-1], design)
    np.testing.assert_array_equal(actual["pvalue"], expected["pvalue"])


def test_gene_series_is_matched_to_transcript_ids(data):
    counts, genes, design = data
    array, ids = counts.to_numpy(), counts.index
    expected = results(*data)
    shuffled = fit_dtu(array, genes.iloc[::-1], design, transcript_ids=ids)
    pd.testing.assert_frame_equal(test_dtu(shuffled, [0, 1, 0], empirical=False), expected)
    # Two columns of one table: its row numbers are not names of transcripts.
    for table in (genes.reset_index(), genes.reset_index().set_axis(range(3, 15))):
        columns = fit_dtu(array, table[0], design, transcript_ids=table["index"])
        assert columns.gene_ids == shuffled.gene_ids
    with pytest.raises(ValueError, match="differ; only in transcript_ids: 't1'"):
        fit_dtu(array, genes.rename({"t1": "x"}), design, transcript_ids=ids)


def test_matching_order_of_numbers_and_tuples():
    assert matching_order([103, 101, 102], [101, 102, 103], "a", "b", "sample") == [1, 2, 0]
    pairs = [("x", 1), ("x", 2)]
    assert matching_order(pairs[::-1], pairs, "a", "b", "sample") == [1, 0]
    with pytest.raises(ValueError, match="missing"):
        matching_order([("x", None), ("x", 1)], pairs, "a", "b", "sample")
    with pytest.raises(ValueError, match="differ"):
        matching_order(["101", "102"], [101, 102], "a", "b", "sample")

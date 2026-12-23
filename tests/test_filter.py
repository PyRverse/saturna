"""filter_transcripts against edgeR's filterByExpr, and its input checks.

The limit, identical decisions, was fixed in reference/filter/README.md first.
"""

import hashlib
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_array_equal
from scipy import sparse

from saturna import _filter, filter_transcripts, fit_dtu

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "reference/filter"
CASES = json.loads((HERE / "inputs/cases.json").read_text())
KEEP = json.loads((HERE / "outputs/keep.json").read_text())
SETTINGS = {"min.count": "min_count", "min.total.count": "min_total_count",
            "large.n": "large_n", "min.prop": "min_prop"}


def read(path):
    return pd.read_csv(path, index_col=0)


def load(case):
    if case["table"] != "pasilla":
        counts = read(HERE / f"inputs/{case['table']}.csv")
        design = np.array(case["design"]).T if "design" in case else None
        return counts, case.get("group"), design
    counts = read(ROOT / "benchmarks/pasilla/inputs/counts.csv")
    info = read(ROOT / "benchmarks/pasilla/inputs/design.csv")
    return (counts.drop(columns=["gene_id", "analysis_set"]),
            info["knockdown"] if "group" in case else None, info if "design" in case else None)


def test_manifest():
    manifest = json.loads((HERE / "manifest.json").read_text())
    for name, digest in manifest["sha256"].items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    assert manifest["runtime"]["packages"]["edgeR"] == "4.10.7"


@pytest.mark.parametrize("case", CASES, ids=lambda case: case["name"])
def test_same_transcripts_as_edger(case):
    counts, group, design = load(case)
    options = {"group": group, "design": design, "library_sizes": case.get("lib.size"),
               **{SETTINGS[name]: value for name, value in case["settings"].items()}}
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "No group or design")
        keep = filter_transcripts(counts, **options)
        options = {name: getattr(value, "to_numpy", lambda value=value: value)()
                   for name, value in options.items()}
        thin = filter_transcripts(sparse.csr_matrix(counts.to_numpy()), **options)
    assert list(np.flatnonzero(keep) + 1) == KEEP[case["name"]]
    assert_array_equal(thin, keep)


@pytest.fixture
def counts():
    return read(HERE / "inputs/whole.csv")


def test_result_selects_rows(counts):
    keep = filter_transcripts(counts, group=["a", "b"] * 6)
    assert keep.index.equals(counts.index) and keep.dtype == bool
    assert len(counts[keep]) == keep.sum()
    assert_array_equal(filter_transcripts(counts.to_numpy(), group=["a", "b"] * 6), keep)


def test_a_group_of_labels_a_formula_and_a_matrix_agree(counts):
    pytest.importorskip("formulaic")
    samples = pd.DataFrame({"group": ["a"] * 4 + ["b"] * 8}, index=counts.columns)
    expected = filter_transcripts(counts, group=samples["group"])
    shuffled = samples.iloc[::-1]
    assert_array_equal(filter_transcripts(counts, group=shuffled["group"]), expected)
    assert_array_equal(filter_transcripts(counts, design="~ group", samples=shuffled), expected)
    design = pd.get_dummies(samples["group"]).astype(float)
    assert_array_equal(filter_transcripts(counts, design=design.iloc[::-1]), expected)


def test_library_sizes_are_matched_by_name(counts):
    sizes = pd.Series(np.geomspace(1e4, 1e6, 12), index=counts.columns)
    options = {"group": ["a", "b"] * 6}
    expected = filter_transcripts(counts, library_sizes=sizes.to_numpy(), **options)
    assert_array_equal(filter_transcripts(counts, library_sizes=sizes[::-1], **options), expected)
    swapped = filter_transcripts(counts, library_sizes=sizes.to_numpy()[::-1], **options)
    assert (swapped != expected).any()


def test_rounding_in_the_leverage_does_not_ask_for_another_sample(monkeypatch):
    counts = np.array([[20] * 3 + [0] * 3, [20] * 2 + [0] * 4, [20] * 6])
    design = np.repeat(np.eye(2), 3, axis=0)
    for largest in (1 / 3, 1 / (3 + 1e-12)):
        monkeypatch.setattr(_filter, "_largest_leverage", lambda design, value=largest: value)
        keep = filter_transcripts(counts, design=design, library_sizes=[1000] * 6)
        assert list(keep) == [True, False, True]


def test_repeated_sparse_entries_count_together():
    # 6 + 6 reads reach the limit of 10 only as a sum.
    data, columns = [6, 6] * 4, np.repeat(np.arange(4), 2)
    counts = sparse.coo_matrix((data, ([0] * 8, columns)), shape=(1, 4))
    options = {"group": ["a", "a", "b", "b"], "library_sizes": [1000] * 4}
    for table in (counts, counts.toarray(),
                  sparse.csr_matrix((data, columns, [0, 8]), shape=(1, 4))):
        assert list(filter_transcripts(table, **options)) == [True]


def test_no_limits_keep_everything(counts):
    for table in (counts, sparse.csr_matrix(counts)):
        assert filter_transcripts(table, group=["a", "b"] * 6, min_count=0,
                                  min_total_count=0).all()


def test_no_group_warns(counts):
    with pytest.warns(UserWarning, match="all samples count as one group"):
        filter_transcripts(counts)


@pytest.mark.parametrize("options,message", [
    ({"group": ["a"] * 12, "design": np.ones((12, 1))}, "not both"),
    ({"group": ["a"] * 11}, "one nonmissing label per sample"),
    ({"group": ["a"] * 11 + [None]}, "one nonmissing label per sample"),
    ({"group": pd.Series(["a"] * 12, index=[f"x{i}" for i in range(12)])}, "sample labels"),
    ({"design": np.ones((11, 1))}, "sample-by-coefficient"),
    ({"design": "~ group"}, "samples is needed"),
    ({"group": ["a"] * 12, "samples": pd.DataFrame()}, "samples is needed"),
    ({"group": ["a"] * 12, "min_count": -1}, "min_count"),
    ({"group": ["a"] * 12, "library_sizes": [1.0]}, "library_sizes"),
    ({"group": ["a"] * 12, "library_sizes": [0] + [1] * 11}, "must be positive"),
])
def test_bad_input(counts, options, message):
    with pytest.raises(ValueError, match=message):
        filter_transcripts(counts, **options)


def test_sample_without_reads(counts):
    counts["s3"] = 0
    with pytest.raises(ValueError, match=r"positions \[2\]"):
        filter_transcripts(counts, group=["a", "b"] * 6)


def test_genes_left_with_one_transcript_get_a_status():
    rng = np.random.default_rng(0)
    counts = pd.DataFrame(rng.poisson(50, (6, 8)), index=list("abcdef"))
    counts.loc["b"] = 0
    genes = pd.Series(["g1", "g1", "g2", "g2", "g3", "g3"], index=counts.index)
    group = np.repeat([0, 1], 4)
    keep = filter_transcripts(counts, group=group)
    assert list(keep) == [True, False, True, True, True, True]
    with pytest.warns(UserWarning, match="1 single_transcript"):
        fit = fit_dtu(counts[keep], genes[keep], np.column_stack([np.ones(8), group]))
    assert list(fit.status) == ["single_transcript"] + ["ok"] * 4

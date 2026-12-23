"""Several contrasts per call, and contrasts written as text."""

import warnings

import numpy as np
import pandas as pd
import pytest

from saturna import EmpiricalNullError, _api, dtu, fit_dtu, test_dtu
from saturna._contrasts import read_contrasts

NAMES = ("(Intercept)", "groupB", "groupC", "groupB:batchx", "log(age + 1)", "x.1", "`a b`c")


@pytest.fixture(scope="module")
def data():
    rng = np.random.default_rng(8)
    counts = rng.poisson(60, (600, 9)) * rng.integers(1, 4, (600, 9))
    group = np.repeat(["A", "B", "C"], 3)
    design = pd.DataFrame({f"group{g}": (group == g).astype(float) for g in "ABC"})
    return counts, np.repeat(np.arange(300), 2), design


@pytest.fixture(scope="module")
def fitted(data):
    return fit_dtu(*data)


def test_every_form_equals_single_tests(fitted):
    vectors = {"BvA": [-1, 1, 0], "mean": [-1, 0.5, 0.5], "CvB": [0, -1, 1]}
    texts = {"BvA": "groupB - groupA", "mean": "(groupB + groupC)/2 - groupA",
             "CvB": "groupC - groupB"}
    expected = {name: test_dtu(fitted, vector) for name, vector in vectors.items()}
    names = list(fitted.coefficient_names)
    forms = [vectors, texts, pd.DataFrame(vectors, index=names),
             pd.DataFrame(vectors, index=names).iloc[[2, 0, 1]],
             {"BvA": pd.Series({"groupB": 1, "groupA": -1, "groupC": 0}),
              "mean": np.array(vectors["mean"]), "CvB": texts["CvB"]}]
    for form in forms:
        results = test_dtu(fitted, form)
        assert list(results) == list(vectors)
        for name, result in results.items():
            pd.testing.assert_frame_equal(result, expected[name], check_exact=True)
            assert result.attrs == expected[name].attrs
    listed = test_dtu(fitted, list(texts.values()))
    assert list(listed) == list(texts.values())
    pd.testing.assert_frame_equal(test_dtu(fitted, texts["mean"]), expected["mean"])


def test_one_contrast_in_a_dict_gives_a_dict(data):
    result = dtu(*data, {"BvA": "groupB - groupA"})
    assert list(result) == ["BvA"]
    pd.testing.assert_frame_equal(result["BvA"], dtu(*data, [-1, 1, 0]))


def test_empirical_failure_stays_in_its_contrast(fitted, monkeypatch):
    contrasts = {"BvA": [-1, 1, 0], "CvA": [-1, 0, 1], "CvB": [0, -1, 1]}
    expected = test_dtu(fitted, contrasts)
    estimate, calls = _api.estimate_empirical_null, []

    def failing(*arguments):
        calls.append(None)
        if len(calls) == 2:
            raise EmpiricalNullError("no central values")
        return estimate(*arguments)

    monkeypatch.setattr(_api, "estimate_empirical_null", failing)
    with pytest.warns(UserWarning, match="Contrast 'CvA': Empirical correction failed") as caught:
        results = test_dtu(fitted, contrasts)
    assert len(caught) == 1
    assert caught[0].filename == __file__
    for name in ("BvA", "CvB"):
        pd.testing.assert_frame_equal(results[name], expected[name])
    regular = list(results["CvA"].columns[:7])
    pd.testing.assert_frame_equal(results["CvA"][regular], expected["CvA"][regular])
    assert results["CvA"][["empirical_pvalue", "empirical_fdr"]].isna().all(axis=None)
    assert results["CvA"].attrs["empirical_null"]["reason"] == "no central values"
    calls.clear()
    with pytest.raises(EmpiricalNullError, match="Contrast 'CvA': no central values"):
        test_dtu(fitted, contrasts, empirical=True)


def test_contrast_that_cannot_be_estimated_stays_in_its_contrast(data):
    counts, genes, design = data
    counts = counts.copy()
    counts[:2, 6:] = 0  # the first gene has no reads in group C
    with pytest.warns(UserWarning, match="partially_estimable"):
        fit = fit_dtu(counts, genes, design)
    with pytest.warns(UserWarning, match="Contrast 'CvA': The contrast is not estimable for 2"):
        results = test_dtu(fit, {"BvA": [-1, 1, 0], "CvA": [-1, 0, 1]}, empirical=False)
    assert results["BvA"]["pvalue"].notna().all()
    assert results["CvA"]["pvalue"].isna().sum() == 2


@pytest.mark.parametrize("text,weights", [
    ("groupB", {"groupB": 1}),
    ("(Intercept)", {"(Intercept)": 1}),
    ("groupB:batchx", {"groupB:batchx": 1}),
    ("groupB + `groupB:batchx`/2 - `(Intercept)`",
     {"groupB": 1, "groupB:batchx": 0.5, "(Intercept)": -1}),
    ("-(groupB - 2*groupC)*3", {"groupB": -3, "groupC": 6}),
    ("+x.1 * 1e-1 - .5*`log(age + 1)`", {"x.1": 0.1, "log(age + 1)": -0.5}),
    ("groupB - ```a b``c`", {"groupB": 1, "`a b`c": -1}),
    ("groupB*(3 - 1)\n", {"groupB": 2}),
])
def test_text(text, weights):
    expected = [weights.get(name, 0) for name in NAMES]
    np.testing.assert_array_equal(read_contrasts(text, NAMES), expected)


@pytest.mark.parametrize("text,message", [
    ("groupD - groupB", "'groupD' is not a coefficient"),
    ("groupB - (Intercept)", "'Intercept' is not a coefficient.*backticks"),
    ("groupB:batchx - groupB", "backticks"),
    ("groupB groupC", "backticks"),
    ("groupB -", "backticks"),
    ("", "complete"),
    ("groupB * groupC", "multiplied"),
    ("1 / groupB", "divisor"),
    ("groupB / 0", "zero"),
    ("groupB + 1", "number cannot be added"),
    ("2 - 1", "names no coefficient"),
    ("groupB - groupB", "all-zero"),
    ("groupB ** 2", "not supported"),
    ("groupB // 2", "not supported"),
    ("groupB, groupC", "not supported"),
    ("__import__(groupB)", "not supported"),
    ("groupB.__class__", "not a coefficient"),
    ("[groupB for groupB in x]", "Cannot read"),
    ("groupB if groupB else groupC", "complete"),
    ("lambda: groupB", "complete"),
    ("'groupB'", "Cannot read"),
    ("groupB * 1e999", "too large"),
    ("groupB * 1" + "0" * 400, "too large"),
    ("(" * 5000 + "groupB" + ")" * 5000, "complete|not supported|recursion"),
    ("-" * 3000 + "groupB", "complete|recursion"),
])
def test_text_that_is_rejected(text, message):
    with pytest.raises(ValueError, match=message):
        read_contrasts(text, NAMES)


@pytest.mark.parametrize("contrast,message", [
    ({}, "No contrasts"),
    (pd.DataFrame(index=["groupA", "groupB", "groupC"]), "No contrasts"),
    ({"a": [0, 0, 0]}, "Contrast 'a': An all-zero"),
    ({"a": [1, -1]}, "Contrast 'a': contrast must be a finite vector"),
    ({"groupA": -1, "groupB": 1}, "pandas Series for the weights of one contrast"),
    ({1: [1, -1, 0], "1": [1, 0, -1]}, "repeated: '1'"),
    (["groupA", "groupA"], "repeated: 'groupA'"),
    (["groupA", "groupD"], "Contrast 'groupD': 'groupD' is not"),
    ([[1, -1, 0], [1, 0, -1]], "finite vector"),
    (pd.DataFrame({"a": [1, -1, 0]}), "Contrast index.*row numbers"),
    (pd.DataFrame([[1, 1], [-1, 0], [0, -1]], index=["groupA", "groupB", "groupC"],
                  columns=["a", "a"]), "repeated: 'a'"),
])
def test_invalid_sets_of_contrasts(fitted, contrast, message):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(ValueError, match=message):
            test_dtu(fitted, contrast)

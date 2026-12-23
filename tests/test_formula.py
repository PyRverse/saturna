"""Formulas with a sample table, reference levels and the missing-intercept warning."""

import sys
import warnings

import numpy as np
import pandas as pd
import pytest

from saturna import dtu, fit_dtu, test_dtu
from saturna._design import _number, model_matrix

SAMPLES = [f"s{i}" for i in range(12)]


@pytest.fixture
def samples():
    return pd.DataFrame({"group": ["A", "B", "C"] * 4, "batch": ["x"] * 6 + ["y"] * 6,
                         "age": np.arange(30.0, 42), "treated": [True, False] * 6}, index=SAMPLES)


@pytest.fixture
def counts():
    values = np.random.default_rng(2).poisson(80, (20, 12))
    return pd.DataFrame(values, index=[f"t{i}" for i in range(20)], columns=SAMPLES)


GENES = [f"g{i // 2}" for i in range(20)]


def test_missing_extra_has_a_clear_message(counts, samples, monkeypatch):
    monkeypatch.setitem(sys.modules, "formulaic", None)
    with pytest.raises(ImportError, match=r"saturna\[formula\]"):
        fit_dtu(counts, GENES, "~ group", samples=samples)
    fit_dtu(counts, GENES, np.ones((12, 1)))


def test_formula_needs_a_table(counts, samples):
    with pytest.raises(ValueError, match="needs samples"):
        fit_dtu(counts, GENES, "~ group")
    with pytest.raises(ValueError, match="needs samples"):
        fit_dtu(counts, GENES, "~ group", samples=samples.to_dict("list"))
    with pytest.raises(ValueError, match="only used with a formula"):
        fit_dtu(counts, GENES, np.ones((12, 1)), samples=samples)


class TestWithFormulaic:
    @pytest.fixture(autouse=True)
    def formulaic(self):
        pytest.importorskip("formulaic")

    def test_samples_are_matched_by_name(self, counts, samples):
        expected = dtu(counts, GENES, "~ group + age", "groupB", samples=samples, empirical=False)
        shuffled = samples.iloc[np.random.default_rng(1).permutation(12)]
        actual = dtu(counts, GENES, "~ group + age", "groupB", samples=shuffled, empirical=False)
        pd.testing.assert_frame_equal(actual, expected, check_exact=True)
        with pytest.raises(ValueError, match="sample table and the counts differ"):
            fit_dtu(counts, GENES, "~ group", samples=samples.reset_index(drop=True))
        with pytest.raises(ValueError, match="11 rows for 12 count columns"):
            fit_dtu(counts.to_numpy(), GENES, "~ group", samples=samples.iloc[:11])

    def test_reference_levels_are_reported(self, counts, samples):
        def levels(formula, table=samples):
            fitted = fit_dtu(counts, GENES, formula, samples=table)
            assert fitted.formula == formula
            result = test_dtu(fitted, np.eye(len(fitted.coefficient_names))[-1], empirical=False)
            assert result.attrs["reference_levels"] == fitted.reference_levels
            return fitted.reference_levels

        assert levels("~ group + batch") == {"group": "A", "batch": "x"}
        assert levels("~ 0 + group + batch") == {"group": None, "batch": "x"}
        assert levels("~ 0 + group:batch") == {"group": None, "batch": None}
        assert levels("~ treated + age") == {"treated": "FALSE"}
        assert levels("~ age") == {}
        chosen = samples.assign(group=pd.Categorical(samples["group"], ["C", "A", "B"]))
        assert levels("~ group", chosen) == {"group": "C"}
        plain = fit_dtu(counts, GENES, np.ones((12, 1)))
        assert plain.formula is None and plain.reference_levels is None

    @pytest.mark.parametrize("ordered", [False, True])
    def test_category_order_is_kept(self, samples, ordered):
        samples["group"] = pd.Categorical(samples["group"], ["B", "C", "A"], ordered=ordered)
        matrix = model_matrix("~ group", samples).matrix
        assert list(matrix.columns) == ["(Intercept)", "groupC", "groupA"]
        assert (matrix["groupA"] == (samples["group"] == "A")).all()

    def test_text_that_r_may_sort_differently(self, samples):
        samples["state"] = ["Tumor", "normal"] * 6
        design = model_matrix("~ state", samples)
        assert design.reference_levels == {"state": "Tumor"}
        assert "R may use 'normal'" in design.notes[0]
        assert not model_matrix("~ 0 + state", samples).notes
        samples["state"] = pd.Categorical(samples["state"], ["normal", "Tumor"])
        design = model_matrix("~ state", samples)
        assert design.reference_levels == {"state": "normal"} and not design.notes

    @pytest.mark.parametrize("levels,other", [
        (("+/+", "-/-"), "-/-"), (("<40", "40-60", ">60"), "<40"), (("KO1", "KO_1"), "KO_1"),
        (("+dox", "-dox"), "-dox"), (("\u00e9lev\u00e9", "normal"), "\u00e9lev\u00e9"),
        (("WT", "wt"), "wt"),
        (("WT", "WT-KO"), None), (("10-20", "100+"), None), (("day 1", "day 10"), None),
        (("elan", "\u00e9lan"), None), (("A_1", "A_2"), None),
    ])
    def test_reference_that_depends_on_the_language(self, samples, levels, other):
        # The first level in R 4.6.1 with LC_ALL=en_US.UTF-8; None if it is the same.
        samples["state"] = np.resize(levels, 12)
        design = model_matrix("~ state", samples)
        assert design.reference_levels == {"state": min(levels)}
        assert len(design.notes) == (other is not None)
        if other is not None:
            assert f"R may use {other!r}" in design.notes[0]

    def test_factor_removes_unused_categories(self, samples):
        samples["group"] = pd.Categorical(samples["group"], ["Z", "A", "B", "C"])
        design = model_matrix("~ factor(group)", samples)
        assert design.reference_levels == {"factor(group)": "A"} and not design.notes
        assert list(design.matrix) == ["(Intercept)", "factor(group)B", "factor(group)C"]

    @pytest.mark.parametrize("formula", [
        "~ (group - 1)", "~ (0 + group)", "~ group*(batch + 0)", "~ (0 + group)*batch",
        "~ group:(batch + 1)", "~ group:batch - 1:batch", "~ 0*group + batch", "~ group/1",
        "~ ((group + 1))", "~ (group - 1) + 1",
    ])
    def test_intercept_inside_a_term_is_rejected(self, samples, formula):
        # R would apply it to the whole formula.
        with pytest.raises(ValueError, match="outside brackets"):
            model_matrix(formula, samples)

    @pytest.mark.parametrize("formula,intercept", [
        ("~ group - 1", False), ("~ + 0 + group", False), ("~ group + 1 - 1", False),
        ("~ 1 - 1 + group", False), ("~ group - 0", True), ("~ group - 1 + 1", True),
        ("~ 0 + 1 + group", True), ("~ (group + batch)^2 - 1", False),
    ])
    def test_intercept_as_its_own_term(self, samples, formula, intercept):
        # Checked against model.matrix in R 4.6.1.
        assert ("(Intercept)" in model_matrix(formula, samples).matrix) == intercept

    def test_unused_categories(self, counts, samples):
        samples["group"] = pd.Categorical(samples["group"], ["A", "Z", "B", "C"])
        with pytest.warns(UserWarning) as caught:
            fitted = fit_dtu(counts, GENES, "~ group", samples=samples)
        assert "'group' has categories without samples: 'Z'" in str(caught[0].message)
        assert fitted.dropped_coefficients == ("groupZ",)

    @pytest.mark.parametrize("value,column", [(np.nan, "age"), (None, "batch"),
                                              (pd.NA, "treated")])
    def test_missing_covariates_raise(self, counts, samples, value, column):
        samples[column] = samples[column].astype(object)
        samples.loc["s3", column] = value
        with pytest.raises(ValueError, match=f"'{column}' is missing for samples 's3'"):
            fit_dtu(counts, GENES, f"~ group + {column}", samples=samples)
        fit_dtu(counts, GENES, "~ group", samples=samples)

    @pytest.mark.parametrize("dtype", ["string", "category", "Int64", "Float64", "boolean"])
    def test_pandas_types(self, samples, dtype):
        values = {"string": ["u", "v"], "category": ["u", "v"]}.get(dtype, [0, 1]) * 6
        samples["v"] = pd.Series(values, index=SAMPLES).astype(dtype)
        name = {"string": "vv", "category": "vv", "boolean": "vTRUE"}.get(dtype, "v")
        matrix = model_matrix("~ v", samples).matrix
        assert list(matrix.columns) == ["(Intercept)", name]
        assert list(matrix[name]) == [0, 1] * 6

    @pytest.mark.parametrize("formula,message", [
        ("group", "must have the form"),
        ("y ~ group", "must have the form"),
        ("~", "empty"),
        ("~ 0", "no terms"),
        ("~ group +", "cannot be read"),
        ("~ (group", "cannot be read"),
        ("~ .", "Cannot read|not a column|cannot be read"),
        ("~ group %in% batch", "Cannot read"),
        ("~ group | batch", "Cannot read"),
        ("~ 'group'", "Cannot read"),
        ("~ {age}", "Cannot read"),
        ("~ sex", "'sex' is not a column.*'group', 'batch'"),
        ("~ 2:age", "cannot be read|number inside a term"),
        ("~ log(group)", "'group' is not numeric"),
        ("~ log(age - 30)", "not finite for samples 's0'"),
        ("~ log(2)", "no variable"),
        ("~ C(group)", "not supported"),
        ("~ offset(age)", "not supported"),
        ("~ factor(group, batch)", "one column"),
        ("~ factor(age + 1)", "one column"),
        ("~ log(age, 2)", "not supported"),
        ("~ log(age)(age)", "cannot be read"),
        ("~ I(poly(age, 2))", "not supported"),
        ("~ poly(age, 0)", "positive whole degree"),
        ("~ poly(age, 12)", "more distinct"),
        ("~ poly(treated, 2)", "not numeric"),
        ("~ I(__import__(age))", "not supported"),
        ("~ I(age.__class__)", "not a column"),
        ("~ I(2^2^2^2^2^2^2 * age)", "cannot be computed|not finite"),
    ])
    def test_formulas_that_are_rejected(self, samples, formula, message):
        with pytest.raises(ValueError, match=message):
            model_matrix(formula, samples)

    def test_columns_that_are_rejected(self, samples):
        samples["one"] = "a"
        with pytest.raises(ValueError, match="only one category"):
            model_matrix("~ one", samples)
        samples["mixed"] = ["a", 1] * 6
        with pytest.raises(ValueError, match="convert the column"):
            model_matrix("~ mixed", samples)
        samples["same"] = pd.Categorical([1, "1"] * 6)
        with pytest.raises(ValueError, match="different categories with the same text"):
            model_matrix("~ same", samples)
        samples["day"] = pd.date_range("2026-01-01", periods=12)
        with pytest.raises(ValueError, match="convert the column"):
            model_matrix("~ day", samples)
        samples["big"] = np.inf
        with pytest.raises(ValueError, match="infinite"):
            model_matrix("~ big", samples)
        twice = pd.concat([samples[["age"]], samples[["age"]]], axis=1)
        with pytest.raises(ValueError, match="several columns"):
            model_matrix("~ age", twice)

    def test_forgotten_intercept(self, counts, samples):
        with pytest.warns(UserWarning, match="no intercept.*Remove '0 \\+'"):
            fit_dtu(counts, GENES, "~ 0 + age", samples=samples)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for formula in ("~ 0 + group", "~ 0 + group:batch", "~ 0 + age + group", "~ age"):
                fit_dtu(counts, GENES, formula, samples=samples)


def test_forgotten_intercept_in_a_matrix(counts):
    group = np.repeat([0.0, 1.0], 6)
    with pytest.warns(UserWarning, match="no intercept.*Add a column of ones") as caught:
        fit_dtu(counts, GENES, group[:, None])
    assert caught[0].filename == __file__
    depth = np.linspace(2e7, 6e7, 12)
    quiet = [np.column_stack([np.ones(12), group]), np.column_stack([1 - group, group]),
             np.column_stack([1 - group, group, depth]), np.column_stack([depth, 1e-9 * (
                 np.ones(12))]), np.column_stack([group - 1, group])]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for design in quiet:
            fit_dtu(counts, GENES, design)


@pytest.mark.parametrize("value,text", [
    (2.0, "2"), (0.5, "0.5"), (1e5, "1e+05"), (123456.0, "123456"), (1e-4, "1e-04"),
    (0.00012, "0.00012"), (1e15, "1e+15"), (0.1 + 0.2, "0.3"), (-2.5, "-2.5"),
    (1200000.0, "1200000"),
])
def test_numbers_are_written_as_in_r(value, text):
    assert _number(value) == text

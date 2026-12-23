"""Archived reports of the vignette and null studies, and the scripts behind them."""

import json
import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports/validated"
null = runpy.run_path(str(ROOT / "benchmarks/null/run.py"))


def test_null_summary_follows_from_the_archived_data_sets():
    report = json.loads((REPORTS / "null-2026-12-23.json").read_text())
    table = pd.read_csv(REPORTS / "null-2026-12-23.csv.gz")
    assert len(table) == 3000 and table.notna().all(axis=None)
    assert report["comparison_with_satuRn"]["passed"]

    def check(actual, expected):
        if isinstance(expected, dict):
            assert actual.keys() == expected.keys()
            for key in expected:
                check(actual[key], expected[key])
        elif isinstance(expected, (float, list)):
            np.testing.assert_allclose(actual, expected, rtol=1e-4)
        else:
            assert actual == expected

    for actual, expected in zip(null["summarise"](table), report["summary"], strict=True):
        check(actual, expected)


def test_simulated_groups_do_not_differ_and_can_be_analysed():
    counts, genes, group = null["simulate"]("ordinary", 3, 10**6)
    assert counts.shape[1] == len(group) == 6 and genes.nunique() == 500
    assert genes.value_counts().between(2, 5).all()
    row = null["describe"](null["analyse"](counts, genes, group))
    assert row["tested"] > 1000 and 0 < row["regular_below_0.05"] < 0.2


def test_comparison_detects_a_changed_call():
    ours = null["analyse"](*null["simulate"]("ordinary", 3, 10**6))
    ours = ours[ours["pvalue"].notna()]
    theirs = pd.DataFrame({"pval": ours["pvalue"], "regular_FDR": ours["fdr"],
                           "empirical_pval": ours["empirical_pvalue"],
                           "empirical_FDR": ours["empirical_fdr"]})
    fitted = ours.attrs["empirical_null"]
    checks, _, _ = null["compare_one"](ours, theirs, fitted)
    assert all(checks.values())
    first = theirs.index[0]
    theirs.loc[first, ["pval", "regular_FDR"]] = 0.0
    checks, calls, _ = null["compare_one"](ours, theirs, {**fitted, "scale": 2.0})
    assert not (checks["regular p-values"] or checks["calls"] or checks["empirical null"])
    assert calls["regular"]["only_in_satuRn"] == [first]


@pytest.mark.parametrize("name", ["vignette", "filter"])
def test_archived_comparisons_passed(name):
    report = json.loads((REPORTS / f"{name}-2026-12-23.json").read_text())
    assert report["passed"]
    if name == "vignette":
        assert all(report["criteria"].values()) and len(report["criteria"]) == 7
    else:
        assert not any(call["different"] for data in report["data"]
                       for call in data["kept"].values())

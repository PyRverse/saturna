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


def test_bioconductor_3_24_report():
    report = json.loads((REPORTS / "bioc-3.24-2026-12-23.json").read_text())
    assert report["passed"] and all(report["criteria"]["B Saturna against 3.24"].values())
    assert report["reference"]["packages"]["satuRn"] == "1.22.0"
    assert not any(row["outside_limit"] or row["calls_changed"]
                   for row in report["r_against_r"].values())
    default = report["gse172421_default_mode"]
    assert len(default["refitted"]) == 2
    assert len(default["only_in_saturna"]) == default["saturna"] - default["both"]
    assert len(default["only_in_satuRn"]) == default["satuRn"] - default["both"]


def test_stagewise_report():
    report = json.loads((REPORTS / "stagewise-2026-12-23.json").read_text())
    assert report["passed"] and len(report["same_pvalues"]) == 20
    found = report["whole_analysis"]["heart, empirical, 0.05"]
    assert found["genes"]["saturna"] == found["genes"]["stageR"] == 144


def test_null_study_on_real_samples():
    report = json.loads((REPORTS / "null-gtex-2026-12-23.json").read_text())
    table = pd.read_csv(REPORTS / "null-gtex-2026-12-23.csv")
    assert table.groupby("per_group").size().to_dict() == {5: 200, 10: 200}
    for row in report["summary"]:
        part = table[table["per_group"] == row["per_group"]]
        for kind in ("regular", "empirical"):
            assert row[kind]["data_sets_with_a_call"] == (part[f"{kind}_calls"] > 0).sum()
            assert row[kind]["share_of_pvalues_below"]["0.05"]["mean"] == pytest.approx(
                part[f"{kind}_below_0.05"].mean())
    # Samples are drawn without replacement, and no sample ID is kept.
    study = runpy.run_path(str(ROOT / "benchmarks/null-gtex/run.py"))
    counts = pd.DataFrame(np.arange(250.0)[None], columns=[f"id{i}" for i in range(250)])
    data, group = study["draw"](counts, 5, 0)
    assert data.iloc[0].nunique() == 10 and list(data) == [f"s{i}" for i in range(1, 11)]
    assert group.tolist() == ["a"] * 5 + ["b"] * 5

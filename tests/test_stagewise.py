"""Two-stage testing, compared with stageR and DEXSeq (limits in reference/stagewise)."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose

from saturna import stage_wise_test

HERE = Path(__file__).resolve().parents[1] / "reference/stagewise"
RUNTIME = json.loads((HERE / "outputs/runtime.json").read_text())
LIMITS = {"rtol": 1e-10, "atol": 1e-11}


def table(pvalues, genes):
    return pd.DataFrame({"gene_id": list(genes), "pvalue": pvalues},
                        index=[f"t{i}" for i in range(len(pvalues))])


def test_manifest():
    manifest = json.loads((HERE / "manifest.json").read_text())
    names = {path.relative_to(HERE).as_posix() for path in HERE.glob("*puts/*")}
    assert names < set(manifest["sha256"])
    for name, digest in manifest["sha256"].items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    assert manifest["runtime"]["packages"]["stageR"] == "1.33.0"
    assert manifest["runtime"]["packages"]["DEXSeq"] == "1.60.0"


@pytest.mark.parametrize("alpha", [0.01, 0.05, 0.2])
@pytest.mark.parametrize("name", ["mixed", "ties", "pairs", "nothing", "missing"])
def test_same_as_stager(name, alpha):
    data = pd.read_csv(HERE / f"inputs/{name}.csv", index_col=0)
    reference = pd.read_csv(HERE / f"outputs/{name}.csv", index_col=0)
    result = stage_wise_test(data, alpha, pvalues="regular")
    assert list(result.index) == list(data.index) == list(reference.index)
    lost = data["pvalue"].isna()
    genes = result["gene_fdr"].where(~lost)
    expected = reference[f"gene_{alpha}"].where(~lost)
    assert_allclose(genes, expected, **LIMITS)
    # Only tested transcripts are given to stageR, which then cannot know the gene's size.
    whole = ~data["gene_id"].isin(data["gene_id"][lost])
    transcripts = reference[f"transcript_{alpha}"]
    assert_allclose(result["transcript_pvalue_adjusted"][whole], transcripts[whole], **LIMITS)
    assert ((result["transcript_significant"] == (transcripts <= alpha)) | ~whole).all()
    pd.testing.assert_series_equal(result["pvalue"], data["pvalue"])
    summary, level = result.attrs["stage_wise"], RUNTIME["runs"][f"{name}_{alpha}"]["level"]
    assert summary["second_stage_level"] == pytest.approx(level)
    assert (name == "nothing") == (summary["genes_significant"] == 0)
    called = result["gene_id"][result["gene_significant"]]
    assert summary["genes_significant"] == called.nunique()
    assert summary["transcripts_significant"] == result["transcript_significant"].sum()
    if name != "missing":
        assert summary["transcripts_significant"] == (transcripts <= alpha).sum()


def test_empirical_values_and_005_are_the_default():
    data = pd.read_csv(HERE / "inputs/mixed.csv", index_col=0)
    expected = stage_wise_test(data, 0.05, pvalues="regular")
    # The regular column must not be used, so it holds something else here.
    result = stage_wise_test(data.assign(empirical_pvalue=data["pvalue"], pvalue=0.5))
    assert result.attrs["stage_wise"] == {**expected.attrs["stage_wise"], "pvalues": "empirical"}
    pd.testing.assert_frame_equal(result.rename(columns={"empirical_pvalue": "pvalue"}), expected,
                                  check_exact=True)


def test_joined_contrasts_are_rejected():
    first = table([0.001, 0.02, 0.3, 0.4], "aabb").rename_axis("transcript_id")
    tables = {"x": first, "y": first.assign(pvalue=[0.5, 0.6, 0.7, 0.8])}
    for joined in (pd.concat(tables.values()), pd.concat(tables)):
        with pytest.raises(ValueError, match="'t0' is in the table more than once.*separately"):
            stage_wise_test(joined, pvalues="regular")
    # Another level beside unique transcripts is accepted.
    more = first.set_index("gene_id", append=True, drop=False).rename_axis(["transcript_id", None])
    assert stage_wise_test(more, pvalues="regular").index.equals(more.index)


def test_two_transcripts_pass_together():
    result = stage_wise_test(table([1e-8, 0.9, 0.5, 0.6], "aabb"), pvalues="regular")
    assert result["gene_significant"].tolist() == [True, True, False, False]
    assert result["transcript_pvalue_adjusted"][:2].tolist() == [0, 0]
    assert result["transcript_pvalue_adjusted"][2:].isna().all()
    assert result["transcript_significant"].tolist() == [True, True, False, False]


def test_steps_by_hand():
    # Four transcripts: factors 2, 2, 2 and 1, then no decrease, then one of two genes passed.
    result = stage_wise_test(table([0.001, 0.004, 0.02, 0.03, 0.8, 0.9], "aaaabb"),
                             pvalues="regular")
    assert_allclose(result["transcript_pvalue_adjusted"][:4], 2 * np.array([.002, .008, .04, .04]))


def test_untested_transcripts_count_towards_the_size_of_their_gene():
    # One of three transcripts has no result. Two are tested and only one can be unchanged.
    data = table([1e-6, np.nan, 0.02, np.nan, np.nan], "aaabb")
    result = stage_wise_test(data, pvalues="regular")
    assert result.attrs["stage_wise"]["genes_tested"] == 1
    assert_allclose(result["transcript_pvalue_adjusted"], [1e-6, np.nan, 0.02, np.nan, np.nan])
    assert result["gene_fdr"].isna().tolist() == [False, True, False, True, True]
    assert not result["gene_significant"].iloc[[1, 3, 4]].any()


def test_order_and_labels_are_kept():
    data = pd.read_csv(HERE / "inputs/mixed.csv", index_col=0)
    data["status"] = "ok"
    first = stage_wise_test(data, pvalues="regular")
    turned = stage_wise_test(data[::-1], pvalues="regular")
    pd.testing.assert_frame_equal(first, turned[::-1])
    assert list(first)[-1] == "status"
    assert "stage_wise" not in data.attrs


def test_bad_input():
    good = table([0.1, 0.2, 0.3, 0.4], "aabb")
    with pytest.raises(TypeError, match="several contrasts"):
        stage_wise_test({"x": good})
    with pytest.raises(ValueError, match="'empirical' or 'regular'"):
        stage_wise_test(good, pvalues="pvalue")
    for alpha in (0, 1, True, np.nan):
        with pytest.raises(ValueError, match="alpha"):
            stage_wise_test(good, alpha, pvalues="regular")
    with pytest.raises(ValueError, match="no column 'empirical_pvalue'"):
        stage_wise_test(good)
    with pytest.raises(ValueError, match="use pvalues='regular'"):
        stage_wise_test(good.assign(empirical_pvalue=np.nan))
    with pytest.raises(ValueError, match="Gene 'b' has one transcript"):
        stage_wise_test(good[:3], pvalues="regular")
    with pytest.raises(ValueError, match="between zero and one"):
        stage_wise_test(good.assign(pvalue=[0.1, 0.2, 0.3, 1.4]), pvalues="regular")
    with pytest.raises(ValueError, match="gene_id must not be missing"):
        stage_wise_test(good.assign(gene_id=["a", "a", None, "b"]), pvalues="regular")

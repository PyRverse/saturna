"""The plotted numbers, not the pixels."""

import os
import subprocess
import sys
import warnings

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose
from scipy.special import expit
from scipy.stats import norm

from saturna import fit_dtu, plot_dtu, plot_empirical_null, test_dtu

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.fixture(scope="module")
def study():
    rng = np.random.default_rng(5)
    labels = np.repeat(["treated", "control", "other"], [12, 4, 4])
    counts = rng.poisson(rng.gamma(4, 10, (600, 1)), (600, 20))
    counts[0, labels == "control"] *= 3
    counts[:3, 2] = 0  # no reads for the first gene in one treated sample
    counts[3:6, labels == "other"] = 0
    counts = pd.DataFrame(counts, index=[f"t{i}" for i in range(600)],
                          columns=[f"s{i}" for i in range(20)])
    genes = np.repeat([f"g{i}" for i in range(200)], 3)
    group = pd.Series(labels, index=counts.columns)
    design = pd.get_dummies(group).astype(float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        fit = fit_dtu(counts, genes, design)
        result = test_dtu(fit, "control - treated")
    return counts, fit, result, group


def points(ax, label):
    found = [c for c in ax.collections if c.get_label() == label]
    return [np.ma.getdata(c.get_offsets()) for c in found]


def test_usage_and_fitted_mean(study):
    counts, fit, result, group = study
    figure = plot_dtu(counts, fit, result, group, transcripts="t0",
                      summary=["fitted", "median", "mean"])
    (ax,) = figure.axes
    total = counts.iloc[:3].sum()
    usage = (counts.loc["t0"] / total).dropna()
    # Categories are drawn in sorted order.
    assert [t.get_text() for t in ax.get_xticklabels()] == ["control", "other", "treated"]
    for x, (name, samples, fitted, median, mean) in enumerate(zip(
        ["control", "other", "treated"], points(ax, "samples"), points(ax, "fitted mean"),
        points(ax, "median"), points(ax, "mean"), strict=True,
    )):
        expected = usage[group[usage.index] == name]
        assert len(expected) == {"control": 4, "other": 4, "treated": 11}[name]
        assert_allclose(samples[:, 1], expected)
        assert np.all(np.abs(samples[:, 0] - x) < 0.5)
        assert_allclose(median, [[x, expected.median()]])
        assert_allclose(mean[0, 1], expected.mean())
        # The model has one coefficient per group, so its mean has a closed form.
        rows = expected.index
        assert_allclose(fitted[0, 1], (counts.loc["t0", rows] + 1).sum() / (total[rows] + 2).sum())
        assert_allclose(fitted[0, 1],
                        expit(fit.coefficients[0, fit.coefficient_names.index(name)]))
    sizes = np.concatenate([c.get_sizes() for c in ax.collections if c.get_label() == "samples"])
    reads = np.concatenate([total[usage.index][group[usage.index] == name]
                            for name in ["control", "other", "treated"]])
    assert_allclose(sizes, 12 + 90 * reads / reads.max())
    assert "t0\ng0\nempirical FDR = " in ax.get_title(loc="left")


def test_samples_in_another_order(study):
    counts, fit, result, group = study
    order = np.random.default_rng(1).permutation(20)
    options = {"transcripts": ["t0", "t9"], "summary": ["fitted", "median"]}
    expected = plot_dtu(counts, fit, result, group, **options)
    moved = counts.iloc[:, order]
    # A Series of groups is matched by name; plain labels are in the order of the counts.
    for labels in (group, group.to_numpy()[order]):
        figure = plot_dtu(moved, fit, result, labels, **options)
        for ax, reference in zip(figure.axes, expected.axes, strict=True):
            for name in ("fitted mean", "median"):
                assert_allclose(points(ax, name), points(reference, name))
            for ours, theirs in zip(points(ax, "samples"), points(reference, "samples"),
                                    strict=True):
                assert_allclose(np.sort(ours[:, 1]), np.sort(theirs[:, 1]))
    with pytest.raises(ValueError, match="sample labels of the fit and the counts differ"):
        plot_dtu(counts.rename(columns={"s0": "x"}), fit, result, group.to_numpy())


def test_groups_with_the_same_text_are_refused(study):
    counts, fit, result, _ = study
    labels = np.array([1, "1", 2, 2] * 5, dtype=object)
    with pytest.raises(ValueError, match="distinct names"):
        plot_dtu(counts, fit, result, labels)
    ax = plot_dtu(counts, fit, result, labels, transcripts="t0", levels=[1, 2]).axes[0]
    assert [len(p) for p in points(ax, "samples")] == [5, 9]  # one sample has no reads


@pytest.mark.parametrize("count", [1, 2, 3, 4, 5, 7, 11, 40])
def test_no_sample_lies_under_the_summary_marks(study, count):
    counts, fit, result, _ = study
    labels = np.repeat(["a", "b"], [count, 40 - count]) if count < 40 else np.full(40, "a")
    design = np.ones((40, 1))
    wide = np.tile(counts.to_numpy()[:, 3:13], 4)
    fit = fit_dtu(wide, np.repeat(np.arange(200), 3), design)
    result = test_dtu(fit, [1], empirical=False)
    for summary, free in ((["fitted", "median"], 0.13), (["fitted", "mean"], 0.22)):
        ax = plot_dtu(wide, fit, result, labels, transcripts="0", summary=summary).axes[0]
        x = points(ax, "samples")[0][:, 0]
        assert len(set(x)) == count
        assert np.all((np.abs(x) > free) & (np.abs(x) < 0.46))


def test_violins_only_for_large_groups(study):
    counts, fit, result, group = study
    ax = plot_dtu(counts, fit, result, group, transcripts="t9").axes[0]
    bodies = [c for c in ax.collections if type(c).__name__ in
              ("PolyCollection", "FillBetweenPolyCollection")]
    assert len(bodies) == 1  # treated, with 12 samples


def test_group_without_reads_has_no_points(study):
    counts, fit, result, group = study
    ax = plot_dtu(counts, fit, result, group, transcripts="t3").axes[0]
    assert [len(p) for p in points(ax, "samples")] == [4, 0, 12]
    assert np.isnan(points(ax, "fitted mean")[1][0, 1])
    assert [t.get_text() for t in ax.texts] == ["no reads"]


def test_default_choice_is_the_smallest_empirical_pvalues(study):
    counts, fit, result, group = study
    figure = plot_dtu(counts, fit, result.sort_values("estimate"), group, top=4)
    drawn = [ax.get_title(loc="left").split("\n")[0] for ax in figure.axes]
    assert drawn == list(result["empirical_pvalue"].nsmallest(4).index)
    regular = test_dtu(fit, "control - treated", empirical=False)
    ax = plot_dtu(counts, fit, regular, group, top=1).axes[0]
    assert ax.get_title(loc="left").startswith(regular["pvalue"].idxmin())
    assert "\nFDR = " in ax.get_title(loc="left")


def test_genes_levels_and_given_axes(study):
    counts, fit, result, group = study
    figure, axes = plt.subplots(1, 3)
    returned = plot_dtu(counts, fit, result, group.iloc[::-1], genes="g2",
                        levels=["treated", "control"], axes=axes)
    assert returned is figure
    assert [ax.get_title(loc="left").split("\n")[0] for ax in axes] == ["t6", "t7", "t8"]
    assert [t.get_text() for t in axes[0].get_xticklabels()] == ["treated", "control"]
    assert_allclose(points(axes[0], "samples")[0][:, 1],
                    (counts.loc["t6"] / counts.iloc[6:9].sum())[group == "treated"])


def test_sparse_counts_and_covariates(study):
    from scipy import sparse

    counts, _, _, group = study
    design = np.column_stack([np.ones(20), group == "treated", np.arange(20.0)])
    genes = np.repeat(np.arange(200), 3)
    thin = sparse.csr_matrix(counts)
    fit = fit_dtu(thin, genes, design)
    result = test_dtu(fit, [0, 1, 0], empirical=False)
    ax = plot_dtu(thin, fit, result, group.to_numpy(), transcripts="9").axes[0]
    row = design[(group == "control").to_numpy()].mean(axis=0)
    assert_allclose(points(ax, "fitted mean")[0][0, 1], expit(fit.coefficients[9] @ row))


def test_untested_transcript_shows_its_status(study):
    counts, _, _, group = study
    genes = np.repeat(np.arange(200), 3).astype(str)
    genes[0] = "alone"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        fit = fit_dtu(counts, genes, pd.get_dummies(group).astype(float))
        result = test_dtu(fit, "control - treated")
    ax = plot_dtu(counts, fit, result, group, transcripts="t0").axes[0]
    assert "not tested: single_transcript" in ax.get_title(loc="left")


@pytest.mark.parametrize("options,message", [
    ({"transcripts": ["t0", "nope"]}, "Unknown transcripts: 'nope'"),
    ({"genes": "nope"}, "Unknown genes"), ({"transcripts": []}, "No transcripts"),
    ({"top": 0}, "top must be"), ({"summary": "mode"}, "summary can have"),
    ({"levels": ["nope"]}, "Unknown levels"),
    ({"top": 2, "axes": []}, "2 transcripts need as many axes, not 0"),
])
def test_bad_choices(study, options, message):
    with pytest.raises(ValueError, match=message):
        plot_dtu(*study, **options)


def test_counts_must_be_those_of_the_fit(study):
    counts, fit, result, group = study
    with pytest.raises(ValueError, match="same order"):
        plot_dtu(counts.iloc[::-1], fit, result, group)
    with pytest.raises(ValueError, match="given to fit_dtu"):
        plot_dtu(counts.to_numpy()[:, :5], fit, result, group.to_numpy()[:5])
    with pytest.raises(ValueError, match="one nonmissing label"):
        plot_dtu(counts, fit, result, ["a"] * 3)
    with pytest.raises(TypeError, match="choose one"):
        plot_dtu(counts, fit, {"a": result}, group)


def test_empirical_null_curves(study):
    result = study[2]
    ax = plot_empirical_null(result)
    curves = {line.get_label().split(":")[0]: line.get_xydata() for line in ax.lines}
    x, y = curves["standard normal"].T
    assert_allclose(y, norm.pdf(x))
    null = result.attrs["empirical_null"]
    x, y = curves["fitted null"].T
    ratio = y / norm.pdf(x, null["location"], null["scale"])
    z = np.sign(result["statistic"]) * norm.ppf(result["pvalue"] / 2)
    bars = ax.patches
    heights = np.array([bar.get_height() for bar in bars])
    edges = np.append([bar.get_x() for bar in bars], bars[-1].get_x() + bars[-1].get_width())
    assert_allclose(heights, np.histogram(z.dropna(), edges, density=True)[0], atol=0.02)
    assert_allclose(np.sum(heights * np.diff(edges)), 1)
    # The curve is scaled to have as many transcripts in the central window as the data.
    z = z[np.abs(z) < 10]
    width = 4.3 * np.exp(-0.26 * np.log10(len(z)))
    reach = null["location"] + null["scale"] * width * np.array([-1, 1])
    central = np.mean((z >= reach[0]) & (z <= reach[1]))
    expected = central / np.diff(norm.cdf(reach, null["location"], null["scale"]))[0]
    assert_allclose(ratio, min(1, expected))


def test_corrected_z_scores_are_drawn_with_the_true_standard_normal(study):
    _, given = plt.subplots()
    ax = plot_empirical_null(study[2], adjusted=True, bins=30, ax=given)
    assert ax is given and len(ax.patches) == 30
    (line,) = ax.lines
    x, y = line.get_xydata().T
    assert_allclose(y, norm.pdf(x))
    result = study[2].dropna(subset="empirical_pvalue")
    corrected = np.sign(result["statistic"]) * norm.ppf(result["pvalue"] / 2)
    null = study[2].attrs["empirical_null"]
    corrected = (corrected - null["location"]) / null["scale"]
    assert_allclose(2 * norm.sf(np.abs(corrected)), result["empirical_pvalue"])
    heights, edges = np.histogram(corrected, 30, density=True)
    assert_allclose([bar.get_height() for bar in ax.patches], heights)
    assert_allclose([bar.get_x() for bar in ax.patches], edges[:-1])


def test_no_empirical_null_to_draw(study, tmp_path):
    fit, result = study[1], study[2]
    with pytest.raises(ValueError, match="explicitly disabled"):
        plot_empirical_null(test_dtu(fit, "control", empirical=False))
    result.to_csv(tmp_path / "result.csv")
    with pytest.raises(ValueError, match="no fitted null"):
        plot_empirical_null(pd.read_csv(tmp_path / "result.csv", index_col=0))
    with pytest.raises(ValueError, match="complete table"):
        plot_empirical_null(result.iloc[:100])


def test_matplotlib_is_only_needed_for_plots(study, monkeypatch):
    code = "import sys, saturna; assert 'matplotlib' not in sys.modules"
    subprocess.run([sys.executable, "-c", code], check=True,
                   env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
    monkeypatch.setitem(sys.modules, "matplotlib.pyplot", None)
    monkeypatch.delattr(matplotlib, "pyplot", raising=False)
    with pytest.raises(ImportError, match=r"saturna\[plot\]"):
        plot_empirical_null(study[2])
    with pytest.raises(ImportError, match=r"saturna\[plot\]"):
        plot_dtu(*study)

# SPDX-License-Identifier: GPL-3.0-or-later
# plot_dtu does the job of satuRn's plotDTU (Artistic-2.0); see NOTICE.md.
"""Figures of transcript usage and of the empirical null. They need matplotlib."""

from __future__ import annotations

import re
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike, NDArray
from scipy.special import expit
from scipy.stats import norm

from ._api import DTUFit, _contrast_values
from ._counts import Counts, dense_rows, read_counts
from ._empirical import usable_z_values, window_width
from ._labels import listed, match_rows, matching_order

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

# Colours of Okabe and Ito, which stay distinct with the common forms of colour blindness.
# Each kind of mark also has its own shape.
BLUE, VERMILLION, BLACK, GREY = "#0072B2", "#D55E00", "#000000", "#595959"
SUMMARY = {
    "fitted": ("fitted mean", {"marker": "D", "s": 60, "color": VERMILLION, "edgecolor": "white"}),
    "mean": ("mean", {"marker": "^", "s": 60, "color": BLACK, "edgecolor": "white"}),
    "median": ("median", {"marker": "_", "s": 420, "color": BLACK, "linewidth": 2}),
}
VIOLIN_FROM = 10  # samples per group; a density of fewer points would mislead
LONGEST = 32  # characters of a title line
LABEL = 13  # characters of a line of a group label


def _pyplot():
    try:
        import matplotlib.pyplot as plt
    except ImportError as error:
        raise ImportError("Plots need matplotlib, which is not installed. Install it with "
                          "python -m pip install 'saturna[plot]'") from error
    return plt


def _short(text: str) -> str:
    if len(text) <= LONGEST:
        return text
    half = (LONGEST - 1) // 2
    return f"{text[:half]}\N{HORIZONTAL ELLIPSIS}{text[-half:]}"


def _wrap(text: str) -> str:
    """Break a group label into short lines, after punctuation if possible."""
    lines = [""]
    for part in re.findall(r"[^\W_]+[\W_]*|[\W_]+", text):
        while len(part) > LABEL:
            lines.append(part[:LABEL])
            part = part[LABEL:]
        if len(lines[-1]) + len(part.rstrip()) > LABEL:
            lines.append("")
        lines[-1] += part
    return "\n".join(line.strip() for line in lines if line.strip())


def _choose(fitted: DTUFit, result: pd.DataFrame, transcripts, genes, top) -> list[str]:
    """Transcripts to draw: the requested ones, or those with the smallest p-values."""
    if transcripts is None and genes is None:
        if not isinstance(top, (int, np.integer)) or isinstance(top, bool) or top < 1:
            raise ValueError("top must be a positive integer")
        column = "empirical_pvalue" if result["empirical_pvalue"].notna().any() else "pvalue"
        ranked = result[column].dropna().sort_values(kind="stable")
        if ranked.empty:
            raise ValueError("No transcript has a p-value; name the transcripts to draw")
        return list(ranked.index[:top])
    chosen: dict[str, None] = {}
    for given, known, kind in ((transcripts, fitted.transcript_ids, "transcripts"),
                               (genes, fitted.gene_ids, "genes")):
        if given is None:
            continue
        wanted = [given] if isinstance(given, str) else [str(item) for item in given]
        absent = sorted(set(wanted) - set(known))
        if absent:
            raise ValueError(f"Unknown {kind}: {listed(absent)}")
        for item in wanted:
            chosen.update(dict.fromkeys(
                [item] if kind == "transcripts" else
                [t for t, g in zip(fitted.transcript_ids, fitted.gene_ids, strict=True)
                 if g == item]))
    if not chosen:
        raise ValueError("No transcripts or genes were given")
    unknown = [item for item in chosen if item not in result.index]
    if unknown:
        raise ValueError(f"The result has no row for {listed(unknown)}")
    return list(chosen)


def _group_samples(group, levels, columns, samples: int) -> dict[str, NDArray[np.int64]]:
    """Positions of the samples in each group, in drawing order."""
    if isinstance(group, pd.Series) and columns is not None:
        group = match_rows(group, columns, "group", "the counts", "sample")
    labels = pd.Categorical(group)
    if len(labels) != samples or (labels.codes < 0).any():
        raise ValueError("group must have one nonmissing label per sample")
    known = list(labels.remove_unused_categories().categories)
    levels = known if levels is None else list(levels)
    absent = [level for level in levels if level not in known]
    if absent or not levels:
        raise ValueError(f"Unknown levels: {listed(absent)}; group has {listed(known)}")
    if len(set(map(str, levels))) != len(levels):
        raise ValueError("The groups to draw must have distinct names when converted to strings")
    return {str(level): np.flatnonzero(np.asarray(labels == level)) for level in levels}


def _beside_the_centre(count: int, gap: float) -> NDArray[np.float64]:
    """Horizontal shifts of the samples of a group.

    The middle, up to gap on both sides, stays free for the summary marks. Beyond it the
    shifts are evenly spaced and then shuffled, so that points rarely hide each other.
    """
    half = (count + 1) // 2
    side = gap + np.linspace(0, min(0.22, 0.08 * (half - 1)), half)
    return np.random.default_rng(0).permutation(np.concatenate([-side, side])[:count])


def _title(row: pd.Series, transcript: str, gene: str) -> str:
    if pd.notna(row["empirical_fdr"]):
        note = f"empirical FDR = {row['empirical_fdr']:.3g}"
    elif pd.notna(row["fdr"]):
        note = f"FDR = {row['fdr']:.3g}"
    else:
        note = f"not tested: {row['status']}"
    return f"{_short(transcript)}\n{_short(gene)}\n{note}"


def _draw(ax, usage, total, groups, means, summary) -> None:
    """Draw one transcript. means has the fitted usage of each group."""
    counted = total > 0
    used = np.concatenate(list(groups.values()))
    largest = float(total[used].max())
    side_by_side = {"fitted", "mean"} <= set(summary)
    gap = 0.23 if side_by_side else 0.14
    for x, (samples, mean) in enumerate(zip(groups.values(), means, strict=True)):
        seen = samples[counted[samples]]
        values = usage[seen]
        if len(seen) >= VIOLIN_FROM and np.ptp(values) > 0:
            for body in ax.violinplot(values, [x], widths=0.8, showextrema=False)["bodies"]:
                body.set(facecolor=BLUE, alpha=0.15, zorder=1)
        ax.scatter(x + _beside_the_centre(len(seen), gap), values,
                   s=12 + 90 * total[seen] / max(largest, 1), color=BLUE,
                   alpha=0.7, edgecolor="white", linewidth=0.5, zorder=2, label="samples")
        if not len(seen):
            ax.text(x, 0.5, "no reads", ha="center", va="center", fontsize=8, color=GREY)
        numbers = {"fitted": mean,
                   "mean": values.mean() if len(seen) else np.nan,
                   "median": np.median(values) if len(seen) else np.nan}
        for name in summary:
            label, style = SUMMARY[name]
            offset = {"fitted": -0.09, "mean": 0.09}.get(name, 0) if side_by_side else 0
            ax.scatter([x + offset], [numbers[name]], label=label,
                       zorder=4 if name == "fitted" else 3, **style)
    names = [_wrap(name) for name in groups]
    small = max(len(line) for name in names for line in name.split("\n")) > 10
    ax.set_xticks(range(len(names)), names, fontsize=8 if small else 10)
    ax.set(xlim=(-0.6, len(names) - 0.4), ylim=(-0.05, 1.05), ylabel="Share of the gene's reads")
    ax.set_xlabel(f"largest point: {largest:,.0f} reads in the gene", fontsize=8, color=GREY)
    ax.spines[["top", "right"]].set_visible(False)


def plot_dtu(
    counts: Counts, fitted: DTUFit, result: pd.DataFrame, group: ArrayLike | pd.Series, *,
    transcripts: str | Sequence[str] | None = None, genes: str | Sequence[str] | None = None,
    top: int = 6, levels: Sequence | None = None,
    summary: str | Sequence[str] = ("fitted", "median"),
    axes: Axes | Sequence[Axes] | None = None,
) -> Figure:
    """Draw the usage of transcripts in each group and return the matplotlib Figure.

    counts is the table that was fitted and result one table of test_dtu. The samples of a
    DataFrame are matched to those of the fit by name. group has a label per sample; levels
    chooses the groups to draw and their order. Each panel shows one transcript: the
    requested transcripts, all transcripts of the requested genes, or else the top ones with
    the smallest empirical p-values (regular ones if there are none).

    A point is a sample: its height is the transcript's share of the gene's reads, and its
    area grows with those reads. Samples without reads for the gene are left out. Groups of
    at least 10 samples also get a violin.

    summary can have "fitted", "median" and "mean". "fitted" is the usage the model
    predicts for the average design row of the group. The model adds one read to the
    transcript and one to the rest of its gene, so with few reads it is closer to one half
    than the samples are. It is not drawn if the gene's samples do not identify it.

    axes gives existing Axes to draw on, one per transcript. Otherwise a figure is made
    with pyplot; it is returned and never shown.
    """
    if not isinstance(fitted, DTUFit):
        raise TypeError("fitted must be the result of fit_dtu")
    if not isinstance(result, pd.DataFrame) or "empirical_fdr" not in result:
        raise TypeError("result must be one table returned by test_dtu; if there are several "
                        "contrasts, choose one of them")
    summary = [summary] if isinstance(summary, str) else list(summary)
    if not set(summary) <= set(SUMMARY):
        raise ValueError(f"summary can have {', '.join(SUMMARY)}")
    values = read_counts(counts)
    columns = None
    if isinstance(counts, pd.DataFrame):
        columns = counts.columns
        if tuple(map(str, counts.index)) != fitted.transcript_ids:
            raise ValueError("counts must have the transcripts of the fit in the same order")
    if values.shape != (len(fitted.transcript_ids), len(fitted.design)):
        raise ValueError("counts must be the table that was given to fit_dtu")
    design = fitted.design
    if columns is not None and fitted.sample_ids is not None:
        order = matching_order(fitted.sample_ids, columns, "the fit", "the counts", "sample")
        design = design if order is None else design[order]
    groups = _group_samples(group, levels, columns, values.shape[1])
    chosen = _choose(fitted, result, transcripts, genes, top)

    plt = _pyplot()
    if axes is None:
        wide = max(3.2, 0.7 + 0.95 * len(groups))  # inches
        across = min(len(chosen), max(1, int(10 // wide)))
        down = -(-len(chosen) // across)
        figure, grid = plt.subplots(down, across, squeeze=False, layout="constrained",
                                    figsize=(max(wide * across, 4), 3.7 * down + 0.3))
        panels = list(grid.flat)
        for spare in panels[len(chosen):]:
            spare.remove()
    else:
        panels = list(np.ravel(np.asarray(axes, dtype=object)))
        if len(panels) != len(chosen):
            raise ValueError(f"{len(chosen)} transcripts need as many axes, not {len(panels)}")
        figure = panels[0].figure

    means = []
    for samples in groups.values():
        # The fitted usage of the group's average design row, where the data identify it.
        row = design[samples].mean(axis=0)
        estimates, _, estimable = _contrast_values(fitted, row)
        means.append(np.where(estimable, expit(estimates), np.nan))
    position = {name: row for row, name in enumerate(fitted.transcript_ids)}
    gene_ids = np.asarray(fitted.gene_ids, dtype=object)
    for ax, transcript in zip(panels, chosen, strict=False):
        row = position[transcript]
        total = dense_rows(values, np.flatnonzero(gene_ids == gene_ids[row])).sum(axis=0)
        with np.errstate(invalid="ignore"):
            usage = dense_rows(values, np.array([row]))[0] / total
        _draw(ax, usage, total, groups, [mean[row] for mean in means], summary)
        ax.set_title(_title(result.loc[transcript], transcript, gene_ids[row]),
                     fontsize=8.5, loc="left")
    if summary:
        marks = dict(zip(*panels[0].get_legend_handles_labels()[::-1], strict=True))
        handles = [marks[SUMMARY[name][0]] for name in summary]
        place = ({"loc": "outside lower center"} if axes is None else {"loc": "best"})
        (figure if axes is None else panels[0]).legend(
            handles=handles, ncols=len(handles), fontsize=9, frameon=False, markerscale=0.8,
            **place)
    return figure


def plot_empirical_null(
    result: pd.DataFrame, *, adjusted: bool = False, bins: int | str | ArrayLike = "auto",
    ax: Axes | None = None,
) -> Axes:
    """Draw the z-scores of one contrast with the fitted empirical null; return the Axes.

    The null is a normal curve that should follow the middle of the histogram. It is drawn
    with the share of transcripts that it accounts for, and the standard normal is shown for
    comparison. With adjusted=True the z-scores are corrected with the fitted null first, and
    their middle should follow the standard normal.

    The z-scores have satuRn's sign: they are negative where the estimate is positive. Those
    beyond 10 take no part in the fit and are left out. result must be a complete table of
    test_dtu; the fitted null is in its attrs, which are lost if the table is saved as text.
    bins is passed to numpy.histogram_bin_edges.
    """
    null = getattr(result, "attrs", {}).get("empirical_null", {})
    if "scale" not in null:
        reason = null.get("reason", "the table has no fitted null in attrs['empirical_null']")
        raise ValueError(f"There is no empirical null to draw: {reason}")
    z = usable_z_values(result["pvalue"].to_numpy(), result["statistic"].to_numpy())
    if len(z) != null["observations"]:
        raise ValueError(f"The null was fitted to {null['observations']} z-scores and this table "
                         f"has {len(z)}; use the complete table from test_dtu")
    location, scale = null["location"], null["scale"]
    if adjusted:
        z = (z - location) / scale
    plt = _pyplot()
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 4), layout="constrained")
    ax.hist(z, np.histogram_bin_edges(z, bins), density=True, color="#BFD9EA",
            edgecolor="white", linewidth=0.3, label="transcripts")
    reach = max(4.0, float(np.max(np.abs(z))) + 0.2)
    x = np.linspace(-reach, reach, 801)
    if adjusted:
        ax.plot(x, norm.pdf(x), color=BLACK, linewidth=1.5, linestyle="--",
                label="standard normal")
    else:
        width = window_width(len(z))
        middle = np.mean(np.abs(z - location) <= width * scale)
        share = min(1.0, float(middle / (2 * norm.cdf(width) - 1)))
        ax.plot(x, norm.pdf(x), color=BLACK, linewidth=1.5, linestyle="--",
                label="standard normal")
        ax.plot(x, share * norm.pdf(x, location, scale), color=VERMILLION, linewidth=2,
                label=f"fitted null: centre {location:.2f}, width {scale:.2f}")
    ax.set(xlim=(-reach, reach), ylabel="density",
           xlabel=f"{'corrected ' if adjusted else ''}z-score "
                  "(negative where the estimate is positive)")
    ax.xaxis.get_major_locator().set_params(integer=True)
    ax.set_ylim(top=ax.get_ylim()[1] * 1.25)  # room for the legend
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    return ax

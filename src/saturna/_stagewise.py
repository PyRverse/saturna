# SPDX-License-Identifier: GPL-3.0-or-later
"""Two-stage testing: genes first, then the transcripts of the genes that passed.

Written from Van den Berge et al. (2017, Genome Biology 18:151), Shaffer (1986) and, for the
gene-level values, Anders et al. (2012, Genome Research 22:2008). See docs/provenance.md.
"""

from typing import Literal

import numpy as np
import pandas as pd
from numpy.typing import NDArray

COLUMNS = {"empirical": "empirical_pvalue", "regular": "pvalue"}


def _gene_qvalues(smallest: NDArray, tested: NDArray) -> NDArray:
    """Expected share of false genes if every gene with a smaller or equal minimum is called.

    A gene without differences has a smallest p-value of at most t with probability
    1 - (1 - t)^n if its n tests are independent. The sum over all genes is the expected
    number of false ones.
    """
    limits, position, ties = np.unique(smallest, return_inverse=True, return_counts=True)
    expected = np.zeros(limits.size)
    with np.errstate(divide="ignore"):
        log_keep = np.log1p(-limits)
    for size, genes in zip(*np.unique(tested, return_counts=True), strict=True):
        expected -= genes * np.expm1(size * log_keep)
    return np.minimum(1, expected / np.cumsum(ties))[position]


def _confirm(pvalues: NDArray, codes: NDArray, tested: NDArray, size: NDArray) -> NDArray:
    """Adjusted p-values within each gene that passed the first stage.

    In such a gene at least two transcripts have changed, because shares add up to one. Of
    its size transcripts, at most size - 2 are therefore unchanged. After k rejections that
    number is also at most the number of tests left.
    """
    order = np.lexsort((pvalues, codes))
    first = np.concatenate([[0], np.cumsum(tested)[:-1]])
    gene = codes[order]
    left = tested[gene] - (np.arange(order.size) - first[gene])
    steps = pvalues[order] * np.minimum(left, size[gene] - 2)
    adjusted = np.empty(order.size)
    # Adjusted values must not decrease within a gene.
    adjusted[order] = pd.Series(steps).groupby(gene).cummax()
    return adjusted


def stage_wise_test(
    result: pd.DataFrame, alpha: float = 0.05, *,
    pvalues: Literal["empirical", "regular"] = "empirical",
) -> pd.DataFrame:
    """Find genes with changed usage, then the transcripts responsible, as stageR does.

    result is one complete table from test_dtu, for one contrast. The first stage gives
    every gene a false discovery rate from its smallest p-value. The second looks only at
    genes with at most alpha and adjusts the p-values of their transcripts with the
    Holm-Shaffer procedure for transcript usage. Then alpha limits the expected share of
    genes, among those found, with a false call at either stage, if the p-values are right
    and the first stage's assumption of independent tests within a gene is acceptable.

    pvalues chooses the p-values of both stages. "empirical" needs the empirical
    correction, "regular" uses the uncorrected ones.

    The table has one row per transcript in the order of result: gene_id, the p-value used,
    gene_fdr, gene_significant, transcript_pvalue_adjusted, transcript_significant and
    status. transcript_pvalue_adjusted can be compared with this alpha only, and is missing
    in genes that did not pass. In a gene with two transcripts that passed it is zero for
    both, because one cannot change without the other. Transcripts without a p-value are
    left out of both stages. attrs["stage_wise"] has the numbers of genes and the settings.
    """
    if not isinstance(result, pd.DataFrame):
        raise TypeError("result must be one table from test_dtu; for several contrasts, "
                        "test each table separately")
    if pvalues not in COLUMNS:
        raise ValueError("pvalues must be 'empirical' or 'regular'")
    if isinstance(alpha, bool) or not np.isscalar(alpha) or not 0 < alpha < 1:
        raise ValueError("alpha must be a number between zero and one")
    column = COLUMNS[pvalues]
    absent = [name for name in ("gene_id", column) if name not in result]
    if absent:
        raise ValueError(f"result has no column {absent[0]!r}")
    labels = result.index
    if "transcript_id" in labels.names:  # pd.concat of a dict adds a level for the contrast
        labels = labels.get_level_values("transcript_id")
    if labels.has_duplicates:
        raise ValueError(f"Transcript {labels[labels.duplicated()][0]!r} is in the table more than "
                         "once. For several contrasts, test each table separately")
    if result["gene_id"].isna().any():
        raise ValueError("gene_id must not be missing")
    values = result[column].to_numpy(dtype=float, na_value=np.nan)
    rows = np.flatnonzero(~np.isnan(values))
    if not rows.size:
        advice = (" The empirical correction was not applied; use pvalues='regular' to work "
                  "without it" if pvalues == "empirical" else "")
        raise ValueError(f"No transcript has a value in {column}.{advice}")
    if values[rows].min() < 0 or values[rows].max() > 1:
        raise ValueError(f"{column} must be between zero and one")
    every, names = pd.factorize(result["gene_id"])
    size = np.bincount(every)
    codes, genes = pd.factorize(every[rows])
    size = size[genes]
    if size.min() < 2:
        raise ValueError(f"Gene {names[genes[size.argmin()]]!r} has one transcript in the table. "
                         "Pass the complete table from test_dtu, not a selection of rows")
    tested = np.bincount(codes)
    smallest = np.full(genes.size, np.inf)
    np.minimum.at(smallest, codes, values[rows])
    gene_fdr = _gene_qvalues(smallest, tested)
    passed = gene_fdr <= alpha
    # The second stage works at the level alpha x passed / tested genes. Dividing the
    # adjusted p-values by that share instead lets them be compared with alpha.
    share = passed.mean()
    adjusted = np.full(rows.size, np.nan)
    inside = passed[codes]
    if passed.any():
        own = _confirm(values[rows], codes, tested, size)[inside]
        adjusted[inside] = np.minimum(1, own / share)

    def spread(numbers):
        full = np.full(len(result), np.nan)
        full[rows] = numbers
        return full

    table = pd.DataFrame({
        "gene_id": result["gene_id"], column: values,
        "gene_fdr": spread(gene_fdr[codes]),
        "transcript_pvalue_adjusted": spread(adjusted),
    }, index=result.index)
    table.insert(3, "gene_significant", table["gene_fdr"] <= alpha)
    table["transcript_significant"] = table["transcript_pvalue_adjusted"] <= alpha
    if "status" in result:
        table["status"] = result["status"]
    table.attrs = {"stage_wise": {
        "alpha": float(alpha), "pvalues": pvalues, "genes_tested": int(genes.size),
        "genes_significant": int(passed.sum()),
        "transcripts_significant": int(table["transcript_significant"].sum()),
        "second_stage_level": float(alpha * share)}}
    return table


stage_wise_test.__test__ = False

# Coming from satuRn

Saturna follows satuRn 1.20.0 (Bioconductor 3.23). The main comparisons were repeated with
1.22.0 (Bioconductor 3.24) and [came out the same](acceptance.md#which-r-versions). Formulas,
text contrasts, the filter, plots, `stage_wise_test` and the `status` column need version
0.2.0rc1, which is not yet released.

The table covers everything in satuRn's NAMESPACE. "Different" means the same job with
another interface, "partial" means that only some uses are covered.

| satuRn | Saturna | State |
| --- | --- | --- |
| `fitDTU` | `fit_dtu(counts, gene_ids, formula, samples=table)` | Partial: no delayed matrices, SummarizedExperiment or parallel option |
| `testDTU` | `test_dtu(fit, contrasts)` | Different; the diagnostic plots are drawn by `plot_empirical_null` |
| `plotDTU` | `plot_dtu(counts, fit, result, group)` | Different |
| `StatModel` (class and constructor) | `DTUFit`, one object for all transcripts | Different |
| `getModel` | `DTUFit` arrays, one row per transcript | Different |
| `getCoef` | `fit.coefficients` | Different |
| `getDF` | `fit.residual_df` | Different |
| `getDfPosterior` | `fit.df_posterior` | Different |
| `getDispersion` | `fit.dispersion` | Different |

`dtu(counts, gene_ids, design, contrast)` fits and tests in one call.
`filter_transcripts(counts, group=group)` replaces `edgeR::filterByExpr`, and
`stage_wise_test(result)` replaces the last section of the vignette: DEXSeq's
`perGeneQValueExact`, `stageR::stageRTx` and `stageWiseAdjustment(method = "dtu")`. stageR's
other methods are not covered. The [tutorial](tutorial.md#the-saturn-vignette-step-by-step) has
the vignette's steps in both languages.

## Arguments

- **Counts and genes.** satuRn reads `isoform_id` and `gene_id` from the rowData of a
  SummarizedExperiment. Saturna takes an array, DataFrame or SciPy sparse
  matrix and one gene ID per row. Tables with names are matched by [name](support.md#labels).
- **Design.** `fitDTU(se, ~ group + batch)` becomes
  `fit_dtu(counts, genes, "~ group + batch", samples=table)`, where the table takes the
  place of colData. The coefficients have R's names. A numeric matrix, including the
  intercept column, works too. See [formulas](support.md#formulas) for what is supported.
- **Reference level.** `relevel(group, ref = "B")` or `factor(group, levels = ...)` becomes
  `pd.Categorical(group, ["B", "A", "C"])`. Check `fit.reference_levels`: text is sorted
  differently in R and Python. For the genotypes `+/+` and `-/-`, R's reference is `-/-` and
  Saturna's is `+/+`.
- **Contrasts.** The matrix from `makeContrasts(BvA = groupB - groupA, levels = design)`
  becomes the dict `{"BvA": "groupB - groupA"}`. A DataFrame with one column per contrast
  works too. The results are a dict of tables, where satuRn adds rowData columns such as
  `fitDTUResult_BvA`. limma renames `(Intercept)` to `Intercept` and rejects
  `groupB:batchx`; Saturna takes both unchanged in [backticks](support.md#contrasts).
- **`diagplot1`, `diagplot2`** become `plot_empirical_null(result)` and
  `plot_empirical_null(result, adjusted=True)`. satuRn 1.20.0 always draws them, whatever you
  set, and its second curve is [wrong](support.md#plots).
- **`parallel`, `BPPARAM`, `verbose`, `sort`** have no
  counterpart. Results are always in input order, as with satuRn's `sort = FALSE`.
- **stageR.** `stage_wise_test(result, alpha=0.05)` uses the empirical p-values unless you give
  `pvalues="regular"`. `gene` and `transcript` of `getAdjustedPValues` become `gene_fdr` and
  `transcript_pvalue_adjusted`. Rows are in the order of the input.
- **`on_failure`, `divergent`, `empirical`, `max_iter`, `tolerance`** are Saturna's own.

## Output

| satuRn column | Saturna column |
| --- | --- |
| `estimates` | `estimate` |
| `se` | `standard_error` |
| `df` | `df` |
| `t` | `statistic` |
| `pval` | `pvalue` |
| `regular_FDR` | `fdr` |
| `empirical_pval` | `empirical_pvalue` |
| `empirical_FDR` | `empirical_fdr` |
| None | `gene_id`, `status` |

Estimates are natural-log odds ratios in both. The fitted empirical null is in
`result.attrs["empirical_null"]`; satuRn shows it only in a plot.

## Behaviour

The [named list of differences](support.md#named-differences-from-saturn) is complete as
far as we know. The ones most likely to matter are:

- `testDTU` stops if the data contain a single-transcript gene or a gene without reads.
  Saturna leaves those rows missing and gives the reason in `status`.
- satuRn can report enormous coefficients from fits that ran away, and they change
  every other p-value a little through the variance prior. Saturna refits them. Use
  `divergent="satuRn"` for satuRn's numbers.
- When a gene has no reads in the reference group, satuRn can report the difference of
  two other groups under the name of the contrast you asked for. Saturna leaves it
  missing.
- Text categories can get another reference level, which changes the sign of effects.
  Ordered categories are not coded as polynomials.
- A missing covariate is an error. `model.matrix` drops the sample.
- If two design columns carry the same information, satuRn drops the later one and tests
  the other without a message. Saturna leaves both untested and warns.
- Empirical p-values differ slightly, because the null is fitted by another optimizer.
  The calls at FDR 0.05 were the same in every comparison so far.

## Other Python tools

Trial runs for this project looked at the tools below in December 2026. None of them
implements satuRn's model.

- [pylimma](https://github.com/john-mulvey/pylimma) 0.3.0 has limma's `diffSplice`. In
  one trial run on the pasilla data it made the same 525 calls as limma 3.68.4; that
  run has not been repeated independently. The package python-limma installs a folder
  with the same name, so do not install both.
- [edgePython](https://github.com/pachterlab/edgePython) 0.5.1 has edgeR's older
  `diffSpliceDGE`, which matched R in one trial run. It does not reproduce edgeR's newer
  `diffSplice`.
- pytximport 0.14.0 reads quantifier output. It needs Python 3.13 or newer, and we did
  not compare it with R.
- Allos, scLR and SPLISOSM offer other isoform tests for single-cell or spatial data. We
  read their source but did not run them.
- We found no Python port of stageR. `stage_wise_test` is an independent implementation of the
  same procedure for transcript usage (`dtu`), not a translation.

A published comparison on simulated bulk data by authors of limma and edgeR reports that
satuRn makes very few or no discoveries with fewer than 10 samples per group (Baldoni
et al., Nucleic Acids Research, 2025). With so few samples, consider the first two.

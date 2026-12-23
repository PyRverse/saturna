# Coming from satuRn

Saturna follows satuRn 1.20.0 (Bioconductor 3.23). The table covers everything in that
package's NAMESPACE. "Different" means the same job with another interface, "partial"
means that only some uses are covered.

| satuRn | Saturna | State |
| --- | --- | --- |
| `fitDTU` | `fit_dtu(counts, gene_ids, design)` | Partial: no formula, sparse or delayed matrices, SummarizedExperiment or parallel option |
| `testDTU` | `test_dtu(fit, contrast)` | Partial: one contrast per call and no diagnostic plots |
| `plotDTU` | None | Missing |
| `StatModel` (class and constructor) | `DTUFit`, one object for all transcripts | Different |
| `getModel` | `DTUFit` arrays, one row per transcript | Different |
| `getCoef` | `fit.coefficients` | Different |
| `getDF` | `fit.residual_df` | Different |
| `getDfPosterior` | `fit.df_posterior` | Different |
| `getDispersion` | `fit.dispersion` | Different |

`dtu(counts, gene_ids, design, contrast)` fits and tests in one call.

## Arguments

- **Counts and genes.** satuRn reads `isoform_id` and `gene_id` from the rowData of a
  SummarizedExperiment. Saturna takes a dense array or DataFrame and one gene ID per
  row. Labels must match in order; nothing is sorted for you.
- **Design.** satuRn takes a formula and calls `model.matrix`. Saturna takes the
  numeric matrix, including the intercept column. Its columns must be in the order your
  contrast expects.
- **Contrast.** satuRn takes a matrix with one column per contrast. Saturna takes one
  vector with one number per design column. Call `test_dtu` again for the next one.
- **`parallel`, `BPPARAM`, `verbose`, `diagplot1`, `diagplot2`, `sort`** have no
  counterpart. Results are always in input order, as with satuRn's `sort = FALSE`.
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
  `diffSplice`. Its `filter_by_expr` can be used for filtering, which Saturna leaves to
  you. We did not compare that function with R.
- pytximport 0.14.0 reads quantifier output. It needs Python 3.13 or newer, and we did
  not compare it with R.
- Allos, scLR and SPLISOSM offer other isoform tests for single-cell or spatial data. We
  read their source but did not run them.
- We found no Python port of stageR.

A published comparison on simulated bulk data by authors of limma and edgeR reports that
satuRn makes very few or no discoveries with fewer than 10 samples per group (Baldoni
et al., Nucleic Acids Research, 2025). With so few samples, consider the first two.

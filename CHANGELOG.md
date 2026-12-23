# Changelog

## 0.2.0rc1 (not yet released)

See [docs/release-0.2.0rc1.md](docs/release-0.2.0rc1.md).

### Changed
- Every transcript now gets a status, and one that cannot be fitted no longer stops the
  run. It has missing values and takes no part in moderation. `fit_dtu` gives one warning
  with the number of transcripts per status. `on_failure="raise"` stops for the same
  reasons as before.
- Fits that run away are refitted with step-halving. `divergent="satuRn"` keeps satuRn's
  numbers instead.
- Transcripts with zero dispersion are kept and moderated as in limma. They were rejected
  before.
- Redundant design columns are dropped with a warning, the later ones first. They were
  rejected before. Contrasts that the design cannot separate from a dropped column are
  missing.
- If empirical correction fails in the `"auto"` mode, regular results are kept.
  `empirical=True` still raises.
- Fitting works on blocks of transcripts and is much faster. On the archived comparisons,
  regular results moved by less than 0.1% of their tolerance and empirical values by
  less than 2%. No call changed.
- Samples, transcripts and the coefficients of a contrast are matched by name. Another
  order used to be an error. Different, missing or repeated names still are.
- A design that cannot represent a constant, usually a forgotten intercept, gives a
  warning.
- Counts are checked with array operations. Lists, tables with whole and fractional columns
  and nullable pandas columns are read many times faster. Error messages are the same.
- A NumPy masked array with masked counts is an error. The mask used to be ignored. `np.matrix`
  works for whole numbers too.
- The empirical null was sometimes reported as failed although the optimizer had reached the
  minimum, in 6 of 3,000 simulated data sets. It is now accepted if the gradient vanishes.

### Added
- `stage_wise_test`: genes first, then the transcripts of the genes that passed, as in the last
  section of satuRn's vignette. It matches stageR 1.33.0 on five synthetic and four real data
  sets (reference/stagewise, benchmarks/stagewise).
- The main comparisons repeated with Bioconductor 3.24: satuRn 1.22.0, limma 4.0.1 and edgeR
  5.0.1 (benchmarks/bioc-3.24). 3.23 stays the pinned reference.
- A study of false calls between random groups of 250 GTEx heart samples (benchmarks/null-gtex).
  Empirical results had false calls more often than in simulated data.
- `filter_transcripts` with the rule of edgeR's `filterByExpr`, for groups, design matrices
  and formulas. It keeps the same transcripts as edgeR in every comparison (reference/filter,
  benchmarks/filter).
- `plot_dtu` and `plot_empirical_null`. They need matplotlib, in the new optional extra
  `saturna[plot]`.
- SciPy sparse matrices as counts, with identical results.
- `DTUFit.design`, the design matrix that was used, and `DTUFit.sample_ids`, the column names
  of the counts.
- A [tutorial](docs/tutorial.md) whose code is run by the tests.
- The satuRn vignette from start to end in both languages (benchmarks/vignette) and a study of
  false calls in 3,000 simulated data sets without differences (benchmarks/null).
- Formulas: `fit_dtu(counts, gene_ids, "~ group + batch", samples=table)` with the columns
  of R's `model.matrix`. They need the optional extra `saturna[formula]`. `DTUFit` has the
  new fields `formula` and `reference_levels`.
- Several contrasts in one `test_dtu` call, as a DataFrame, a dict or a list of texts, and
  contrasts written as text such as `"groupB - groupA"`.
- References from `model.matrix`, `limma::makeContrasts` and `testDTU` for these features
  (reference/design). One of the comparisons, empirical BH values of one contrast, exceeds
  its limit.
- `status` in `DTUFit` and as the last column of the result table, `status_counts` in its
  attributes, and `dropped_coefficients` in `DTUFit`.
- A contrast that a gene's samples do not identify is left missing, with the status
  `contrast_not_estimable`.
- satuRn references for difficult transcripts (reference/status) and comparisons on
  unfiltered data (benchmarks/unfiltered).
- [How results are judged against R](docs/acceptance.md), [Coming from
  satuRn](docs/coming-from-r.md) and a named list of differences in docs/support.md.

## 0.1.0rc2

Packaging metadata, platform tests and a self-contained README example.
No statistical code changed. See [docs/release-0.1.0rc2.md](docs/release-0.1.0rc2.md).

## 0.1.0rc1 (not published, 2026-12-17)

Release candidate for independent bulk transcript usage: quasi-binomial fits,
nonrobust limma moderation, moderated tests, BH and empirical calibration.
No tag or package has been published. Evidence and sign-off are in
[docs/release-0.1.0rc1.md](docs/release-0.1.0rc1.md).

### Added
- Pasilla real-data benchmark against satuRn 1.20.0, with the original
  criterion and the post hoc regression gate reported separately (#2, PR #1).
- Frozen GSE172421 protocol (#3, PR #9) and its run against satuRn (#4, PR #16).
  The protocol comparison fails and is documented as a known limitation.
- Controlled empirical-null mixture study, opt-in simulation command and
  deterministic tests for degeneracy, extreme tails and the 499/500 switch
  (#5, PRs #11 and #14). BH trace diagnostic for #10 (PR #12).
- Installed wheel and source distribution checks outside the checkout, on
  Python 3.11, 3.13 and minimum dependencies (#6, PR #8). The source archive
  excludes the two compressed GSE172421 reference tables.
- Known limitations in docs/support.md for #10 (PR #13) and GSE172421 (PR #16).
- Release notes, this changelog and an out-of-scope list in docs/support.md.

- GTEx v8 studies for empirical BH coverage (#15): artery screen (PR #19,
  stopped), skin comparison (PR #21, no coverage) and an ordered protocol
  (PR #24) whose heart contrast covers both sides of 0.05. All calls match
  satuRn there. The empirical numerical budgets fail and are retained.

### Changed
- Version 0.1.0a1 to 0.1.0rc1 in pyproject.toml and saturna.__version__.
- Transcript rows are grouped by gene once per fit (PR #1). Output and row
  order are unchanged.

### Not changed
- Runtime statistics code was not changed to remove any documented
  discrepancy. All original failing criteria and archived reports are kept.

## 0.1.0a1

First alpha: synthetic numerical parity with genuine R fixtures (51
comparisons), support matrix, provenance and license notices.

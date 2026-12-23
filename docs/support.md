# Supported inputs and intentional boundaries

| Area | Now | Boundary |
| --- | --- | --- |
| Data | Transcripts × independent bulk samples, as an array, DataFrame or SciPy sparse matrix | No single-cell claim, delayed arrays, quantifier import, or pseudo-replication |
| Counts | Finite nonnegative numeric values, including fractional estimated counts | Missing, boolean, complex, negative and infinite values rejected |
| Precision | Float64 arithmetic; gene totals at most 2^52 | Unrepresentable integer inputs rejected before casting mixed lists |
| Filter | `filter_transcripts`, the rule of edgeR's `filterByExpr` | Not applied by `fit_dtu`; no `dmFilter` |
| Mapping | One nonmissing gene ID per transcript | Single-transcript genes get a status and missing results |
| Design | Finite matrix with explicit intercept, or a formula with a sample table; redundant columns dropped with a warning; warning if no constant can be represented | No offsets, weights, random effects, or block correlation |
| Labels | Samples, transcripts and coefficients matched by name | Different, missing or repeated names rejected; input without labels is positional |
| Empty gene samples | Removed per gene before fitting, as in satuRn | Coefficients that are no longer identified are missing; no result without residual df |
| Model failure | Runaway fits refitted; anything else gets a status and missing results | One warning with counts per status; `on_failure="raise"` stops instead |
| Degeneracy | Zero dispersion kept and moderated as in limma | A design with scaled condition number above 1e8 gives a warning |
| Moderation | limma nonrobust, no covariate trend; equal and unequal positive df | Robust and trended moderation not implemented |
| Contrasts | One or several per test_dtu call, as numbers or text | Multi-df omnibus tests not implemented |
| Empirical null | Two-stage truncated-normal likelihood, >=500 valid tests | Independent optimizer; a failure warns and leaves empirical values missing, or raises with `empirical=True` |
| Multiplicity | BH across transcripts within each contrast; `stage_wise_test` for genes first and transcripts second | No correction across contrasts; stageR's other methods not implemented |
| Output | pandas DataFrame in input transcript order | No R container interoperability |
| Plots | Usage per group, empirical null; optional matplotlib | See [Plots](#plots) |

Empirical correction assumes a usable central null population; 500 is the
upstream eligibility rule, not a guarantee that a dataset satisfies the statistical
assumptions. `empirical=True` requires eligibility and a successful estimate;
`"auto"` skips with a warning below 500 tests or if the estimate fails, and records the
reason in `attrs["empirical_null"]`; `False` explicitly disables it.
The optimizer rejects estimates at its numerical bounds (location ±20, standard
deviation 0.02–20) and central samples without spread. It does not silently fall
back to a nominal null when estimation fails.

String conversion must retain distinct gene IDs, and transcript/coefficient names must
remain unique.

## Labels

If `counts` is a DataFrame, the rows of a DataFrame `design` or `samples` are matched to
its columns, and a `gene_ids` Series to its rows. A Series or DataFrame of contrasts is
matched to the coefficient names. Both sides must have the same names, each once. Another
order is corrected. Anything else raises `ValueError` with the first few names. `plot_dtu`
matches the columns of `counts` to the samples of the fit in the same way.

pandas numbers rows 0, 1, 2, ... if it is given no names. Such labels next to real names
raise an error, and so do the same integers in another order, because they may be row
numbers. Set `design.index = counts.columns` if the order is right, or pass an array.
Other integers, such as samples 101 to 120, are matched as names. The number 101 and the
text "101" are different labels.

Lists and arrays have no labels and are read by position. If `counts` is an array,
everything is, with one exception: if the index of a `gene_ids` Series has names from
`transcript_ids`, the two are matched. Results are always in the order of `counts`.

A sparse matrix has no labels either. Use `transcript_ids` to name its rows. It is made dense
one block of transcripts at a time, so results are identical to those of the dense table. The
checks are the same, for the stored values.

## Filter

`filter_transcripts(counts, group=...)` keeps a transcript if both hold:

- it has at least `min_count` (10) reads, scaled to the median library size, in as many
  samples as the smallest group has. Above `large_n` (10) samples, only the share
  `min_prop` (0.7) of the rest is needed;
- it has at least `min_total_count` (15) reads in all samples together.

A design matrix or a formula can take the place of `group`. One over the largest leverage of
the design then replaces the group size. As in R, an intercept is added to the design for
this. `filterByExpr` ignores the design if a group is given; Saturna raises an error if both
are given. The leverage has rounding errors, so Saturna allows 1e-9 in the required number of
samples, where edgeR allows 1e-14. No design has been found where this changes the result.
In every comparison, Saturna kept exactly the transcripts that edgeR 4.10.7 keeps:
22 calls in reference/filter, 20 in benchmarks/filter and the satuRn vignette.

The filter looks at transcripts and not at genes, so a gene can be left with one transcript.
That one needs no extra step. It gets the status `single_transcript`, has missing results and
does not influence the others. In R you have to remove it.

## Plots

Both functions need matplotlib (`saturna[plot]`) and return matplotlib objects. They never
show a figure themselves.

`plot_dtu(counts, fit, result, group)` does the job of satuRn's `plotDTU`. Differences:

- the fitted usage is computed from the average design row of a group's samples, where satuRn
  asks for `coefficients`. In designs with groups only, both are the same;
- the median is drawn by default next to the fitted mean;
- satuRn leaves out a requested transcript without results. Saturna draws it with its status;
- satuRn draws missing coefficients as zero if another requested one exists. Saturna leaves
  out a fitted usage that the gene's samples do not identify;
- point sizes, colours and violins are not meant to look the same.

`plot_empirical_null(result)` draws the z-scores with the fitted null, as satuRn's
`diagplot1`, and with `adjusted=True` the corrected z-scores, as `diagplot2`. satuRn 1.20.0
draws a wrong curve in `diagplot2`: it divides by the third number of its null fit, which is
the share of null transcripts, so the curve is no standard normal unless that share is 1.
Saturna draws the standard normal. The height of the fitted null is set so that it has as
many transcripts in the central window as the data; this is only used for drawing. The
smooth density and the second (central matching) estimate that locfdr adds are left out.

## Two-stage testing

`stage_wise_test(result, alpha=0.05)` takes one table from `test_dtu` and does what satuRn's
guide does with DEXSeq and stageR (Van den Berge et al., 2017).

1. **Genes.** The smallest p-value of each gene is turned into a false discovery rate for genes,
   `gene_fdr`. The formula expects independent tests within a gene. Transcripts of a gene are
   not independent, so the rate is approximate, as in the original.
2. **Transcripts.** Only genes with `gene_fdr` of at most `alpha` go on. Their transcripts are
   tested with a Holm procedure that uses one fact about usage: if a gene has changed, at
   least two of its transcripts have. The level is `alpha` times the share of genes that passed.

The aim is that at most a share `alpha` of the genes found has any false call. This needs valid
p-values. The [excess of small regular p-values](#known-limitations) carries over, so the
empirical ones are the default. If they are missing, the function stops and does not switch.

- `transcript_pvalue_adjusted` holds for the given `alpha` only. Run the function again for
  another one.
- Values are missing for transcripts without a p-value, and in the second stage for genes that
  did not pass. If a gene has some transcripts without a result, they still count towards its
  size in the second stage. stageR is not told about them.
- `gene_fdr` can be larger for a gene with a smaller p-value. DEXSeq does not smooth this
  out, and neither does Saturna.
- Pass the complete table. If rows were removed, the numbers of transcripts per gene are wrong.
  A gene with only one row is an error.
- Each contrast is a separate analysis, as in stageR. A joined table of several contrasts, in
  which transcripts are repeated, is an error.

On the same p-values, Saturna and stageR 1.33.0 agree to 1e-11 on
[five synthetic sets](../reference/stagewise/README.md) and
[four real ones](realdata.md#two-stage-testing-2026-12-23).

## Formulas

`fit_dtu(counts, gene_ids, "~ group + batch", samples=samples)` builds the design from a
DataFrame with one row per sample. Column names, order and values are those of R's
`model.matrix`. Formulas need the optional package formulaic (`saturna[formula]`), which
expands the operators; a design matrix does not need it.

- Operators: `+`, `-`, `:`, `*`, `/`, `^`, parentheses, and `0 +` or `- 1` to leave out the
  intercept. R applies a 0 or 1 inside brackets or a product to the whole formula, so
  `~ (0 + a)*b` has no intercept. Saturna raises an error there; write `~ 0 + a*b`.
  Names with other characters than letters, digits, `.` and `_` go in backticks.
- Functions: `factor(x)`, `I()`, `log()`, `log2()`, `log10()`, `exp()`, `sqrt()`, `scale()`
  and `poly(x, degree)`, with arithmetic on numeric columns inside. Anything else is an
  error. Add other variables to the table yourself. As in R, `factor(x)` removes
  categories without samples; a bare `x` keeps them, with a warning.
- Numeric columns are covariates, also if they hold batch numbers; use `factor(batch)`.
  Text, categorical and True/False columns are categories.
- A missing value in a variable of the formula is an error. R drops the sample.

**Reference levels.** A category is compared with its first level. Text is sorted by
character code, so capital letters come first and "Tumor" comes before "normal". R in an
English session sorts the other way round. The reference then changes and with it the sign
of the effect. Punctuation and accents matter too: of the genotypes `+/+` and `-/-`, Saturna
takes `+/+` as the reference and R takes `-/-`, and of the ages `<40` and `40-60`, Saturna
takes `40-60` and R `<40`. Saturna warns if the first level would differ in an English R
session on Linux. Other systems and languages can sort differently again, so check the
reference. To choose the order yourself:

```python
samples["group"] = pd.Categorical(samples["group"], ["normal", "Tumor"])
```

`fit.reference_levels` and `result.attrs["reference_levels"]` give the reference of every
category, for example `{"group": "normal", "batch": "b1"}`. The level is None if the
category has a column for each level, as `group` in `~ 0 + group`. Ordered categories keep
their order and are compared with the first level too (S10).

**Forgotten intercept.** `~ 0 + age`, or a matrix without a column of ones, forces usage to
one half where the covariates are zero. Saturna warns if no combination of the columns is
constant. Designs with a column per group, such as `~ 0 + group`, do not cause the warning.

## Contrasts

One contrast is a vector, a Series indexed by coefficient name, or text. `test_dtu` returns
one table. Several contrasts are a DataFrame (coefficients × contrasts), a dict from name to
vector, Series or text, or a list of texts. The result is a dict from name to table, also
if there is only one. A list of texts uses each text as its name.

Text holds coefficient names, numbers, `+ - * /` and parentheses, for example
`"(groupB + groupC)/2 - groupA"`. It is parsed and never run as code. Names with other
characters than letters, digits, `.` and `_` go in backticks:
``"`groupB:batchx` - `(Intercept)`"``. A backtick inside a name is written twice. Text that
is exactly one coefficient name needs no backticks. Adding a number to a coefficient is an
error; `limma::makeContrasts` would add it to every coefficient.

P-values are adjusted within each contrast, as in satuRn, and not across contrasts. If the
empirical null of one contrast cannot be fitted, that contrast has missing empirical values
and a warning with its name; the others are not affected. `empirical=True` raises instead.

## Status of each transcript

| Status | Meaning | Results |
| --- | --- | --- |
| `ok` | Ordinary fit | Yes |
| `refitted` | The first fit did not converge, or passed the limit at which it is checked (S2); step-halving found the maximum | Yes |
| `zero_dispersion` | Usage is explained perfectly, for example by identical isoform counts | Yes, using the moderated variance |
| `partially_estimable` | Some coefficients are not identified by this gene's samples | For contrasts that are identified |
| `contrast_not_estimable` | This gene's samples do not identify the tested contrast | Missing p-value and estimate |
| `diverged` | Ran away and was kept, only with `divergent="satuRn"` | Yes, but meaningless |
| `single_transcript` | The gene has one transcript | Missing |
| `no_reads` | The gene has no counts in any sample | Missing |
| `too_few_samples` | No residual degrees of freedom are left after dropping samples without gene counts | Missing |
| `not_converged` | No usable fit, even after step-halving | Missing |

A transcript has one status. The more serious one is shown: a refitted transcript in a
gene with missing coefficients is `refitted`. If the variances cannot be moderated, a zero
dispersion gives missing results. That happens with fewer than three transcripts, or if
the residual degrees of freedom differ and fewer than two dispersions are positive. limma
stops in the second case. Saturna warns and uses the unmoderated variances.

Rows with missing results take no part in moderation, BH or the empirical null, and do
not count towards the 500 valid tests. The gene totals still include their counts.
`fit_dtu(..., on_failure="raise")` stops at the first transcript that 0.1.0rc2 rejected,
for the same reasons. It has no limit of ±30 on the linear predictor, so a fit that
converged beyond it is accepted.

Real quantifier output can contain genes whose transcripts received identical counts in
every sample, because the quantifier could not distinguish them. They get
`zero_dispersion`. As in satuRn, their zeros lower the variance prior and make other
transcripts look more significant: on pasilla, regular calls rise from 293 to 373 (see
docs/realdata.md, D1). Consider removing such genes first; benchmarks/pasilla/prepare.py
shows one rule.

## Named differences from satuRn

These are the intended differences from satuRn 1.20.0, and from 1.22.0, whose R code is the
same. Anything else that differs beyond the limits in [acceptance.md](acceptance.md) is a
defect or a known limitation.

- **S1. Untestable genes.** Single-transcript genes and genes without reads have a
  status and missing results. satuRn's `testDTU` stops with "argument is of length zero"
  if they are present.
- **S2. Runaway fits.** satuRn uses R's `glm`, which can end at coefficients near 1e15
  without a warning. Saturna treats a fit as runaway if a linear predictor of a used
  sample goes beyond ±30, where R's link becomes constant. It is refitted with
  step-halving. A few fits beyond ±30 had converged; they are labelled `refitted` too,
  and their coefficients stay the same. Because satuRn's extreme dispersions also enter
  the variance prior, all other p-values differ a little too. `divergent="satuRn"`
  reproduces satuRn's numbers and that effect. They are rounding artefacts, checked on
  Linux x86-64 only.
- **S3. Comparisons the samples do not identify.** If a gene has no reads in a whole
  group, some coefficients cannot be estimated. Saturna reports a contrast only if the
  gene's samples identify it. Otherwise it is missing. satuRn drops the last redundant
  column and reports whatever the remaining ones mean, which can be another comparison
  under the requested name. It can also omit a contrast that does have a value.
- **S4. No residual degrees of freedom.** Saturna leaves these transcripts missing.
  satuRn tests them with the prior variance alone if the fit exists.
- **S5. Zero dispersion.** A dispersion of at most 1e-12 is rounding noise and is set to
  exactly zero. limma's own floor for zeros applies when the prior is estimated. If the
  residual degrees of freedom differ between transcripts, limma counts satuRn's rounding
  noise as positive when it sets that floor, but not exact zeros. The prior and all other
  p-values then shift a little, by up to 5e-5 relative in two simulated sets.
  `divergent="satuRn"` does not remove this.
- **S6. Rows without a fit in moderation.** Saturna leaves them out. In satuRn their
  missing degrees of freedom make limma use its estimator for equal degrees of freedom
  even when the others are unequal.
- **S7. Iterations.** Saturna allows 100 iterations and satuRn 25. `divergent="satuRn"`
  uses 25.
- **S8. Empirical null.** It is fitted by an independent optimizer, so empirical values
  differ slightly (see Known limitations). If the fit fails, regular results are kept.
- **S9. Redundant design columns.** Both tools drop the later ones. satuRn then tests the
  remaining columns as if the dropped effects were zero, so the answer depends on the
  order of the columns. Saturna warns, and a contrast has a value only if the design
  identifies it. If a batch column equals the treatment column, neither effect can be
  tested; only their sum can.
- **S10. Categories in formulas.** Text is sorted by character code and not by the rules of
  a language, so the reference level can differ. Ordered pandas categories are compared
  with their first level. R codes ordered factors as polynomials (`dose.L`, `dose.Q`).
- **S11. Missing covariates.** Saturna stops. R drops these samples from the design.
- **S12. Missing results in two-stage testing.** satuRn's vignette gives a gene the p-value 1 if
  any of its transcripts has no result, and counts it among the genes. This can hide a gene
  with a clear change in its other transcripts, and makes the values of all genes a little
  larger. `stage_wise_test` uses the transcripts that have a result. On the vignette data,
  where one gene has none, `gene_fdr` changed by up to 2.5e-4, and one more gene passed at a
  regular `alpha` of 0.2.

The evidence for this release candidate is synthetic references, controlled mixtures
(benchmarks/mixtures/), two null studies (benchmarks/null/, benchmarks/null-gtex/), and real
data (docs/realdata.md): pasilla, GSE172421, GTEx contrasts and satuRn's vignette. On these,
regular values and calls match satuRn, apart from the differences named above. The protocol for
GSE172421 failed and is described below. This is not comprehensive biological validation or a
performance claim. More data sets with empirical calls, single-cell validation and an
independent review remain future work.

## Outside this release

These are not implemented or not supported. Do not rely on
Saturna for them:

- single-cell inference, pseudo-bulk aggregation or pseudo-replication;
- repeated measures, block correlation, random effects, weights or offsets;
- robust or trended limma moderation;
- multi-df omnibus tests, stageR's methods other than `dtu`, correction across contrasts;
- delayed arrays, SummarizedExperiment or other R containers,
  quantifier import;
- empirical decisions with an FDR within about 4e-6 of a threshold, where the known
  null-fit difference could change a call (see Known limitations);
- statistical calibration or FDR-control guarantees, and any performance claim. The mixture
  and null studies cover their own simulation settings only.

## Known limitations

**Regular p-values are too small when nothing differs.** In a
[study](../benchmarks/null/results.md) of 3,000 simulated data sets without differences, 6.3%
to 8.1% of the regular p-values were below 0.05. At FDR 0.05, regular results had at least one
false call in 4.4% of the data sets with 3 against 3 samples, 6.4% with 5 against 5, and 11% to
13% with 10 against 10, where at most 5% is right. Empirical results had no excess: 0.6% to
2.4%. satuRn made the same calls in the 120 data sets that were repeated in R, so this comes
from the method. The simulation settings were chosen by hand, and the study says nothing about
data with real differences.

**On real samples the empirical values also had false calls.** In a second
[study](../benchmarks/null-gtex/results.md), 250 GTEx heart samples were split at random 200
times each into 5 against 5 and 10 against 10. Regular results had a false call in 5.0% and
9.0% of the splits, empirical ones in 5.5% and 8.0%. The intervals of the empirical rates
include 5%, up to 9.6% and 12.7%. Splits differ much more than simulated data sets: in one,
1,411 transcripts were called with regular values and none with empirical ones. So
`empirical_fdr` protects against large hidden differences, but not against every false call. 25
of the 27 splits with an empirical call had a fitted null narrower than 1, which makes p-values
smaller. This was noticed afterwards. satuRn made the same calls in the 12 splits repeated in
R, including that with 1,411. If `result.attrs["empirical_null"]["scale"]` is below 1, doubt
the empirical calls.

**Small studies.** A pilot counted false calls where no difference is expected, 50 data
sets per case. With 3 against 3 samples the share of regular p-values below 0.05 was
0.064 in simulated data (standard error 0.001) and 0.047 on average in random splits of
24 GTEx heart donors, where single splits ranged from 0.018 to 0.205. Data sets with
any call at FDR 0.05 numbered 2 and 1 of 50 with regular values, and 0 and 2 with
empirical ones. satuRn and Saturna made identical calls. The pilot used 0.1.0rc2, which
stopped on 2 of the 50 heart splits until one gene was removed by hand. In those two,
p-values of the remaining transcripts differed from satuRn's by up to 0.15, although no
call changed. The pilot has not been repeated with refitting. It does not show that
errors are controlled in general.

**Single cells are not supported.** In the same pilot, treating cells from a few donors
as independent samples gave between 10% and 39% of regular p-values below 0.05 without
any real difference. Saturna is compared with satuRn's single-cell vignette data only to
check the numbers.

**Empirical values on GTEx heart
([#15](https://github.com/PyRverse/saturna/issues/15)).** All 3,113 regular
and 270 empirical calls match satuRn, with 49 R empirical BH values within
10% of 0.05. Still, 1,692 empirical p-values and 4,379 empirical BH values
fall outside the original tolerance (at most 2.0e-6 absolute, 2.96 times the
budget), because the two optimizers stop at slightly different null scales.
The closest value was 2.1e-4 from the threshold. See
[the results](../benchmarks/gtex-sequence/results.md).

**Empirical BH values in controlled mixtures
([#10](https://github.com/PyRverse/saturna/issues/10)).** In the
prespecified comparison in benchmarks/mixtures/ (#5), four empirical BH
values fall outside the original 3e-8 absolute plus 3e-6 relative tolerance,
one each at seeds 64110, 64201, 64209 and 64216 (absolute errors
1.16e-6 to 1.56e-6). All empirical p-values pass their tolerance, and all
43,200 BH decisions at 0.05 (72 replicates of 600 transcripts) agree with
satuRn. benchmarks/mixtures/trace.py shows that each failing value is set
by the transcript's own empirical p-value. When both tools are given the
same null parameters, p-values and BH agree within 1e-12. The difference
comes from where each optimizer stops on the same truncation interval.
R's locmle stops 2.9e-7 to 4.5e-7 from the exact root of the truncated
normal moment equations, Python's SciPy fit 8e-12 to 9.5e-10. The small
p-value difference is multiplied by 600/rank in BH. The original gate and
the failing archived results (benchmarks/mixtures/replicates.csv and
trace.csv) are retained. The maintainer decided on 2026-12-17 to document
this as a known limitation without changing runtime code. The largest
empirical BH difference observed across all 72 replicates was 1.96e-6. This
is an observation on one simulation design, not a guaranteed bound.

**Empirical BH values with three contrasts.** In the synthetic comparison in
reference/design (600 transcripts, three contrasts in one call), six empirical BH values of
one contrast exceed the same tolerance, by up to 1.25 times (7.5e-7 absolute). The regular
values and empirical p-values of all three contrasts are within theirs, and all calls
agree. The size and pattern match the entry above. The null fitted by satuRn was not stored
for this data set, so the cause was not checked separately.

**Formulas with an empty bracket.** If subtraction leaves nothing in a part that is then
multiplied, such as `(a - a:b/c)*b`, the terms can differ from R's.

**GSE172421 real-data benchmark
([#4](https://github.com/PyRverse/saturna/issues/4)).** The frozen protocol
in benchmarks/gse172421/ fails. Saturna 0.1.0rc2 rejected two of 46,688 transcripts,
CHM13_T0016629 and CHM13_T0062381, with "Fitted probabilities reached a
numerical boundary". satuRn 1.20.0 returns divergent fits for both without a
warning, with HCC827 coefficients of −3.07e15 and −5.15e14 and dispersions
of 8.4e17 and 4.5e17. Rejecting a model that has not converged is
what 0.1.0rc2 does, so there are no Saturna statistics to compare under
the protocol. Saturna now refits these two transcripts by default (S2), and
with `divergent="satuRn"` it reproduces satuRn's numbers for all 46,688. That
is a later comparison and does not change the outcome of the protocol. A post hoc sensitivity
run, chosen after this failure and not a gate, removed the two genes from
both tools (46,682 transcripts). All coefficients, dispersions, the prior,
moderated statistics, regular p-values and BH matched within the synthetic
tolerances, and all decisions at 0.05 agreed. Empirical p-values failed the
3e-8 + 3e-6 relative tolerance for 11,947 transcripts (maximum absolute
error 1.01e-6, maximum relative error 2.03e-5). This is the same null-fit
pattern as Pasilla discrepancy D2 (docs/realdata.md): with satuRn's null,
Saturna's formula reproduces satuRn within 1.4e-15. Empirical coverage was
uninformative. satuRn made no empirical calls (null scale 1.89), so
empirical decisions near 0.05 remain untested on real data. That gap is
deferred to a new reviewed protocol. The failing protocol result and the
archived report (reports/validated/gse172421-2026-12-17.md) are retained.
The maintainer decided on 2026-12-17 to document this as a known limitation
without changing runtime code.

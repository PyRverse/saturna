# Real-data validation: pasilla knockdown

This is Saturna's first real-data benchmark. It compares Saturna with the genuine
satuRn 1.20.0 reference on a public bulk RNA-seq experiment, using identical
transcript filtering, gene mapping, design, and contrast. The original archived
report is [reports/validated/pasilla.md](../reports/validated/pasilla.md). The
run with the current regression gate is archived separately as
[reports/validated/pasilla-gate-2026-12-16.md](../reports/validated/pasilla-gate-2026-12-16.md).
The benchmark code and committed inputs and outputs are in
[benchmarks/pasilla](../benchmarks/pasilla).

**Outcome.** All fit and regular-test quantities agree within the synthetic
suite's tolerances (maximum relative error 7.9e-11). Calls are identical at FDR
0.01, 0.05, and 0.10: 75, 293, and 539 transcripts respectively. One
pre-registered criterion failed: 364 of 10,003 empirical p-values differ by more
than the 3e-6 relative tolerance (maximum 1.1e-5). The cause is the
empirical-null estimate, not the empirical-p formula (discrepancy D2). Saturna
0.1.0rc2 rejected 52 uninformative genes that satuRn fits; if those genes are left in,
satuRn's results for all other transcripts change (discrepancy D1). Saturna now keeps
them by default (see [Unfiltered data](#unfiltered-data-2026-12-22)).

This benchmark shows numerical equivalence between the two tools on one real
dataset. It is not evidence of statistical calibration, power, or biological
correctness.

## Dataset and terms

| Item | Value |
| --- | --- |
| Source | Bioconductor 3.23 experiment package PasillaTranscriptExpr 1.40.0, pinned by SHA-256 in [source.json](../benchmarks/pasilla/source.json) |
| Experiment | Brooks et al. (2011), GEO GSE18508 / SRA SRP001537 (modENCODE); *Drosophila melanogaster* S2-DRSC cells |
| Samples | 4 untreated controls and 3 pasilla (CG8144) dsRNA knockdowns, GSM461176–GSM461182 |
| Counts | kallisto 0.42.1 expected (fractional) counts per transcript, Ensembl 70 / BDGP5.70 cDNA |
| Gene mapping | transcript-to-gene IDs from the Ensembl 70 GTF, supplied in the package's counts table |
| Data package license | GPL (>= 3), compatible with Saturna's GPL-3.0-or-later; the filtered derivative is redistributed here with attribution in NOTICE.md |
| Raw-data terms | GEO refers users to the ENCODE/modENCODE data release policy. NHGRI states that these data "are available for all to use without restriction" and asks users to cite the consortium. The 2008 policy's nine-month publication embargo ended long ago (data released 2009, published 2011). |

Brooks et al. and the package vignette describe the libraries as "7 biologically
independent samples". These are separately treated cultures of one cell line,
not different organisms. That fits Saturna's independent-bulk-sample contract;
there is no pairing or repeated measure. Library layout is partly confounded
with condition: controls are 2 single-end and 2 paired-end, knockdowns 1
single-end and 2 paired-end. The design therefore includes layout as a
covariate, as the DRIMSeq pasilla workflow does. Sample GSM461179 was sequenced
in several runs with different read lengths, which the package summed.

Estimated counts are fractional. Both tools accept them, and R raised no
warnings.

## Shared analysis

- **Filter** ([prepare.py](../benchmarks/pasilla/prepare.py)), adapted from the
  DRIMSeq pasilla thresholds. Keep transcripts whose gene total over all
  annotated transcripts is at least 10 in all 7 samples, and whose own count is
  at least 10 in at least 3 samples (the smallest group). Then keep genes with
  at least 2 such transcripts. Result: 27,142 annotated → 10,107 transcripts in
  3,248 genes.
- **Uninformative genes.** 52 two-transcript genes have identical count vectors
  for both transcripts in every sample: kallisto could not distinguish them and
  split the reads equally. Their usage is fixed at 0.5 by construction. The
  primary analysis excludes them, leaving **10,003 transcripts in 3,196 genes**.
  This rule was added after Saturna rejected those genes (D1). It is stated in
  terms of the data, applied identically to both tools, and its effect is
  measured below.
- **Design** `~ 0 + intercept + knockdown + paired_end`; **contrast** `knockdown`
  `(0, 1, 0)`, natural-log odds. Residual df is 4, except for 6 transcripts in 3
  genes. In those, one sample has a zero total over the retained transcripts;
  both tools drop that sample, leaving df 3. This exercises the unequal-df
  moderation path.
- **Same inputs, checked by both tools.** Both read the same
  `inputs/counts.csv` and `inputs/design.csv`. The R script independently
  re-derives the filter labels, count values, and design from the raw
  Bioconductor files, and stops if any of them differ.
- **Reference:** R 4.6.1, satuRn 1.20.0, limma 3.68.4, locfdr 1.1.8, run as
  `fitDTU` then `testDTU` with default arguments. All 10,003 models are
  ordinary `glm` fits with no warnings. Saturna needed at most 9 IRLS
  iterations, below R's limit of 25.

## Pre-registered criteria and results

The criteria were fixed in `compare.py` before the first R reference was
generated:

- an identical transcript set;
- every satuRn model a finite `glm` fit;
- every quantity within the synthetic suite's tolerances (regular rtol 2e-8 /
  atol 2e-10; empirical rtol 3e-6 / atol 3e-8);
- identical regular and empirical calls at FDR 0.05;
- Saturna still rejects the unrestricted set.

Five passed; the tolerance criterion failed for `empirical_pvalue` only.

| Quantity | Max abs. error | Max rel. error |
| --- | ---: | ---: |
| Coefficients, estimate | 8.6e-13 | 7.9e-11 |
| Dispersion / posterior variance | 1.8e-10 / 2.9e-9 | 1.3e-12 |
| Standard error, statistic | 1.0e-12 / 9.4e-12 | 5.3e-12 |
| Regular p-value / FDR | 2.9e-13 / 4.6e-13 | 3.4e-12 |
| Empirical p-value | 5.0e-7 | 1.1e-5 (364 outside tolerance) |
| Empirical FDR | 4.2e-7 | 4.2e-7 |

The limma prior df (2.1643) and prior variance (18.608) agree to 1e-11. The
regular FDR closest to 0.05 in either tool is 3.6e-4 away from the threshold,
nine orders of magnitude larger than the largest FDR difference. Call agreement
is therefore not fragile.

## Material discrepancies

**D1 — Uninformative genes: Saturna rejects them; satuRn fits them and they
change other transcripts' results.**

On the unrestricted 10,107 transcripts, Saturna raises `ModelFitError`
("residual dispersion is effectively zero"). Its support contract rejects
perfectly explained models instead of returning p-values for them.

satuRn fits all 104 transcripts with dispersion exactly 0, estimate 0, and
p-value 1, so they produce no calls themselves. Their zero dispersions still
enter limma's prior estimation:

- prior variance falls from 18.608 to 13.920;
- prior df falls from 2.164 to 2.142;
- on the 10,003 shared transcripts, regular calls at FDR 0.05 rise from 293 to
  **373** (80 gained, none lost), and p-values move by up to 0.064.

In other words, when analysed with satuRn, the quantifier's indistinguishable
isoforms make every other transcript look more significant.

Saturna users must remove such genes before fitting. The rule in `prepare.py`
is one documented way to do so. This is a deliberate support boundary, not a
numerical defect, so Saturna is unchanged.

*Update, 2026-12-22:* this describes Saturna up to 0.1.0rc2. Saturna now fits these
genes as satuRn does, with the status `zero_dispersion`. Their effect on the other
transcripts is unchanged, so removing them is still advisable. See
[Unfiltered data](#unfiltered-data-2026-12-22). The archived comparison uses
`on_failure="raise"` to keep its original criterion.

**D2 — Empirical p-values differ by up to 1.1e-5 (relative) because the fitted
null differs slightly.**

Saturna's empirical null (location −0.02111513, scale 1.6490125) differs from
satuRn's (−0.02111486, 1.6490140) by 2.7e-7 and 1.4e-6. The checks show where
the difference comes from:

1. Evaluating Saturna's empirical-p formula with satuRn's fitted null reproduces
   satuRn's empirical p-values to 3.7e-14 relative. The formula is exact.
2. On satuRn's own final truncation window, the two estimates have equal
   negative log-likelihood to within 3.2e-10 (floating-point resolution). Both
   are the same optimum of a flat likelihood.
3. locfdr's `locmle`, called by satuRn, stops damped Newton iterations once the
   natural-parameter step falls below 1e-5. Saturna's independent SciPy
   L-BFGS-B optimizer uses tighter tolerances. Their stopping points differ at
   about 1e-6.
4. The relative effect on a p-value grows roughly with z² times the relative
   scale difference. Every out-of-tolerance value has |z| ≥ 1.66 (empirical p ≤
   0.097), and the largest is about 1e-5. The synthetic fixtures' tails were not
   long enough to show this.

Matching locfdr exactly would mean translating its GPL-2-only routine, which
NOTICE.md excludes. The difference is therefore documented, not removed.
Empirical FDR stays within tolerance (4.2e-7).

The regression gate keeps every other pre-registered criterion and replaces the
failed one with the D2 checks:

- all non-empirical quantities and empirical FDR within the original tolerance;
- the formula replay reproduces satuRn within the regular tolerance;
- null location and scale differ by less than 1e-5;
- both nulls reach the same likelihood within 1e-8.

The current gate also checks the returned empirical p-values directly. The
historical and Linux runs had maximum absolute errors of 5.01e-7 and 5.06e-7
and maximum relative errors of 1.106e-5 and 1.114e-5. Post hoc ceilings of
1e-6 absolute and 2e-5 relative allow some optimizer variation on this dataset.
The relative ceiling matters in the tail: at the smallest empirical p-value
(3.7e-4) a 0.2% error stays below the absolute ceiling, and the tests check
that the relative ceiling rejects it.
Each value must be in [0, 1] and match a replay using Saturna's own fitted
null. SciPy independently recomputes BH from the returned values. Both internal
comparisons use a relative tolerance of 1e-12 and zero absolute tolerance.
These checks were added after the original archived report, which does not
list them. The original tolerances and recorded failure remain unchanged.
The Linux run with all current checks is archived as
reports/validated/pasilla-gate-2026-12-16.md (and .json): pre-registered
criteria FAIL with 386 empirical p-values outside the original tolerance, and
the regression gate PASS.

The report shows both the pre-registered outcome (FAIL) and the gate outcome
(PASS).

**D3 — Empirical-call agreement is untested here.** Neither tool makes any
empirical call. The lowest empirical FDR is 0.9915 in both, because the fitted
null is wide (scale 1.65) with 7 samples and about 2 prior df. The "identical
empirical calls" criterion is therefore met trivially. An exploratory
Saturna-only run with `~ intercept + knockdown` also gave no empirical calls
(lowest 0.61), so it was not added. Testing empirical calls near a threshold
needs a larger real dataset.

## Limitations

This benchmark covers one organism, one cell line, one quantifier, an old
annotation (Ensembl 70), seven samples, and one two-group contrast with one
covariate. It does not assess ground truth, such as known pasilla-regulated
exons, or null calibration, and it does not test robust or trended moderation,
which Saturna does not implement. The filter and the uninformative-gene rule
are benchmark choices, not recommendations for every dataset.

## Reproduce

From the repository root, with R 4.6.1 and the packages listed above:

```bash
python benchmarks/pasilla/prepare.py      # download, verify SHA-256, filter
python benchmarks/pasilla/reference.py --rscript Rscript --r-library /path/to/R/library
python benchmarks/pasilla/compare.py --output reports/latest/pasilla
python -m pytest tests/test_pasilla.py
```

`prepare.py` and `reference.py` regenerate byte-identical inputs and reference
outputs; `manifest.json` records their SHA-256 hashes. `compare.py` and the
tests need only Python and the committed files.

## Cross-runtime replay, 2026-12-13

Run `python benchmarks/pasilla/replay_nulls.py` after the comparison above.
It checks both manifest hashes and uses identical R p-values and statistics
for each fitted null. The archived run used Python 3.12.10, NumPy 2.5.4 and
SciPy 1.18.1. Linux used Python 3.11.18, NumPy 2.4.6 and SciPy 1.17.1.

| Fitted null | Location | Scale | Outside tolerance | Max absolute error vs R |
| --- | ---: | ---: | ---: | ---: |
| Archived | −0.021115134871 | 1.649012539855 | 364 | 5.015e-7 |
| Linux | −0.021115138205 | 1.649012528666 | 386 | 5.058e-7 |
| satuRn | −0.021114861744 | 1.649013962779 | 0 | 1.666e-15 |

Changing only the fitted parameters shifts any empirical p-value by at most
4.3311e-9 between Python runs and reproduces both failure counts exactly.
Both full runs agree with R on the same 293 regular and zero empirical calls
at 0.05. The two Python negative log-likelihoods on the same R window differ
by less than 1e-11. This is consistent with numerical variation in the fitted
null. The replay cannot separate effects of the optimizer, rounding in its
inputs, library versions or platform. The original tolerance failure remains.

## Second benchmark: GSE172421, 2026-12-17

The frozen protocol and its run are in
[benchmarks/gse172421](../benchmarks/gse172421/README.md). The archived report
is [reports/validated/gse172421-2026-12-17.md](../reports/validated/gse172421-2026-12-17.md).
**The protocol comparison failed.** Saturna 0.1.0rc2 rejected two of 46,688 transcripts
because their quasi-binomial fits reached a numerical boundary (they are now refitted;
see [Unfiltered data](#unfiltered-data-2026-12-22)). satuRn returns
divergent fits for the same two transcripts without a warning, with
coefficients near −1e15 and dispersions near 1e17. Empirical coverage was
uninformative: satuRn's empirical null has scale 1.89 and makes no
empirical calls. A post hoc sensitivity run without those two genes
(not a gate) matched all regular quantities and the moderation prior within
the synthetic tolerances, the null within 3.7e-6 and all decisions. As in
Pasilla, 11,947 empirical p-values fell outside 3e-6 relative (maximum 2.03e-5).

## GTEx v8 regular screen, 2026-12-20

The [artery contrast](../benchmarks/gtex-v8/results.md) failed the
prespecified regular z scale screen (1.4623, required below 1.3).
The protocol stopped before empirical calibration. Coverage remains open.

## GTEx v8 skin comparison, 2026-12-21

The [skin screen and full comparison](../benchmarks/gtex-skin/results.md)
used 48 new donors across 24 batches. The regular screen passed (1.2560).
Both tools rejected the same 334 regular tests and one empirical test.
The empirical BH budget failed for 1,507 transcripts. Neither required
interval contained an R empirical BH value. Coverage remains open.

The [null sensitivity replay](../benchmarks/sensitivity/README.md)
traces the 1,507 BH failures to 262 distinct driving ranks. On fixed R
inputs, substituting only Saturna's fitted scale produced 1,514 misses
and substituting only its location produced none. No observed decision
changed. The controlled crossing in the replay is synthetic.

## GTEx v8 heart comparison, 2026-12-21

The [ordered protocol](../benchmarks/gtex-sequence/README.md) fixed three
contrasts and used satuRn's results alone to choose one. The first qualified.
On [atrial appendage versus left ventricle](../benchmarks/gtex-sequence/results.md)
(37,870 transcripts, 48 donors), R had 22 empirical BH values in
[0.045, 0.05) and 27 in [0.05, 0.055]. Both tools made the same 3,113 regular
and 270 empirical calls. **The numerical comparison failed**: 1,692 empirical
p-values and 4,379 empirical BH values exceeded their unchanged budgets, by at
most 2.96 times. This covers decisions near 0.05 on one real contrast.

## Unfiltered data, 2026-12-22

The runs above removed difficult genes or stopped at them. After Saturna gained a status
for every transcript, three data sets were compared without removing any. The
[limits](../benchmarks/unfiltered/README.md) were written before the final comparison,
but trial code had already been compared on the same data. The archived numbers are in
[reports/validated/unfiltered-2026-12-22.json](../reports/validated/unfiltered-2026-12-22.json).
The reference is satuRn 1.20.0 with limma 3.68.4.

| Data | Transcripts × samples | Tested, both | Missing, both | Regular calls | Empirical calls | Largest relative p difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pasilla, all | 10,107 × 7 | 10,107 | 0 | 373, same | 0 | 2.8e-13 |
| GSE172421, `divergent="satuRn"` | 46,688 × 6 | 46,688 | 0 | 3,442, same | 0 | 6.8e-13 |
| satuRn vignette, contrast 1 | 9,151 × 60 | 9,149 | 2, same | 82, same | 1, same | 3.8e-11 |
| satuRn vignette, contrast 2 | 9,151 × 60 | 9,149 | 2, same | 41, same | 0 | 3.5e-11 |

All fixed criteria passed. The older budget for empirical values, which was only
reported here, failed again: 345 empirical p-values on pasilla, 12,498 on GSE172421, and
11 and 5 empirical FDR values on the two vignette contrasts.

**Default mode on GSE172421.** Two transcripts are refitted instead of keeping satuRn's
coefficients near 1e15. Coefficients and dispersions of the other 46,686 stay within the
limit. The variance prior changes, and with it the regular calls: 3,458 against 3,442,
of which 3,425 are shared. This is named difference S2 in [support.md](support.md).

**How far R moves.** satuRn was rerun on the full pasilla data with the seven samples in
20 random orders ([script](../benchmarks/unfiltered/reorder.R),
[results](../reports/validated/unfiltered-2026-12-22-reordering.csv)). No quantity moved
by more than 2.3e-13 in absolute terms or 8.2e-12 relative, no value went beyond the
limits, and no call or missing value changed. Saturna's empirical p-values differ by up
to 4.5e-7, so that difference comes from the optimizer and not from ordinary rounding.
This was done for pasilla only.

**Change from 0.1.0rc2.** The archived inputs were run with both versions
([script](../benchmarks/unfiltered/previous.py)): the four synthetic sets, filtered
pasilla, GSE172421 without its two failed genes, and the GTEx artery, skin and heart
contrasts. No regular or empirical call changed. The largest change in a regular
quantity was 0.06% of its limit. In an empirical value it was 1.9% of its limit: 6.9e-9
absolute, on GSE172421. Archived failures remain failures. The number of GSE172421
empirical p-values beyond the budget is now 12,063 instead of 11,947 (12,302 with
`on_failure="raise"`), because rounding moves the fitted null by up to 8e-8. The heart
contrast still has 1,692 and 4,379 values beyond it.

The vignette data are single cells. They show numerical agreement with satuRn and do not
make single-cell use supported.

## The satuRn vignette from start to end, 2026-12-23

The comparison above took R's filtered data. This one starts from the vignette's count table
and does every step in both languages: filter, fit, two contrasts, regular and empirical
values, top transcripts and the numbers in the usage plots. stageR was left out; it is
[compared below](#two-stage-testing-2026-12-23). The
[limits and scripts](../benchmarks/vignette/README.md) were written first. How the R script reads
satuRn's plotted values was corrected afterwards; the limits did not change. The report is
[reports/validated/vignette-2026-12-23.json](../reports/validated/vignette-2026-12-23.json).
**All seven limits were met.**

| Step | Result |
| --- | --- |
| Transcripts before the filter | 16,976 |
| Kept by the filter | 10,981, the same ones |
| Left alone in their gene | 1,830: removed in R, `single_transcript` in Saturna |
| Tested | 9,149, the same ones; 2 missing in both |
| Regular values | Largest relative p-value difference 3.8e-11 |
| Regular calls at 0.05, contrasts 1 and 2 | 82 and 41, no differences |
| Empirical calls at 0.05, contrasts 1 and 2 | 1 and 0, no differences |
| Empirical null | Location within 6.5e-8, scale within 4.0e-7 |
| Ten top transcripts per contrast | The same, in the same order |
| Usage plots, 9 transcripts | Usage, gene totals and fitted usage within 1e-12 |

No call differs, so there is no list of differing calls. The older budget for empirical
values, which is only reported, failed again for 11 and 5 empirical FDR values, by at most
3.6e-6 absolute. These data are single cells, and the comparison does not make single-cell use
supported.

The filter was also compared on GSE172421 and three GTEx contrasts, with five calls on each
([benchmarks/filter](../benchmarks/filter/README.md),
[report](../reports/validated/filter-2026-12-23.json)). It kept exactly the transcripts that
edgeR keeps in all 20.

## Bioconductor 3.24, 2026-12-23

All references above come from Bioconductor 3.23. The main comparisons were run again with
satuRn 1.22.0, limma 4.0.1 and edgeR 5.0.1. The [limits](../benchmarks/bioc-3.24/README.md) were
written first. The script that compares the outputs came later, and its first run reported a
failure that was a fault of the script. It was
[corrected](../benchmarks/bioc-3.24/README.md#a-correction); the limits did not change. The report is
[reports/validated/bioc-3.24-2026-12-23.json](../reports/validated/bioc-3.24-2026-12-23.json).
**All limits were met.**

R itself gave the same results as before. The largest difference among 1.7 million numbers was
4.9e-11, for pasilla. It does not come from the packages: 3.23 and 3.24 gave identical files when
both ran on the same computer. GSE172421, heart and the vignette were identical to the last digit.
The filter of edgeR 5.0.1 kept the same transcripts in every call.

| Saturna against 3.24 | Regular calls | Empirical calls | Largest relative p difference | Empirical p, FDR beyond the older budget |
| --- | ---: | ---: | ---: | ---: |
| pasilla, all 10,107 | 373, same | 0 | 2.5e-13 | 345, 0 |
| GSE172421, `divergent="satuRn"` | 3,442, same | 0 | 7.0e-13 | 12,498, 0 |
| GTEx heart | 3,113, same | 270, same | 7.6e-13 | 1,692, 4,379 |
| Vignette, contrast 1 | 82, same | 1, same | 3.8e-11 | 0, 11 |
| Vignette, contrast 2 | 41, same | 0 | 3.5e-11 | 0, 5 |

The synthetic references passed too, with one exception that was already known: empirical BH
values of one contrast in reference/design (see [support.md](support.md#known-limitations)).

**Calls that differ.** There are none in this table. In the default mode on GSE172421, 33
regular calls are only in Saturna and 17 only in satuRn, the same as with 3.23. All have one
cause: satuRn keeps two runaway fits, whose dispersions near 1e17 change the variance prior of
every other transcript (S2). With `divergent="satuRn"` all 50 disappear. The report lists them.

## Two-stage testing, 2026-12-23

`stage_wise_test` was compared with stageR 1.33.0 and DEXSeq 1.60.0 on the p-values of pasilla,
GSE172421, GTEx heart and both vignette contrasts, regular and empirical, at 0.05 and 0.2
([limits and scripts](../benchmarks/stagewise/README.md),
[report](../reports/validated/stagewise-2026-12-23.json)). **All limits were met.** With the same
p-values, gene-level values differed by at most 1.2e-12 and adjusted p-values by at most 2.2e-16.
From counts to the end, with Saturna's own p-values, all genes and transcripts found were the same:

| Data, p-values | Genes at 0.05 | Transcripts at 0.05 |
| --- | ---: | ---: |
| pasilla, regular | 131 | 197 |
| GSE172421, regular, `divergent="satuRn"` | 1,413 | 2,197 |
| GTEx heart, regular | 1,444 | 2,357 |
| GTEx heart, empirical | 144 | 214 |
| Vignette contrast 1, regular | 33 | 48 |
| Vignette contrast 1, empirical | 1 | 0 |
| Vignette contrast 2, regular | 10 | 14 |

Empirical p-values gave no gene in the other cases. The vignette's own code treats missing results
differently (S12). On its data this changes one gene and one transcript, for contrast 1 with
regular p-values at 0.2.

## False calls between random halves, 2026-12-23

250 GTEx heart samples (left ventricle) were split at random into groups of 5 and of 10, 200 times
each ([protocol](../benchmarks/null-gtex/README.md), [results](../benchmarks/null-gtex/results.md)).
Regular results had a false call at 0.05 in 5.0% and 9.0% of the splits, empirical ones in 5.5% and
8.0%. satuRn 1.22.0 made the same calls in all 12 splits that were repeated in R.

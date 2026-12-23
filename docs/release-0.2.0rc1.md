# Release record for 0.2.0rc1

**Not yet released.** This page describes the release candidate. It covers what satuRn's guide does,
for independent bulk samples. The full list of changes is in the
[changelog](../CHANGELOG.md).

## New since 0.1.0rc2

- A status for every transcript. One that cannot be fitted no longer stops the run.
- [Formulas](support.md#formulas) such as `"~ batch + group"`, and
  [several contrasts](support.md#contrasts) in one call, also as text.
- Samples, transcripts and coefficients are matched by [name](support.md#labels).
- `filter_transcripts`, the rule of edgeR's `filterByExpr`.
- `stage_wise_test`, [genes first and then transcripts](support.md#two-stage-testing), as with
  stageR.
- `plot_dtu` and `plot_empirical_null`.
- SciPy sparse counts, and faster fitting.
- A [tutorial](tutorial.md) and a [guide for satuRn users](coming-from-r.md).

Formulas need the extra `saturna[formula]` and plots need `saturna[plot]`. The required
dependencies are the same.

## Changed defaults

Results can differ from those of 0.1.0rc2 in these cases:

- Fits that run away are refitted with step-halving. 0.1.0rc2 stopped, and satuRn keeps
  meaningless numbers that change all p-values a little. `divergent="satuRn"` gives satuRn's.
- Transcripts with zero dispersion are kept, as in satuRn. They change the variance prior and
  with it the other p-values.
- Problems that raised an error now give a status or a warning. `on_failure="raise"` stops for
  the same reasons as before.
- Redundant design columns are dropped with a warning.
- If the empirical correction fails, regular results are kept with a warning. `empirical=True`
  raises.
- Labels in another order are matched. They used to be an error.

On the inputs that 0.1.0rc2 accepts, no call changed on nine archived data sets.

## Evidence

All comparisons were run on Linux x86-64. Limits were written before each run.

| Comparison | Result |
| --- | --- |
| [Synthetic references](../reference/README.md) | Pass, with one known failure listed below |
| [satuRn's vignette](realdata.md#the-saturn-vignette-from-start-to-end-2026-12-23), from counts to figure | Same transcripts, calls and top ten |
| [pasilla](realdata.md#unfiltered-data-2026-12-22), 10,107 transcripts | Same 373 regular calls |
| GSE172421, 46,688 transcripts, `divergent="satuRn"` | Same 3,442 regular calls |
| [GTEx heart](../benchmarks/gtex-sequence/results.md), 37,870 transcripts | Same 3,113 regular and 270 empirical calls |
| [Filter](../benchmarks/filter/README.md) | Same transcripts as edgeR in every call |
| [Two-stage test](realdata.md#two-stage-testing-2026-12-23) | Same genes and transcripts as stageR |
| [Bioconductor 3.24](realdata.md#bioconductor-324-2026-12-23) | The main comparisons came out the same |

False calls when nothing differs:

| Study | Regular FDR | Empirical FDR |
| --- | --- | --- |
| [Simulated](../benchmarks/null/results.md), 3 to 10 samples per group, 3,000 data sets | 4.4% to 13.2% with a call | 0.6% to 2.4% |
| [GTEx heart](../benchmarks/null-gtex/results.md), 5 and 10 per group, 400 random splits | 5.0% and 9.0% | 5.5% and 8.0% |

At most 5% is right. With 10 per group, the excess of regular calls is clear in simulated data.
The heart samples point the same way, but there the 95% interval (5.4% to 13.9%) starts just
above 5% and is probably too narrow, because the splits share samples.

## Known failures

These comparisons failed their limits. The limits and reports are kept.

- Empirical p-values or FDR exceed the strict limit of 3e-8 + 3e-6 × |R| on pasilla, GSE172421, all
  GTEx comparisons that reached this step, the vignette and four of 72 simulated mixtures. The
  differences were at most 3.6e-6, and no call changed. The null is fitted by another optimizer.
- The empirical FDR of one contrast in reference/design exceeds the same limit.
- The frozen protocol for GSE172421 failed, because 0.1.0rc2 rejected two transcripts.

See [known limitations](support.md#known-limitations).

## Limits

- Independent bulk samples only. Single cells and repeated measures are not supported.
- Regular p-values are somewhat too small when nothing differs. Small studies need care.
- An empirical FDR within about 4e-6 of a threshold could give another call than satuRn.
- No R containers, quantifier import, robust or trended moderation, weights or random effects.
- satuRn's own weaknesses carry over. Matching R does not show that calls are right.

## Checks before a tag

- CI on the release commit: tests, Ruff, both archives in clean environments, with the oldest
  and newest supported versions on Linux.
- The release workflow: the built wheel on Windows and macOS.
- The first README example, run as a user would.
- "Not yet released" and the installation notes in README.md, docs/tutorial.md,
  docs/coming-from-r.md, CHANGELOG.md and this page brought up to date.

## Review

**No independent statistical review has taken place.** The rules for judging agreement are the
project's own ([acceptance.md](acceptance.md)).

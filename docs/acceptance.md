# How results are judged against R

These rules decide when a result may be described as agreeing with satuRn. They are
the project's own. No independent statistician has reviewed them.

## Which R versions

The pinned reference is Bioconductor 3.23 under R 4.6.1: satuRn 1.20.0, limma 3.68.4, edgeR
4.10.7, SummarizedExperiment 1.42.0, and locfdr 1.1-8 from CRAN. All committed reference files
except those of the two-stage test were made with it.

Bioconductor 3.24 was released on 2026-11-26 with satuRn 1.22.0, limma 4.0.1 and edgeR 5.0.1.
The R code of satuRn 1.22.0 is identical to that of 1.20.0. On 2026-12-23 the
[main comparisons were repeated](../benchmarks/bioc-3.24/README.md) with 3.24, with the limits
written first:

- **R 3.24 against R 3.23.** 1.7 million numbers of the synthetic references, pasilla, GSE172421,
  GTEx heart and the vignette are the same within 5e-11, with the same calls and the same
  filtered transcripts.
- **Saturna against R 3.24.** Everything that agreed with 3.23 agrees with 3.24, and what
  failed before fails again: the older budget for empirical values. No call differs, except on
  purpose for GSE172421 in the default mode.

[realdata.md](realdata.md#bioconductor-324-2026-12-23) has the numbers. This covers R 4.6.1 on
Linux x86-64. The mixture and skin comparisons, the simulated null study and the reordering
test were not repeated. The null study on GTEx heart used 3.24. The two-stage test is compared with stageR 1.33.0 and DEXSeq 1.60.0 of 3.24.

## Three separate judgements

Each data set gets three answers. A failure in one is not offset by a pass in another.

1. **Same inputs, same calculation.** A step that starts from the same numbers in
   both tools must agree tightly. For fits, moderation and regular tests the limit is
   2e-10 + 2e-8 × |R value|. For empirical p-values and FDR it is
   3e-8 + 3e-6 × |R value|, and the fitted null's location and scale must be within
   1e-5.
2. **The whole analysis.** A run from counts to results must test the same
   transcripts, have missing values in the same places and make the same calls at the
   stated false discovery rate, 0.05 unless a protocol says otherwise.
3. **Size of what is left.** Remaining numerical differences are compared with how far
   R's own results move when the samples are put in another order. Every distinct order
   is used if there are fewer than 20, and at least 20 otherwise. The report gives the
   largest change and the number of transcripts beyond the limits in 1.

The third judgement was introduced on 2026-12-22 and has been applied only to the full
pasilla data. There R moved by less than 1e-12 in absolute terms (at most 8.2e-12
relative) and no value went beyond the limits.
Saturna's 345 empirical p-values beyond the limit therefore cannot be explained by
sample order. See [realdata.md](realdata.md).

## Rules

- Limits are written down before the comparison is run. If a comparison fails, the
  failure is reported and the limit stays as it was. A check added afterwards is
  labelled post hoc and does not replace the original result.
- Every intended difference from satuRn has an entry in the
  [named list](support.md#named-differences-from-saturn). Anything else that differs
  counts as a failure.
- Old failures stay visible in reports/validated/, [realdata.md](realdata.md) and
  the [known limitations](support.md#known-limitations).
- R is used only to make reference files. Their versions and hashes are recorded.

## What agreement does not show

Matching R is evidence that the port computes what satuRn computes on the tested data.
It is not evidence that the false discovery rate is controlled, that the model suits a
data set, or that the calls are biologically right. Those questions need studies with
known answers, and satuRn's own weaknesses carry over.

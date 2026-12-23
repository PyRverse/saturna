# How results are judged against R

These rules decide when a result may be described as agreeing with satuRn. They are
the project's own. No independent statistician has reviewed them.

## Which R versions

All comparisons so far use Bioconductor 3.23 packages under R 4.6.1: satuRn 1.20.0,
limma 3.68.4, SummarizedExperiment 1.42.0, and locfdr 1.1-8 from CRAN.

Bioconductor 3.24 was released on 2026-11-26 with satuRn 1.22.0 and limma 4.0.1. New
engines will be compared with 3.24, and the 3.23 results stay as a second check. The R
code of satuRn 1.22.0 is identical to that of 1.20.0. **No comparison has been run
against 3.24 yet**, so agreement with it is not claimed.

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

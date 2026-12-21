# Empirical decision coverage in GTEx v8 arteries

Protocol for [#15](https://github.com/PyRverse/saturna/issues/15).
Freeze this plan in a separate PR before any fitting. Only input checks
belong in that PR. The [GSE172421 comparison](../gse172421/README.md)
had no empirical discoveries. Here we compare two related tissues to limit
broad shifts while allowing tissue-specific usage differences. Sixteen
distinct donors per group give 30 residual degrees of freedom. Neither
choice guarantees empirical BH values near 0.05.

## Pin the public inputs

Use the GTEx Consortium's [v8 release](https://gtexportal.org/home/datasets/)
and cite the [GTEx atlas](https://doi.org/10.1126/science.aaz1776).
Fetch the RSEM transcript expected counts and sample attributes in a new
external directory. Allow space for a 4.67 GB compressed matrix. Verify
both files before reading. Keep participant-level inputs and sample lists
outside Git. Check redistribution terms before sharing derived results.

```sh
base=https://storage.googleapis.com/adult-gtex
curl -fL "$base/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RSEMv1.3.0_transcript_expected_count.gct.gz?generation=1679335724774603" -o counts.gz
curl -fL "$base/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt?generation=1702051510323122" -o samples.txt
sha256sum -c <<'HASHES'
79542dae769a228ec48665a001c9f22681a934e5f778e69f4b8945bf16cc0324  counts.gz
74f6ab4c34ed2648d708a0ae6e6dff324f6c86ea723ae7d1c37d76f5221148f0  samples.txt
HASHES
```

## Construct one fixed contrast

1. Read the GCT header after the first two lines. Expect 199,324 transcripts
   and 17,382 samples. Join sample columns to `SAMPID` by exact match.
   Use `SMTSD` equal to `Artery - Aorta` first, then `Artery - Tibial`.
   Within each tissue sort ascending by SHA-256 of the UTF-8 sample ID
   without a newline (break ties by ID). Take the first 16 per group,
   skipping any donor already selected in either group. The donor key is
   the first two hyphen-separated fields. Stop on insufficient donors.
2. Use the original fractional expected counts and versioned
   `transcript_id`, `gene_id` columns. Require unique transcripts, one
   nonempty gene per transcript and finite nonnegative counts. Keep rows
   with at least 10 counts in at least 16 of the 32 libraries, irrespective
   of tissue. Sum these rows per gene and sample. Require two or more rows
   per gene and totals of at least 20 in every sample.
3. Divide each retained count by its gene total for filtering only. Drop
   the whole gene if any transcript has a usage range (max minus min)
   at most 1e-10 in **both** tissues. Preserve GCT row order. Record
   exclusions with the first failed rule. Require at least 500 tests.
4. Write unquoted comma-separated UTF-8 files with LF including the last
   line. In `counts.csv` write both ID columns followed by the 32 sample
   IDs in selection order. Preserve the original count strings. In
   `design.csv` write `sample_id,intercept,tibial` in the same order,
   with integer intercept 1 and tissue indicator 0 then 1. Both tools
   must read the same files and verify identical numeric inputs.

Input-only verification retained 55,551 expressed rows before gene filters
and 46,895 transcripts from 10,089 genes afterward. Stop on a mismatch.

```sh
sha256sum -c <<'HASHES'
84257317ae2752ba75a112fc909fbf989f5617b8878430dfd7c0db7de336ee2c  counts.csv
fe7a3a82581ff81a30571017f1ab0d8dea3781d1e53f7b635de6ff33b3a2bc87  design.csv
HASHES
```

## Regular-only screen after protocol merge

Use Saturna at commit `273ef1ecf963` with `empirical=False`, independent
bulk fits, nonrobust moderation without a trend and contrast (0, 1).
For regular two-sided p and moderated statistic t, use
`z = sign(t) * qnorm(p / 2)`. Compute the type-7 interquartile range of
finite z with |z| < 10 divided by `2 * qnorm(0.75)`. Require at least
500 such z and a positive scale below 1.3. This heuristic screens for
central inflation before fitting either empirical null. Archive the scale,
counts and regular results. If the screen fails, report it and stop.
No resampling, alternative tissues, threshold changes or second attempts
based on the observed statistics.

For either tool, a failed fit, dropped test, nonfinite estimate, absolute
coefficient above 30 or dispersion above 1e6 fails the comparison. Record
affected IDs and diagnostics. Never remove these genes and refit. Keep
coverage open if either stage cannot run.

## Comparison and decision rule

On a passing screen, run both tools with empirical correction enabled
on the complete frozen family. Use R 4.6.1, satuRn 1.20.0, limma 3.68.4
and locfdr 1.1.8 with the same design, moderation and contrast. Recover
the two-stage fitted null as in [the reference script](../gse172421/satuRn.R).
Record revisions, runtime versions, BLAS, session information, warnings,
input and output hashes. Keep the original GSE172421 budgets so a new
dataset cannot relax the comparison.

- Require identical ordered transcript and gene IDs. For each value require
  `abs(Python - R) <= atol + rtol * abs(R)`. Use (2e-10, 2e-8) for
  coefficients, dispersion, residual df, prior df and variance, posterior
  variance, contrast estimate, standard error, moderated df and t, regular p and BH.
  Use (3e-8, 3e-6) for empirical p and BH. Require absolute differences
  strictly below 1e-5 for null location and scale separately.
- Apply BH across all retained transcripts separately for regular and
  empirical p-values. Require identical rejection sets at BH < 0.05
  in each family. Compare unrounded values.
- Coverage requires at least one **R empirical BH** in [0.045, 0.05)
  and at least one in [0.05, 0.055]. Report both counts, nearest values
  and distances on each side, all tied IDs, discoveries and discordances.
  An empty interval leaves #15 open even with perfect numerical agreement.
- Publish a summary and machine-readable diagnostics with maxima, every
  failing ID and all failed criteria. Report numerical agreement and
  coverage separately. A failed gate must give a nonzero exit status.

This measures agreement for one selected contrast. Tissue composition,
donor differences and technical effects can contribute. The screen
conditions on regular results, so this cannot establish FDR control,
biological truth or general calibration.

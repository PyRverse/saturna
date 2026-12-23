# False calls on real data

[benchmarks/null](../null/README.md) counts false calls in simulated data. This study does the
same with real ones: samples of one tissue are split at random into two groups. The groups
do not differ on purpose, so every call is counted as a false one. Real samples bring what the
simulation lacks: genes that vary together, outlying samples, and differences in sample quality
or cell composition.

## Protocol

Written on 2026-12-23 before the first run. A pilot with 50 splits into 3 against 3 samples of
24 other heart donors had been done with an older version (docs/support.md, Small studies).

**Data.** RSEM expected transcript counts of GTEx v8, tissue "Heart - Left Ventricle", samples
with an RNA integrity number of at least 7. These are 250 samples from 250 donors. The inputs and
their digests are those of [benchmarks/gtex-v8](../gtex-v8/README.md#pin-the-public-inputs).
Sample IDs and counts stay outside Git.

**Splits.** 5 against 5 and 10 against 10 samples, 200 splits each. Split i draws its samples
without replacement from the sorted sample IDs with
`numpy.random.default_rng([20261223, samples per group, i])`; the first half is group a. Splits
share samples, so they are not fully independent, and the intervals are approximate.
No batch or quality measure is used, neither for drawing nor in the model.

**Analysis and measures.** The same as in benchmarks/null: `filter_transcripts` by group, `fit_dtu`
with `~ group`, `test_dtu`, all with defaults; the share of p-values below 0.05, 0.01 and 0.001,
the share of splits with a call at FDR 0.05, the mean and largest number of calls, for regular and
empirical values. The rules for calling something an excess are the same too. No split is replaced
or left out.

**Additional figures.** The number of calls has a long tail in real data, so quartiles of the
calls per split are given as well, and the rank correlation between the width of the fitted
null and the number of regular calls.

**Repeat in R.** satuRn 1.22.0 (Bioconductor 3.24) analyses the first 5 splits of each size from
the same counts, with the script of benchmarks/null. For `divergent="satuRn"`:

1. `filterByExpr` keeps the same transcripts;
2. regular p-values agree within 2e-10 + 2e-8 x |R| and are missing in the same places;
3. the null location and scale agree within 1e-5;
4. regular and empirical calls at 0.05 are the same.

Two named differences of docs/support.md can touch a split. Transcripts with the status
`partially_estimable`, `contrast_not_estimable` or `too_few_samples` (S3, S4) are left out
of 2. If a split has transcripts with zero dispersion and its residual degrees of freedom are
unequal, the variance prior differs on purpose (S5). For such a split, 2 and 3 are reported and
are no criteria; 1 and 4 stay. The default mode, which refits runaway transcripts, is compared too.
Its calls that differ from satuRn's are listed and are no criterion.

## Run

`$work` holds counts.gz and samples.txt as described in benchmarks/gtex-v8.

```bash
python benchmarks/null-gtex/run.py prepare "$work"
python benchmarks/null-gtex/run.py split "$work" reports/latest/null-gtex
python benchmarks/null-gtex/run.py export "$work" "$work/r"
Rscript --vanilla benchmarks/null/satuRn.R "$work/r"
python benchmarks/null-gtex/run.py compare "$work" "$work/r" reports/latest/null-gtex
```

`split --size 5` runs one size only, so that both can run at the same time. `report` then joins
them. `export` and `compare` take `--only 10-34` for other splits than those planned. The
[results](results.md) are in a separate file.

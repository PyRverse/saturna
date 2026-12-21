# GTEx skin comparison, 2026-12-21

[Protocol](README.md) frozen in PR #20 at b8da996 before the first model fit.
The Saturna runtime is unchanged from 78f7377. See the
[comparison report](../../reports/validated/gtex-skin-2026-12-21.json)
for per-quantity errors, thresholds, failed IDs and nearest adjusted values.

## Independent donors and regular screen

The GTEx Consortium provided the open-access v8 inputs through the
[GTEx Portal](https://gtexportal.org/). We thank the donors and their
families. See the [GTEx atlas](https://doi.org/10.1126/science.aaz1776).
The input checker removed 139,239 low-expression rows, 6,985 without
another qualifying isoform and 2,238 for low gene totals. No remaining
gene failed the within-site range check. R and Python read the same
50,862 × 48 matrix of doubles, verified against [hashes.json](hashes.json).

All 50,862 z values entered the [regular screen](archive/screen.json).
It passed at 1.256020858 (required below 1.3). Two runs gave identical
regular CSV and JSON files. R independently reproduced the scale and
334 regular calls, with BH differences at most 2.23e-16 on the same
regular p-values. Only then did we fit the two empirical nulls.

## Full comparison failed

The two tools agreed on every rejection at BH < 0.05, including the one
empirical discovery, ENST00000469435.1. **Both coverage intervals were
empty.** The nearest R empirical BH below 0.05 was 0.044551404, outside
[0.045, 0.05). Five transcripts tied at 0.097248379 above the threshold,
outside [0.05, 0.055]. The report lists all tied IDs and distances.
[Issue #15](https://github.com/PyRverse/saturna/issues/15) remains open.

| Quantity | Saturna | satuRn |
| --- | ---: | ---: |
| Fitted null location | 0.058702925 | 0.058702935 |
| Fitted null scale | 1.250356207 | 1.250356862 |
| Regular / empirical rejections | 334 / 1 | 334 / 1 |
| Closest empirical BH below 0.05 | 0.044550815 | 0.044551404 |
| Closest empirical BH above 0.05 | 0.097247347 | 0.097248379 |

**Empirical BH failed the numerical budget** for 1,507 of 50,862 values.
The maximum absolute error was 3.441e-6 and the maximum ratio of error to
allowed error was 3.597. All fits were finite and passed the coefficient
and dispersion guards. The regular quantities, prior, null parameters and
unadjusted empirical p-values passed their original budgets. Each tool's
BH values agree with an independent adjustment of its own probabilities.
Replaying Saturna's formula with the R null and R statistics reproduced
R empirical p-values within 1.28e-15. This diagnostic leaves the original
failure intact. No model warnings were recorded.

## Reproduce

Use the [input instructions](README.md#rebuild-outside-git) first.
From the Git checkout, use Python 3.11 with the development dependencies.
The R step requires the pinned packages, SummarizedExperiment and jsonlite.
Python reads the committed reference without invoking R.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:. LC_ALL=C
out=reports/latest/gtex-skin
python benchmarks/gtex-skin/regular_skin.py --input "$work" --output "$out"
```

Stop if the screen exits nonzero. On a pass, optionally regenerate the
reference and compare it with the archive before running the Python check.

```sh
Rscript --vanilla benchmarks/gtex-skin/satuRn.R "$work" "$out"
gzip -dc benchmarks/gtex-skin/archive/results.csv.gz | cmp - "$out/results.csv"
python benchmarks/gtex-skin/compare_skin.py --input "$work" --output "$out"
```

The comparison exits 1 for the retained failures.
The [reference session](archive/runtime.json) includes the uncompressed R
table digest, fitted nulls and warnings. The Python run used NumPy with
scipy-openblas 0.3.31.188.0 on Linux. The three compressed tables stay
in Git and are excluded from distributions. The original artery and
GSE172421 reports remain unchanged.

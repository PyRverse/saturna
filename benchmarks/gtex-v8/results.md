# GTEx v8 regular screen failed, 2026-12-20

The [protocol](README.md) merged in PR #18 before fitting. The central
scale was **1.462261083**, above the prespecified limit of 1.3. The screen
exited 1. We stopped before fitting either empirical null or running
satuRn. Empirical BH coverage and agreement remain unknown. The 1,618
regular BH rejections at 0.05 cannot answer the empirical question.

## Reproduce from a Git checkout

Download and verify the two GTEx files as in the protocol. Set `work`
to their external directory. Run from the repository root with development
dependencies installed, GNU cut, gzip and Python 3.11.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:.
python benchmarks/gtex-v8/prepare.py "$work"
python benchmarks/gtex-v8/screen.py "$work" reports/latest/gtex-v8
```

The second command intentionally exits 1 for these data. It writes
`screen.json` and `regular.csv`. Use `python -m pytest -q tests/test_gtex.py`
to replay the archived calculation without downloading counts.

## Input and result checks

The GTEx Consortium provided the open-access v8 data through the
[GTEx Portal](https://gtexportal.org/). We thank the donors and their
families. See the [GTEx atlas](https://doi.org/10.1126/science.aaz1776).
Only transcript-level summaries and exclusions are archived.

Two input preparations gave identical counts and design files. In order,
143,773 rows failed expression, 6,486 lacked another retained isoform,
2,168 failed the gene total minimum and two failed the usage range check.
The [exclusion table](archive/excluded.csv.gz) has uncompressed SHA-256
`23d568b33ec290182e90ea5e8e91dd4defeacabdd26ad79390f7c0524e512b3b`.
R 4.6.1 and Python read identical count doubles, verified by hashing
little-endian binary64 values in row order.

All 46,895 regular tests in 10,089 genes were finite and passed the
coefficient and dispersion guards. All z values entered the scale estimate.
R 4.6.1 independently recovered 1.462261083147689 from the archived
regular p-values and t statistics with `IQR(z)/(2*qnorm(0.75))`.
R's BH adjustment differed by at most 2.23e-16. These are arithmetic
checks on Saturna output. No reference model was fitted.

The [screen record](archive/screen.json) includes package versions and
the uncompressed digest of [regular results](archive/regular.csv.gz).
Both compressed tables stay in Git and are excluded from distributions.
The run used Linux, NumPy scipy-openblas 0.3.31.188.0 and Saturna
0.1.0rc1 at 2d7ab93 (runtime unchanged from 273ef1ecf963).
The first CSV read emitted a pandas deprecation warning for
`float_precision`. Reading strings and converting to float preserved the
count digest. No model warnings were recorded.

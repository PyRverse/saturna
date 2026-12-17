# Saturna 0.1.0rc1 release evidence and sign-off

Scope: independent bulk transcript usage with quasi-binomial fits, nonrobust
limma moderation, moderated tests, BH and empirical calibration, compared with
satuRn 1.20.0 (R 4.6.1, limma 3.68.4, locfdr 1.1.8). This document closes
milestone issue #7. It does not publish anything: no Git tag, no PyPI upload
and no GitHub release. Publishing is a separate maintainer decision.

## Prerequisites

| Issue | Evidence | Merged PR | Merge commit |
| --- | --- | --- | --- |
| #2 Pasilla benchmark | [docs/realdata.md](realdata.md), [benchmarks/pasilla](../benchmarks/pasilla) | [#1](https://github.com/PyRverse/saturna/pull/1) | 68527659c06f7cefaef760597d559a73bd674d3e |
| #3 Second dataset protocol | [benchmarks/gse172421/README.md](../benchmarks/gse172421/README.md), check.R | [#9](https://github.com/PyRverse/saturna/pull/9) | 9a70bd3fdeb7f2f7887a645021eb32875fda8c3a |
| #4 GSE172421 benchmark | [benchmarks/gse172421](../benchmarks/gse172421), archived report below | [#16](https://github.com/PyRverse/saturna/pull/16) | c98d2eaa74634db6a6cbae97b381a63fe53dacaf |
| #5 Controlled mixtures | [benchmarks/mixtures/README.md](../benchmarks/mixtures/README.md), tests/test_mixtures.py | [#11](https://github.com/PyRverse/saturna/pull/11), [#14](https://github.com/PyRverse/saturna/pull/14) | 00115c3c7744be0e4d8ba1d0b5de92d912d7f688, 10b7116d730dead1e22bfb900ae7ee457a2a4901 |
| #6 Installed distributions | scripts/check_distributions.{py,sh}, scripts/check_installed.py, CI | [#8](https://github.com/PyRverse/saturna/pull/8) | 62e6884b9520ea8988eca1736d7b2f9d2632f370 |
| #10 Mixture BH deviations | benchmarks/mixtures/trace.py and trace.csv, [known limitations](support.md#known-limitations) | [#12](https://github.com/PyRverse/saturna/pull/12), [#13](https://github.com/PyRverse/saturna/pull/13) | 0059d66b3a7f3ae6572b1e8fefa58eb5f8018cea, 074807517725cbe3169ad39b61fdd6e18ba71a9a |

All six issues are closed. [#15](https://github.com/PyRverse/saturna/issues/15)
(a new protocol for real-data empirical coverage) is open and does not block
this release candidate.

## Validation reports

| Evidence | Human-readable | Machine-readable |
| --- | --- | --- |
| Synthetic parity (51 comparisons) | [parity.md](../reports/validated/parity.md) | [parity.json](../reports/validated/parity.json) |
| Pasilla, original archive | [pasilla.md](../reports/validated/pasilla.md) | [pasilla.json](../reports/validated/pasilla.json) |
| Pasilla, current gate | [pasilla-gate-2026-12-16.md](../reports/validated/pasilla-gate-2026-12-16.md) | [pasilla-gate-2026-12-16.json](../reports/validated/pasilla-gate-2026-12-16.json) |
| GSE172421 | [gse172421-2026-12-17.md](../reports/validated/gse172421-2026-12-17.md) | [gse172421-2026-12-17.json](../reports/validated/gse172421-2026-12-17.json) |
| Controlled mixtures | [mixtures README](../benchmarks/mixtures/README.md) | [replicates.csv](../benchmarks/mixtures/replicates.csv), [trace.csv](../benchmarks/mixtures/trace.csv) |

The archived reports record `saturna 0.1.0a1`, the version that produced them.
They are kept unchanged because they are evidence of specific runs. Runtime
statistics code has not changed since they were produced; only version metadata
and documentation changed for this release candidate. Fresh runs of the
commands below write to reports/latest/ and report 0.1.0rc1.

## Discrepancies, failures and exclusions

None of these is an open correctness defect in the supported workflow. Each
is a documented difference from satuRn or a gap in evidence. No runtime change
was made to remove any of them, and every original failing criterion is kept.

1. **Pasilla D2, original criterion failed.** 386 of 10,003 empirical p-values
   are outside 3e-8 + 3e-6 relative in the current Linux run (364 in the
   original archive), maximum absolute error 5.06e-7, maximum relative error
   1.11e-5. The cause is the fitted empirical null, not the formula: with
   satuRn's null, Saturna reproduces satuRn's empirical p-values to 3.7e-14
   relative. All regular quantities and all calls agree (293 regular, 0
   empirical at 0.05).
2. **Pasilla post hoc gate.** The regression gate replaces the failed
   empirical tolerance with checks chosen after the archived run: null
   parameters within 1e-5, equal likelihood within 1e-8, formula replay, and
   post hoc ceilings of 1e-6 absolute and 2e-5 relative on returned empirical
   p-values. It passes. It is labeled post hoc in the code and reports.
3. **Pasilla D1 exclusion.** 52 genes whose transcripts were quantified
   identically are excluded. Saturna rejects them as zero-dispersion models;
   satuRn fits them, and they change the moderation prior for all others.
4. **Mixture BH limitation (#10).** Four empirical BH values in 72 simulated
   replicates fall outside 3e-8 + 3e-6 relative (absolute 1.16e-6 to
   1.56e-6). All p-values and all 43,200 decisions agree. The cause is where
   R's locmle stops (2.9e-7 to 4.5e-7 from the exact moment root), amplified
   by 600/rank in BH.
5. **GSE172421 protocol failed (#4).** Saturna rejects CHM13_T0016629 and
   CHM13_T0062381 as non-converged; satuRn returns divergent fits for them
   (coefficients near −1e15) without a warning. In a post hoc run without
   those two genes, all regular quantities, the prior and all 3,458 regular
   decisions match. 11,947 empirical p-values fall outside tolerance (maximum
   relative error 2.03e-5), the same null-fit pattern as D2.
6. **Empirical coverage open (#15).** Neither real dataset produced an
   empirical call (lowest empirical BH 0.9915 for Pasilla, 0.99999 for
   GSE172421). Empirical decisions near 0.05 are tested only in the
   controlled mixtures.

See [support.md](support.md#known-limitations) and
[realdata.md](realdata.md) for details, and
[support.md](support.md#outside-this-release) for features outside this release.

## Tested revision and environment

Base revision: c98d2eaa74634db6a6cbae97b381a63fe53dacaf (main after PR #16);
the release candidate is this PR's head on top of it.

Local verification on Linux, Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1,
pandas 3.1.2, `OPENBLAS_NUM_THREADS=1`, with the version set to 0.1.0rc1:

| Command | Result |
| --- | --- |
| `python -m pytest -q` | 82 passed |
| `python -m ruff check .` | passed |
| `python scripts/parity_report.py --output reports/latest` | PASS, 51 comparisons |
| `python benchmarks/pasilla/compare.py --output reports/latest/pasilla` | gate PASS (exit 0); original criterion FAIL, 386 outside, max abs 5.06e-7 |
| `python examples/bulk_dtu.py` | completed |
| `python -m build --no-isolation` | saturna-0.1.0rc1.tar.gz (about 2.7 MB) and saturna-0.1.0rc1-py3-none-any.whl (31 KB) |
| `python scripts/check_distributions.py` | verified 93 source and 11 wheel files |
| `bash scripts/check_distributions.sh` (offline wheel cache) | wheel and sdist each installed in a new venv: `pip check` clean, 720 transcript comparisons passed, version 0.1.0rc1 |
| README quickstart and examples/bulk_dtu.py from each clean venv | completed with the installed package (not the checkout), empirical null location 0.01920, scale 1.14719 |

GSE172421 was not rerun here. It needs the external inputs (about 4 GB), and
neither the code nor the reference changed since PR #16. Its two compare.py
runs were byte-identical.

GitHub Actions on main at c98d2ea ([run 50076752223](https://github.com/PyRverse/saturna/actions/runs/50076752223)),
all three check runs successful:

| Job | Dependencies | Result |
| --- | --- | --- |
| test (3.11) | numpy 2.4.6, scipy 1.17.1, pandas 3.1.2 | 82 passed, 51 parity, Pasilla gate PASS, 91 source and 11 wheel files, wheel and sdist 720 comparisons |
| test (3.13) | numpy 2.5.5, scipy 1.18.1, pandas 3.1.2 | same |
| minimum-dependencies (3.11) | numpy 1.26.0, scipy 1.12.0, pandas 2.1.0 | 82 passed, 91 source and 11 wheel files, wheel and sdist 720 comparisons |

The CI on this PR's head must also pass before merging.

## Review and sign-off

The repository ruleset for main requires a pull request and resolved review
threads, with zero required approvals. Under that policy the maintainer
reviews and merges this PR. **No independent reviewer has approved this
release candidate or its prerequisites.** Issue #7 asked for independent
review of the discrepancies; that review has not happened. The maintainer
accepted the items above as documented limitations on 2026-12-17. Merging
this PR records the maintainer's sign-off. It is not independent approval.

# Saturna

**Differential transcript usage in native Python.** Saturna fits quasi-binomial
models to transcript count matrices, moderates dispersion across transcripts,
and tests numeric contrasts. The name is a short, pronounceable nod to satuRn.

Version **0.1.0rc2** is a release candidate for **independent bulk samples**. It runs
without R.

## What works and what is missing

Saturna is an independent port. The authors of satuRn did not make it and have not
endorsed it. It follows **satuRn 1.20.0** (Bioconductor 3.23).

- **Works:** quasi-binomial fits, moderated tests, BH and empirical correction for
  design matrices or formulas and one or several contrasts. Every transcript gets a
  status, and one that cannot be fitted no longer stops the run. There is a filter with
  edgeR's `filterByExpr` rule, usage and diagnostic plots, and SciPy sparse input. (The
  status, formulas, several contrasts, matching by name, filter, plots and sparse input are
  newer than 0.1.0rc2; see the
  [changelog](https://github.com/PyRverse/saturna/blob/main/CHANGELOG.md).)
- **Missing:** stage-wise testing and R containers.
- **Not supported:** single cells, until tested with several donors, repeated measures and
  any other samples that are not independent.
- **False calls:** in [3,000 simulated
  studies](https://github.com/PyRverse/saturna/blob/main/benchmarks/null/results.md) without any
  difference, regular p-values were too small. With 10 against 10 samples, 11% to 13% of the
  studies had a false call at a regular FDR of 0.05, where at most 5% is right. Empirical
  results had no excess (at most 2.4%). satuRn made the same calls in the 120 studies
  repeated in R. Prefer `empirical_fdr`.
- **Small studies:** results from a few samples per group need care. In a pilot of 50
  random 3-against-3 splits of heart samples from 24 donors, where no difference is
  expected, the share of regular p-values below 0.05 ranged from 0.02 to 0.21 between
  splits. At FDR 0.05 there was at least one false call in 1 of 50 splits with regular
  and 2 of 50 with empirical values. satuRn made the same calls. This was a pilot with
  0.1.0rc2, not proof of error control. Others report that satuRn finds very little below 10 samples
  per group.
- **Agreement with R** is numerical and covers the tested data only. Empirical p-values
  fail their strict limit on real data. There has been no independent statistical
  review.

Start with the [tutorial](https://github.com/PyRverse/saturna/blob/main/docs/tutorial.md): a
bulk study from the count table to a figure, and satuRn's vignette in both languages. See
[Coming from satuRn](https://github.com/PyRverse/saturna/blob/main/docs/coming-from-r.md)
for a function table and [how results are judged against
R](https://github.com/PyRverse/saturna/blob/main/docs/acceptance.md).

## Install

Python 3.11 or newer is required.

```bash
python -m pip install saturna==0.1.0rc2
```

## Quickstart

This example simulates 300 genes with two transcripts each. The first 30 genes
switch transcripts between conditions.

```python
import numpy as np
import pandas as pd
from saturna import fit_dtu, test_dtu

rng = np.random.default_rng(1)
condition = np.repeat([0, 1], 4)
usage = np.full((300, 8), 0.5)
usage[:30, condition == 1] = 0.8
total = rng.integers(200, 1000, size=(300, 8))
first = rng.binomial(total, rng.beta(50 * usage, 50 * (1 - usage)))

genes = [f"gene{i}" for i in range(300)]
transcripts = [f"{g}.{k}" for k in "ab" for g in genes]
counts = pd.DataFrame(np.vstack([first, total - first]), index=transcripts)
design = pd.DataFrame({"intercept": 1.0, "treated": condition})

fit = fit_dtu(counts, genes * 2, design)
result = test_dtu(fit, [0, 1])
print(result.sort_values("pvalue").head())
print(result.attrs["empirical_null"])
```

Rows are transcripts and columns are samples. The design has one row per sample;
include an intercept column yourself. If both sides have names, samples and transcripts
are matched by name. `dtu(counts, gene_ids, design, contrast)` combines fitting and testing.

The result contains the contrast estimate (natural-log odds), standard error,
posterior degrees of freedom, moderated t statistic, regular p-value and BH FDR,
empirical p-value and FDR, and a status. Empirical correction runs automatically with
at least 500 valid tests. Below that threshold, or if it fails, it warns and leaves the
empirical columns missing; use `empirical=False` for regular tests only.

A transcript that cannot be tested has missing values and a status such as `no_reads`
or `single_transcript`. `fit_dtu(..., on_failure="raise")` stops at the first problem
instead.

### Filter and plots

These are newer than 0.1.0rc2 too. Plots need matplotlib (`python -m pip install -e
".[plot]"`). This continues the example above:

```python
from saturna import filter_transcripts, plot_dtu, plot_empirical_null

gene_ids = pd.Series(genes * 2, index=transcripts)
group = np.where(condition == 1, "treated", "control")

keep = filter_transcripts(counts, group=group)
fit = fit_dtu(counts[keep], gene_ids[keep], design)
result = test_dtu(fit, [0, 1])
plot_empirical_null(result)
figure = plot_dtu(counts[keep], fit, result, group, top=6)
```

### Formulas and several contrasts

This part is newer than 0.1.0rc2 and works from a source checkout. Formulas need the extra
package formulaic (`python -m pip install -e ".[formula]"`). `samples` is a DataFrame with
one row per sample. It continues the example above, with made-up groups A, B and C:

```python
samples = pd.DataFrame({"group": list("AAABBBCC"), "batch": list("xyxyxyxy")})
fit = fit_dtu(counts, gene_ids, "~ group + batch", samples=samples)
print(fit.coefficient_names, fit.reference_levels)
tables = test_dtu(fit, {"B vs A": "groupB", "C vs B": "groupC - groupB"})
print(tables["C vs B"].head())
```

Columns are named as in R. Text categories are sorted, and the first one is the reference;
use `pandas.Categorical` to choose another. See
[formulas](https://github.com/PyRverse/saturna/blob/main/docs/support.md#formulas) and
[contrasts](https://github.com/PyRverse/saturna/blob/main/docs/support.md#contrasts).

Supported: dense or sparse numeric counts, numeric designs or formulas, continuous covariates,
nonrobust moderation without a trend, and the two-stage central
empirical-null likelihood. Robust and trended moderation, quantification and the
features listed as missing above are outside this release. See the
[support matrix](https://github.com/PyRverse/saturna/blob/main/docs/support.md) and
[methods](https://github.com/PyRverse/saturna/blob/main/docs/methods.md).

## Development

From a source checkout:

```bash
python -m pip install -e ".[dev]"
python -m pytest
python -m ruff check .
python scripts/parity_report.py --output reports/latest
python examples/bulk_dtu.py
python -m build
```

Tests compare against checked-in R outputs without requiring R. The [reference
instructions](https://github.com/PyRverse/saturna/blob/main/reference/README.md) explain regeneration.

Two [real-data benchmarks](https://github.com/PyRverse/saturna/blob/main/docs/realdata.md) compare Saturna with satuRn.
On the pasilla knockdown experiment (10,003 transcripts, 7 independent bulk
samples), fit and regular-test outputs agree to within 7.9e-11 relative error,
and calls at FDR 0.05 are identical (293 transcripts). Empirical p-values differ
by up to 1.1e-5 relative, because the independent empirical-null optimizer stops
at a slightly different point. This fails the original empirical tolerance; a
documented post hoc gate passes. Run it with
`python benchmarks/pasilla/compare.py`. The second benchmark (GSE172421,
46,688 transcripts, six cultures) fails its frozen protocol, because Saturna rejected
two divergent fits that satuRn returns. Saturna now refits them by default. Neither
dataset produced empirical calls.
On a later [GTEx heart contrast](https://github.com/PyRverse/saturna/blob/main/benchmarks/gtex-sequence/results.md) both tools
made the same 270 empirical calls, with 49 values within 10% of the 0.05
threshold, but 4,379 empirical BH values exceeded the numerical tolerance. See
the [known limitations](https://github.com/PyRverse/saturna/blob/main/docs/support.md#known-limitations) and the
[release notes](https://github.com/PyRverse/saturna/blob/main/docs/release-0.1.0rc2.md). The [provenance and
license audit](https://github.com/PyRverse/saturna/blob/main/docs/provenance.md) identify exact upstream sources and the separate
empirical optimizer. [NOTICE.md](https://github.com/PyRverse/saturna/blob/main/NOTICE.md) retains author and license notices.

Saturna is distributed under **GPL-3.0-or-later**. Please credit the original
[satuRn method and package](https://doi.org/10.18129/B9.bioc.satuRn) and
[limma](https://doi.org/10.18129/B9.bioc.limma) when using this work.

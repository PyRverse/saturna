# Saturna

**Differential transcript usage in native Python.** Saturna fits quasi-binomial
models to transcript count matrices, moderates dispersion across transcripts,
and tests numeric contrasts. The name is a short, pronounceable nod to satuRn.

Version **0.1.0rc2** is a release candidate for **independent bulk samples**:
quasi-binomial fits, moderated tests, BH and empirical calibration. It
reproduces a documented subset of satuRn 1.20.0 and runs without R. Genuine
R-generated fixtures cover model fitting, equal and unequal residual degrees of
freedom, covariates, moderation, and empirical-null correction. This is a port
with a bounded support contract, not a drop-in replacement for the entire R
package. It has had no independent statistical review.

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
include an intercept column yourself. DataFrame labels must match in order.
`dtu(counts, gene_ids, design, contrast)` combines fitting and testing.

The result contains the contrast estimate (natural-log odds), standard error,
posterior degrees of freedom, moderated t statistic, regular p-value and BH FDR,
and empirical p-value and FDR. Empirical correction runs automatically with at
least 500 valid tests. Below that threshold it warns and leaves empirical columns
missing; use `empirical=False` to explicitly request regular tests only.

Supported: dense numeric counts, at least two transcripts per gene, full-rank
numeric designs, continuous covariates, one numeric contrast per call, nonrobust
moderation without a trend, and the two-stage central empirical-null likelihood.
Single-cell inference, repeated-measure correlation, robust/trend moderation,
stageR, sparse or delayed arrays, formulas, quantification, and plotting are outside
this release. See the [support matrix](https://github.com/PyRverse/saturna/blob/main/docs/support.md) and [methods](https://github.com/PyRverse/saturna/blob/main/docs/methods.md).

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
documented post hoc gate passes. Genes whose transcripts quantified identically
must be filtered before using Saturna. Run it with
`python benchmarks/pasilla/compare.py`. The second benchmark (GSE172421,
46,688 transcripts, six cultures) fails its frozen protocol: Saturna rejects two
divergent fits that satuRn returns. Neither dataset produced empirical calls.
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

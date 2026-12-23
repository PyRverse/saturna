# Saturna

Saturna tests **differential transcript usage** in Python: whether a gene's reads are shared
differently among its transcripts between groups of samples. It fits quasi-binomial models to a
table of transcript counts, moderates the variances across transcripts and tests contrasts. It
is an independent port of the R package satuRn 1.20.0 and runs without R. The authors of satuRn
did not make it and have not endorsed it.

Version **0.2.0rc1** is a release candidate for **independent bulk samples**. It has formulas,
several contrasts, a filter, two-stage tests of genes and transcripts, plots, sparse counts and
a status for every transcript. None of these is in 0.1.0rc2.

## What is missing

- **Single cells** are not supported until tested with several donors, and neither are repeated
  measures or any other samples that are not independent.
- R containers such as SummarizedExperiment, and import of quantifier output.
- Robust and trended moderation, weights, offsets, random effects and tests of several
  coefficients at once.
- An independent statistical review. None has taken place.

## False calls and small studies

**Treat single calls from a few samples per group with care.** Two studies counted calls at FDR
0.05 where nothing differs, so at most 5% of the data sets should have one:

| | Regular `fdr` | `empirical_fdr` |
| --- | --- | --- |
| [3,000 simulated data sets](https://github.com/PyRverse/saturna/blob/main/benchmarks/null/results.md), 3 to 10 samples per group | 4% to 13% | 1% to 2% |
| [400 random splits of real heart samples](https://github.com/PyRverse/saturna/blob/main/benchmarks/null-gtex/results.md), 5 and 10 per group | 5% and 9% | 6% and 8% |

- Decide before looking at the results which of the two you use. In one real split the regular
  values gave 1,411 false calls and the empirical ones none.
- Look at `plot_empirical_null(result)`. Nearly all false empirical calls on real samples came
  from splits whose fitted null was narrower than 1.
- satuRn made the same calls wherever it was run on the same data.
- Others report that satuRn finds very little below 10 samples per group.

## Install

Python 3.11 or newer is required. Until 0.2.0rc1 is released, install it from a source checkout.
Formulas and plots need the extras in brackets:

```bash
git clone https://github.com/PyRverse/saturna
python -m pip install "./saturna[formula,plot]"
```

`python -m pip install saturna==0.1.0rc2` installs the older version from PyPI. It runs only the
first example below.

## First example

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

Rows are transcripts and columns are samples. The design has one row per sample and includes
the intercept. Tables with names are matched by name.

The result has the estimate (natural-log odds), its standard error, regular p-values and FDR,
empirical p-values and FDR, and a status. The empirical correction needs at least 500 tested
transcripts; with fewer, its columns are missing and a warning says so. A transcript that
cannot be tested has missing values and a status such as `no_reads`.

### Filter, plots and genes

This continues the example. `stage_wise_test` finds genes first and then their
transcripts, as satuRn's guide does with stageR:

```python
from saturna import filter_transcripts, plot_dtu, plot_empirical_null, stage_wise_test

gene_ids = pd.Series(genes * 2, index=transcripts)
group = np.where(condition == 1, "treated", "control")

keep = filter_transcripts(counts, group=group)
fit = fit_dtu(counts[keep], gene_ids[keep], design)
result = test_dtu(fit, [0, 1])
plot_empirical_null(result)
figure = plot_dtu(counts[keep], fit, result, group, top=6)
genes_first = stage_wise_test(result, alpha=0.05)
print(genes_first.attrs["stage_wise"])
```

### Formulas and several contrasts

`samples` has one row per sample, here with made-up groups A, B and C:

```python
samples = pd.DataFrame({"group": list("AAABBBCC"), "batch": list("xyxyxyxy")})
fit = fit_dtu(counts, gene_ids, "~ group + batch", samples=samples)
print(fit.coefficient_names, fit.reference_levels)
tables = test_dtu(fit, {"B vs A": "groupB", "C vs B": "groupC - groupB"})
print(tables["C vs B"].head())
```

Text categories are sorted, and the first one is the reference. Use `pandas.Categorical` to choose
another.

## How well it agrees with R

In every comparison so far, Saturna made the same calls at FDR 0.05 as satuRn, except where two
runaway fits are repaired on purpose. That includes a GTEx heart contrast with 3,113 regular
and 270 empirical calls. The main comparisons were repeated with satuRn 1.22.0 (Bioconductor
3.24) and came out the same. **Empirical values fail their strict numerical limit on real
data**: p-values differ by up to about 1e-6 and FDR values by up to 4e-6, because the null is
fitted by another optimizer. The protocol for GSE172421 failed with 0.1.0rc2. Agreement covers
the tested data on Linux only and does not show that calls are right.

## Documentation

- [Tutorial](https://github.com/PyRverse/saturna/blob/main/docs/tutorial.md): from the count
  table to a figure, and satuRn's guide in both languages
- [Coming from satuRn](https://github.com/PyRverse/saturna/blob/main/docs/coming-from-r.md):
  function table and differences
- [Support and known limitations](https://github.com/PyRverse/saturna/blob/main/docs/support.md)
- [Methods](https://github.com/PyRverse/saturna/blob/main/docs/methods.md)
- [How results are judged against
  R](https://github.com/PyRverse/saturna/blob/main/docs/acceptance.md) and [comparisons on real
  data](https://github.com/PyRverse/saturna/blob/main/docs/realdata.md)
- [Release page](https://github.com/PyRverse/saturna/blob/main/docs/release-0.2.0rc1.md) and
  [changelog](https://github.com/PyRverse/saturna/blob/main/CHANGELOG.md)

## Development

```bash
python -m pip install -e ".[dev]"
python -m pytest
python -m ruff check .
python scripts/parity_report.py --output reports/latest
python benchmarks/pasilla/compare.py
python examples/bulk_dtu.py
python -m build
```

The tests read stored R output and do not need R. The [reference
instructions](https://github.com/PyRverse/saturna/blob/main/reference/README.md) explain how to
make it again.

## License and credit

Saturna is distributed under **GPL-3.0-or-later**. Please cite the original
[satuRn method and package](https://doi.org/10.18129/B9.bioc.satuRn) and
[limma](https://doi.org/10.18129/B9.bioc.limma), and for `stage_wise_test` also
[stageR's paper](https://doi.org/10.1186/s13059-017-1277-0).
[NOTICE.md](https://github.com/PyRverse/saturna/blob/main/NOTICE.md) and the [provenance
record](https://github.com/PyRverse/saturna/blob/main/docs/provenance.md) name every source.

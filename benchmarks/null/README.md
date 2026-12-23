# False calls when nothing differs

Simulated bulk studies in which no transcript differs between the groups. Every call is
then a false one. This is a study of the method as Saturna runs it. That Saturna agrees
with satuRn is checked on a subset.

## Protocol

Written on 2026-12-23 before the first run. A pilot with 50 data sets of another design had
been done with an older version (docs/support.md, Small studies).

**Data.** 500 genes, each with 2 to 5 transcripts, equally likely. Average usage is drawn
from a Dirichlet distribution with parameter 2. Gene totals are negative binomial with
size 5 and a log-normal mean. Each sample has its own depth factor. In every sample, the
usage of a gene varies around the average by a Dirichlet distribution; its precision differs
between genes, and a smaller precision means more variation.

| Setting | Median gene mean | Median precision | SD of log mean, log precision, log depth |
| --- | ---: | ---: | --- |
| `ordinary` | 300 reads | 60 | 1.0, 0.8, 0.2 |
| `noisy` | 60 reads | 20 | 1.0, 1.0, 0.4 |

These settings are choices, not estimates from real data.

**Designs.** 3 against 3, 5 against 5 and 10 against 10 samples. 500 data sets for each
setting and design, 3,000 in all. The seed of data set i is
`numpy.random.default_rng([20261223, setting, samples per group, i])`.

**Analysis.** The documented workflow with its defaults: `filter_transcripts` by group,
`fit_dtu` with `~ group`, `test_dtu` with both regular and empirical results. Data sets
are never replaced. If the empirical null cannot be fitted, the data set counts as one
without empirical results and is reported.

**Measures**, separately for regular and empirical values:

- the share of p-values below 0.05, 0.01 and 0.001: mean over data sets and its standard
  error;
- the share of data sets with at least one call at FDR 0.05, with an exact 95% interval.
  When nothing differs, this share is the false discovery rate and should be at most 0.05;
- the mean and the largest number of calls.

**What is called an excess.** A share of p-values is too large if its mean minus two standard
errors is above the nominal level. The rate of data sets with a call is too large if the
lower end of its interval is above 0.05. Every excess is stated in the report. This is no
pass or fail test of Saturna, because satuRn's method has the same properties.

**Repeat in R.** satuRn 1.20.0 analyses the first 20 data sets of each setting and
design, 120 in all, starting from the same counts after filtering. `filterByExpr` must
keep the same transcripts. In data sets without refitted transcripts the limits are:
regular p-values within 2e-10 + 2e-8 x |R|, the null location and scale within 1e-5, the
same missing values, and identical regular and empirical calls at 0.05. Data sets with
refitted transcripts differ on purpose (S2 in docs/support.md). For them the same limits
apply to `divergent="satuRn"`, and calls that change in the default mode are listed.

## Run

```bash
python benchmarks/null/run.py simulate reports/latest/null
python benchmarks/null/run.py export "$work"
Rscript --vanilla benchmarks/null/satuRn.R "$work"
python benchmarks/null/run.py compare "$work" reports/latest/null
```

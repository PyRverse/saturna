# Supported inputs and intentional boundaries

| Area | In 0.1.0rc2 | Boundary |
| --- | --- | --- |
| Data | Dense transcripts × independent bulk samples | No single-cell claim, sparse matrices, quantifier import, or pseudo-replication |
| Counts | Finite nonnegative numeric values, including fractional estimated counts | Missing, boolean, complex, negative and infinite values rejected |
| Precision | Float64 arithmetic; gene totals at most 2^52 | Unrepresentable integer inputs rejected before casting mixed lists |
| Mapping | One nonmissing gene ID per transcript; at least two transcripts per gene | Single-isoform genes must be filtered by the caller |
| Design | Finite full-rank matrix; numeric covariates and explicit intercept | No formula parser, offsets, weights, random effects, or block correlation |
| Empty gene samples | Removed per gene before fitting, as in satuRn | Retained design must remain full rank with positive residual df |
| Model failure | Actionable exception identifying the transcript | No silent omission or p-values for failed models |
| Degeneracy | Dispersion must exceed 1e-12; condition number at most 1e8 | Perfectly explained/nearly singular models rejected, unlike upstream's permissive behavior |
| Moderation | limma nonrobust, no covariate trend; equal and unequal positive df | Robust, trend and missing-feature moderation not implemented |
| Contrasts | One finite nonzero numeric vector per test_dtu call | Multi-df omnibus tests not implemented; call repeatedly for multiple contrasts |
| Empirical null | Two-stage truncated-normal likelihood, >=500 valid tests | Independent optimizer; degeneracy/nonconvergence raises an error |
| Multiplicity | BH across transcripts within each contrast | No stageR or gene-level confirmatory inference; no correction across contrasts |
| Output | pandas DataFrame in input transcript order | No plotDTU equivalent or R container interoperability |

Empirical correction assumes a usable central null population; 500 is the
upstream eligibility rule, not a guarantee that a dataset satisfies the statistical
assumptions. `empirical=True` requires eligibility and a successful estimate;
`"auto"` skips with a warning only below 500 tests; `False` explicitly disables it.
The optimizer rejects estimates at its numerical bounds (location ±20, standard
deviation 0.02–20) and central samples without spread. It does not silently fall
back to a nominal null when estimation fails.

Input DataFrame sample labels and gene Series indices must match exactly in
order. No automatic sorting or alignment occurs. String conversion must retain
distinct gene IDs, and transcript/coefficient names must remain unique.

Real quantifier output can contain genes whose transcripts received identical
counts in every sample, because the quantifier could not distinguish them.
Their usage is constant, so Saturna rejects them as zero-dispersion models.
Remove such genes first; benchmarks/pasilla/prepare.py shows one rule.
satuRn instead fits them with zero dispersion, and those zeros lower the
moderation prior for every other transcript (see docs/realdata.md, D1).

This release candidate has synthetic numerical parity evidence, controlled
mixture simulations (benchmarks/mixtures/) and two independent-bulk
real-data benchmarks (docs/realdata.md). On pasilla, regular outputs and
calls match satuRn; empirical p-values differ by up to 1.1e-5 relative.
GSE172421 failed its protocol and is described under Known limitations
below. Later GTEx comparisons, including one with 270 empirical calls, are
in docs/realdata.md. This is not comprehensive biological validation, a calibration
study, or a performance claim. Larger and more diverse real datasets
(especially ones with empirical calls), single-cell validation, broader
diagnostic coverage, and upstream-complete parity remain future work.

## Outside this release

These are not implemented or not supported in 0.1.0rc2. Do not rely on
Saturna for them:

- single-cell inference, pseudo-bulk aggregation or pseudo-replication;
- repeated measures, block correlation, random effects, weights or offsets;
- robust or trended limma moderation, missing-feature moderation;
- multi-df omnibus tests, stageR or gene-level confirmatory testing,
  correction across contrasts;
- sparse or delayed arrays, SummarizedExperiment or other R containers,
  formula parsing, quantifier import;
- plotDTU or any plotting;
- empirical decisions within about 1e-6 of a threshold, where the known
  null-fit difference could change a call (see Known limitations);
- statistical calibration or FDR-control guarantees beyond the controlled
  mixture study, and any performance claim.

## Known limitations

**Empirical values on GTEx heart
([#15](https://github.com/PyRverse/saturna/issues/15)).** All 3,113 regular
and 270 empirical calls match satuRn, with 49 R empirical BH values within
10% of 0.05. Still, 1,692 empirical p-values and 4,379 empirical BH values
fall outside the original tolerance (at most 2.0e-6 absolute, 2.96 times the
budget), because the two optimizers stop at slightly different null scales.
The closest value was 2.1e-4 from the threshold. See
[the results](../benchmarks/gtex-sequence/results.md).

**Empirical BH values in controlled mixtures
([#10](https://github.com/PyRverse/saturna/issues/10)).** In the
prespecified comparison in benchmarks/mixtures/ (#5), four empirical BH
values fall outside the original 3e-8 absolute plus 3e-6 relative tolerance,
one each at seeds 64110, 64201, 64209 and 64216 (absolute errors
1.16e-6 to 1.56e-6). All empirical p-values pass their tolerance, and all
43,200 BH decisions at 0.05 (72 replicates of 600 transcripts) agree with
satuRn. benchmarks/mixtures/trace.py shows that each failing value is set
by the transcript's own empirical p-value. When both tools are given the
same null parameters, p-values and BH agree within 1e-12. The difference
comes from where each optimizer stops on the same truncation interval.
R's locmle stops 2.9e-7 to 4.5e-7 from the exact root of the truncated
normal moment equations, Python's SciPy fit 8e-12 to 9.5e-10. The small
p-value difference is multiplied by 600/rank in BH. The original gate and
the failing archived results (benchmarks/mixtures/replicates.csv and
trace.csv) are retained. The maintainer decided on 2026-12-17 to document
this as a known limitation without changing runtime code. The largest
empirical BH difference observed across all 72 replicates was 1.96e-6. This
is an observation on one simulation design, not a guaranteed bound.

**GSE172421 real-data benchmark
([#4](https://github.com/PyRverse/saturna/issues/4)).** The frozen protocol
in benchmarks/gse172421/ fails. Saturna rejects two of 46,688 transcripts,
CHM13_T0016629 and CHM13_T0062381, with "Fitted probabilities reached a
numerical boundary". satuRn 1.20.0 returns divergent fits for both without a
warning, with HCC827 coefficients of −3.07e15 and −5.15e14 and dispersions
of 8.4e17 and 4.5e17. Rejecting a model that has not converged is
Saturna's documented behavior (see Model failure above), so there are no
Saturna statistics to compare under the protocol. A post hoc sensitivity
run, chosen after this failure and not a gate, removed the two genes from
both tools (46,682 transcripts). All coefficients, dispersions, the prior,
moderated statistics, regular p-values and BH matched within the synthetic
tolerances, and all decisions at 0.05 agreed. Empirical p-values failed the
3e-8 + 3e-6 relative tolerance for 11,947 transcripts (maximum absolute
error 1.01e-6, maximum relative error 2.03e-5). This is the same null-fit
pattern as Pasilla discrepancy D2 (docs/realdata.md): with satuRn's null,
Saturna's formula reproduces satuRn within 1.4e-15. Empirical coverage was
uninformative. satuRn made no empirical calls (null scale 1.89), so
empirical decisions near 0.05 remain untested on real data. That gap is
deferred to a new reviewed protocol. The failing protocol result and the
archived report (reports/validated/gse172421-2026-12-17.md) are retained.
The maintainer decided on 2026-12-17 to document this as a known limitation
without changing runtime code.

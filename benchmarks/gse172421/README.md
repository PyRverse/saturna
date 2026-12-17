# Independent bulk DTU protocol for GSE172421

Review this plan before fitting either tool. The goal is to exercise empirical
decisions in a larger transcript family than Pasilla. Six cultures give fewer
replicates than Pasilla. They support a cell-line comparison only.

## Rebuild the inputs

Use a new working directory outside the checkout for the three inputs and
derived CSVs. The annotation alone is 3.98 GB. Run on Linux with R 4.6.1.
The checker verifies all three SHA-256 digests before deserializing any data.

```bash
work=$(mktemp -d)
base=https://raw.githubusercontent.com/ChenLaboratory/DTE_DTU_workflow/e7dab35ccfbd34a7f0e49a10305db8c67cd8a971/data
curl -fL "$base/RDS/counts.RDS" -o "$work/counts.RDS"
curl -fL "$base/targets.txt" -o "$work/targets.txt"
curl -fL https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13.draft_v2.0.gene_annotation.gff3 -o "$work/chm13.gff3"
Rscript --vanilla benchmarks/gse172421/check.R "$work"
```

Use the Illumina libraries from [GSE172421](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172421)
([original study](https://pubmed.ncbi.nlm.nih.gov/37783886/)).
The study reports three independent cultures per line. Preserve the order
of the [Salmon workflow](https://github.com/ChenLaboratory/DTE_DTU_workflow/tree/e7dab35ccfbd34a7f0e49a10305db8c67cd8a971)
([protocol](https://doi.org/10.1038/s41596-026-01443-w)). The last two
sequencing runs represent one library. Exclude other platforms and preparations.

| Cell line | Sample IDs in input order | Run IDs |
| --- | --- | --- |
| H1975 | GSM5255695, GSM5255696, GSM5255697 | SRR14286057, SRR14286058, SRR14286059 |
| HCC827 | GSM5255704, GSM5255706, GSM5255705 | SRR14286066, SRR14286069, SRR31761441 + SRR31761442 |

Retain source attribution. Consult the [GEO terms](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html),
[workflow license](https://github.com/ChenLaboratory/DTE_DTU_workflow/blob/e7dab35ccfbd34a7f0e49a10305db8c67cd8a971/LICENSE)
and [T2T data release](https://github.com/marbl/CHM13). Distribute the recipe
only. Do not commit downloaded data or assume the code license covers all inputs.

## Fixed analysis

Use the raw fractional count component from the deposited Salmon import, before
the workflow's overdispersion division. Use the CHM13 draft v2.0 transcript ID
to gene_id mapping. Exclude missing and multiply mapped transcript IDs. Require
at least 10 counts in at least three samples, then at least two retained
isoforms per gene and retained gene totals of at least 10 in every sample.
Exclude entire genes if any isoform has within-line usage range at most 1e-10
in both groups. Usage here is the raw retained count divided by the retained
gene total. This is a conservative, data-defined exclusion aimed at
perfectly explained isoforms. It does not reproduce Saturna's zero-dispersion
condition exactly, because Saturna fits (y + 1) / (T + 2) for count y and gene
total T: it can remove genes Saturna could fit, and it is not a proof that
every retained gene has positive dispersion. Preserve source order.
In the documented run, all 232,530 count rows mapped uniquely; the checker
prints this number but does not enforce it. It enforces 53,304 expressed rows
and a final matrix of 46,688 transcripts from 10,671 genes by six samples.
The checker writes counts.csv with 17 significant digits and verifies that
reading it back returns the same doubles.

Use an intercept and HCC827 indicator with contrast (0, 1), four residual df.
Treat the three cultures per line as independent. Passage, technical differences
and line-specific genetics may contribute to differences. Do not extrapolate
to patients. Use identical inputs: both tools read the written counts.csv and
design.csv. Use independent bulk fits, default nonrobust
moderation, no trend, and empirical correction in Saturna and satuRn 1.20.0
(R 4.6.1, limma 3.68.4, locfdr 1.1.8). Record exact revisions and warnings.

## Decision criteria for the subsequent comparison

Require identical ordered IDs, finite fits and no dropped tests. Use
absolute plus relative tolerance against R. Preserve the synthetic budgets
of 2e-10 plus 2e-8 relative for coefficients, dispersions, prior, moderated
statistics and regular probabilities including BH, and 3e-8 plus 3e-6 relative
for empirical probabilities and BH. Require absolute null location and scale
differences below 1e-5. Apply BH over all retained transcripts per probability
family. Require identical rejection sets at adjusted p < 0.05. Report every
failure, nearest margins and discordant IDs. No post hoc replacement criterion.

Empirical coverage requires both of the following R empirical BH-adjusted
values: at least one in [0.045, 0.05), which is also a rejection, and at least
one in [0.05, 0.055]. Report
counts, closest distances and identities even if agreement is trivial. If
uninformative, keep coverage open and propose a new reviewed protocol.

## Benchmark run, 2026-12-17

The protocol above was frozen at commit fec4b4c (PR #9) and is unchanged.
Everything below was added after it merged. The archived report is
[reports/validated/gse172421-2026-12-17.md](../../reports/validated/gse172421-2026-12-17.md).

| File | Role |
| --- | --- |
| check.R | Protocol input checker, unchanged; writes counts.csv and design.csv |
| excluded.R | Repeats the filter and lists the 6,616 expressed transcripts it removes, with the first failed rule |
| satuRn.R | Runs fitDTU and testDTU on counts.csv and design.csv, writes 17-digit results, warnings and session details |
| reference.py | Verifies input hashes, runs the three R scripts with `Rscript --vanilla` and rewrites manifest.json |
| posthoc-genes.txt | Two genes removed for the post hoc sensitivity run only |
| reference/ | Committed satuRn outputs (gzip, no timestamp), runtime and session details, exclusions and R log |
| compare.py | Runs Saturna, applies the frozen criteria and coverage rule, then the labeled post hoc comparison |

### Regenerate on Linux

Download the three inputs as in [Rebuild the inputs](#rebuild-the-inputs) into
a new directory outside the checkout, then from the repository root:

```bash
python benchmarks/gse172421/reference.py "$work" --rscript Rscript   # about 6 minutes
python benchmarks/gse172421/compare.py --input "$work" --output reports/latest/gse172421
python -m pytest -q tests/test_gse172421.py
```

reference.py runs check.R itself, so `$work` then also holds counts.csv and
design.csv. manifest.json records SHA-256 digests of all five external files,
the committed scripts and outputs, and the uncompressed result tables.
compare.py stops if any digest differs. It needs Python and the inputs, not R.
The two compressed result tables are in Git but excluded from the source
archive to keep it small, so run compare.py from a Git checkout.
Four R runs of the protocol analysis and two of the post hoc analysis on
R 4.6.1 (Ubuntu 24.04, reference BLAS, OpenBLAS LAPACK,
`LC_ALL=C`) gave byte-identical result tables. Two compare.py runs (Python
3.11, `OPENBLAS_NUM_THREADS=1`) gave byte-identical reports.

### Deviations from the protocol, reported separately

1. An older counts.csv in the local input directory was written before the
   17-digit change in fec4b4c (SHA-256 c18eca…). It was not used. check.R at
   fec4b4c regenerated counts.csv (7bf9c0…) and design.csv (5414e3…) from
   the three verified downloads.
2. The protocol requires finite fits and no dropped tests. Saturna rejects
   the input: two transcripts, CHM13_T0016629 (gene CHM13_G0004372) and
   CHM13_T0062381 (CHM13_G0016551), raise "Fitted probabilities reached a
   numerical boundary". satuRn returns them without a warning, with HCC827
   coefficients of −3.07e15 and −5.15e14 and dispersions of 8.4e17 and 4.5e17.
   The R values are divergent IRLS fits, not estimates. Plain R `glm` on the
   first transcript reports convergence after 5 iterations at −3.07e15, but
   started from zero it converges to −1.004, the pooled group estimate. The
   first transcript has satuRn regular BH 0.0507, close to the threshold.
   The protocol comparison therefore **fails** and no Saturna statistics
   exist for it. This is Saturna's documented behavior (support.md: model
   failure raises an error). Runtime code was not changed.
3. The post hoc sensitivity run, chosen after deviation 2, removes those two
   genes (six transcripts) from both tools and reruns both. It uses the
   frozen tolerances and is not a gate. Removing the two divergent fits
   changes satuRn's prior df from 2.3714 to 2.4620 and the null scale from
   1.88914 to 1.88664, so the R outputs for every other transcript change.

### Results

| Criterion | Protocol run | Post hoc run (not a gate) |
| --- | --- | --- |
| Identical ordered IDs, finite fits, no dropped tests | **FAIL** (Saturna rejects 2 transcripts) | pass |
| Coefficients, dispersions, prior, moderated statistics, regular p and BH (2e-10 + 2e-8 rel) | not evaluable | pass, max relative error 9.8e-11 |
| Empirical p (3e-8 + 3e-6 rel) | not evaluable | **FAIL**, 11,947 of 46,682 outside, max abs 1.01e-6, max rel 2.03e-5 |
| Empirical BH (3e-8 + 3e-6 rel) | not evaluable | pass, max abs 8.7e-8 |
| Null location and scale below 1e-5 | not evaluable | pass, 2.05e-7 and 3.72e-6 |
| Identical rejection sets at BH < 0.05 | not evaluable | pass, 3,458 regular and 0 empirical in both |
| Empirical coverage | **uninformative**, 0 values in either interval | uninformative, 0 in either interval |

In the protocol run satuRn makes 3,442 regular and no empirical calls. Its
smallest empirical BH value is 0.99999 (distance 0.94999 from 0.05). Its
nearest regular BH values are CHM13_T0114535 at 0.049991 and CHM13_T0076067
at 0.050010. In the post hoc run both tools share the nearest regular values:
CHM13_T0066747 and CHM13_T0135914 at 0.0499198 (8.0e-5 below 0.05) and
CHM13_T0102810 at 0.0500033 (3.3e-6 above). Every disagreeing transcript ID is
listed in the archived JSON report. With satuRn's null, Saturna's empirical-p
formula reproduces satuRn's empirical p-values within 1.4e-15, so the
empirical p differences come from the fitted null, as in Pasilla (D2).

### Coverage remains open

The empirical null is wide (scale 1.89), so empirical correction removes
every call and the empirical decision comparison is trivial. Under the
protocol, coverage stays open. A new protocol needs review before any run.
Proposal: preregister a dataset only after checking on regular statistics
alone, without fitting either tool's empirical null, that the central z
spread is close to 1 (for example an IQR-based scale below 1.3). Require
at least four independent replicates per group. Add a convergence screen
for divergent R fits, for example |coefficient| above 30 or dispersion
above 1e6, to the frozen filter.

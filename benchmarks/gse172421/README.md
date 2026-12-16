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

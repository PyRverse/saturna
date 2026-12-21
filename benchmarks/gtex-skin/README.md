# GTEx v8 skin sites and empirical BH coverage

Protocol for [#15](https://github.com/PyRverse/saturna/issues/15).
Merge this input-only plan before fitting any skin models.
The [artery screen](../gtex-v8/results.md) failed at 1.4623.
This separate contrast uses previously unused donors. Sampling two sites
of one tissue and balancing batch and RNA integrity may reduce broad
technical shifts. The sites differ in anatomy and sun exposure, so this
comparison cannot isolate an effect of sunlight or establish FDR control.

## Rebuild outside Git

Use the GTEx Consortium's open-access [v8 data](https://gtexportal.org/)
and cite the [atlas](https://doi.org/10.1126/science.aaz1776). Download
`counts.gz` and `samples.txt` using the [pinned generations and SHA-256
digests](../gtex-v8/README.md#pin-the-public-inputs) into a **new** directory
named by `$work`. Keep counts, sample IDs and donor metadata outside Git.
Run from the repository root on Linux with Python 3.11, the development
dependencies, gzip and GNU cut.

```sh
python benchmarks/gtex-skin/prepare_skin.py "$work"
```

1. Join GCT columns to `SAMPID`. Reconstruct and exclude the 32 artery
   donors using the [original selection](../gtex-v8/README.md#construct-one-fixed-contrast).
   Identify donors by the first two hyphen-separated fields. Use `SMTSD`
   equal to `Skin - Not Sun Exposed (Suprapubic)` and
   `Skin - Sun Exposed (Lower leg)`, respectively. Require `SMRIN` ≥ 7
   and a nonempty expression batch `SMGEBTCH` (see the
   [GTEx variable dictionary](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/GetListOfAllObjects.cgi?object_type=variable&study_id=phs000424.v8.p2)).
2. Order batches by SHA-256 of the UTF-8 batch ID without newline, then
   by ID. Within each batch select at most one sample per site together.
   Require distinct, unused donors and an absolute RNA integrity difference
   ≤ 0.2 using decimal arithmetic. Minimize that difference, breaking ties
   by the same hash ordering on each sample ID, suprapubic first.
   Skip batches without an eligible pair. Stop after 24 batches or fail
   if fewer are available. Place all suprapubic samples first, then all
   lower-leg samples, retaining batch order within each site.
3. Use fractional RSEM expected counts and versioned IDs in GCT order.
   Keep the artery expression requirement of at least 10 counts in half
   the libraries (24 of 48). Require at least two such transcripts per
   gene and retained gene totals ≥ 20 in every sample. Drop the gene if
   any retained isoform's share of its total has range ≤ 1e-10 within
   both sites. Record the first failed rule per excluded row.
4. Write the original count strings to `counts.csv` with transcript and
   gene IDs first. Use `design.csv` with sample ID, intercept and
   `lower_leg` (0 then 1). Matching balances sampling only. Fit independent
   donors with contrast (0, 1), 46 residual df, no trend or robust
   moderation. Batch effects may remain.

Verify the output bytes against [hashes.json](hashes.json). The binary64
digest covers the numeric matrix in row-major order, little endian, after
parsing the decimal strings. Both tools must read identical doubles.
Stop if any digest or retained dimensions differ. No sample list is
needed to reconstruct the selection.

Input-only checks found 60,085 expressed transcripts. After gene filters,
50,862 transcripts from 10,798 genes remained. The 48 donors span 24
batches with mean RNA integrity scores of 7.704 and 7.708 by site.

## Stop rule and comparison

Use the Saturna runtime at 78f7377. First run only the regular tests
(`empirical=False`). For regular p and moderated t calculate
`z = sign(t) * qnorm(p / 2)`. Restrict to finite |z| < 10 and require at
least 500 values and a type-7 IQR divided by `2 * qnorm(0.75)` strictly
between zero and 1.3. Archive regular results and diagnostics. On failure
exit nonzero and stop before either empirical null. Do not resample, change
filters, drop problematic genes or substitute another contrast.

On a pass, run Saturna with empirical correction and the complete
satuRn 1.20.0 fit on the same verified inputs (R 4.6.1, limma 3.68.4,
locfdr 1.1.8). Apply the [existing comparison rules](../gtex-v8/README.md#comparison-and-decision-rule)
to both tools. Require identical ordered IDs, all tests finite, no model
failures, absolute coefficients ≤ 30 and dispersions ≤ 1e6. Compare
regular outputs and prior with absolute plus relative tolerances
(2e-10, 2e-8), empirical p and BH with (3e-8, 3e-6), scaled against R.
Require both null parameter errors < 1e-5 and identical rejection sets
for both families at BH < 0.05 over all retained transcripts.

Report numerical agreement separately from coverage. Require at least
one unrounded R empirical BH value in each of [0.045, 0.05) and
[0.05, 0.055]. Record counts, nearest values, distances, all ties,
discordant IDs, maximum errors, warnings, versions, BLAS and digests.
Retain failures in dated human and machine-readable evidence. Exit
nonzero for any failed criterion and leave #15 open for missing coverage.

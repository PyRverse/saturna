# Source and reference provenance

The reference runtime was actually executed on 2026-10-22 with R 4.6.1,
satuRn 1.20.0, limma 3.68.4, locfdr 1.1.8, and jsonlite 2.0.0. Exact runtime
metadata is in reference/outputs/runtime.json. Reference outputs are computed
by R, not relabeled Python outputs. All inputs are original synthetic data with
deterministic seeds in reference/make_inputs.py; no patient or private data is used.

Primary source audit:

- [satuRn 1.20.0 fitDTU source](https://github.com/bioc/satuRn/blob/51f8364f4f1a0ca606bd5f7c6ad4caac47d3cfae/R/fitDTU.R)
- [satuRn 1.20.0 testDTU source](https://github.com/bioc/satuRn/blob/51f8364f4f1a0ca606bd5f7c6ad4caac47d3cfae/R/testDTU.R)
- [Reference limma 3.68.4 source](https://github.com/bioc/limma/tree/7c11dae9f0568f17d879280450e557f8851743d5/R)
- [Audited limma 3.68.5 source](https://github.com/bioc/limma/tree/825d1c8330d024adb6c54af66d79b0f4ec258530/R)
- [locfdr upstream package and license declaration](https://cran.r-project.org/package=locfdr)
- [R GLM documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/glm.html)

The limma adaptation was written from the audited 3.68.5 source and validated
against the installed 3.68.4 runtime; both revisions are retained rather than
misidentifying the runtime as 3.68.5. locfdr's GPL-2-only declaration was treated
as a boundary: copied Newton/covariance routines were excluded. The empirical
estimator is a newly written optimization of the mathematical likelihood target;
the differing optimizer and tolerances are disclosed. See NOTICE.md for full
attribution and the accompanying GPL/Artistic licenses.

reference/manifest.json records SHA-256 hashes for inputs, generator scripts,
and each R output. The generated files use strict JSON: R missing values and
infinities use strings such as "NA" and "Inf", never bare non-JSON tokens.
The Python manifest and parity report use allow_nan=False. The test suite checks
every manifest hash, and generated reports identify the manifest by its hash.
Machine-specific executable/library paths are supplied as command arguments and
are not recorded in the portable provenance.

## Real-data benchmark

benchmarks/pasilla holds a separate, real-data reference. Its source is the
Bioconductor 3.23 archive PasillaTranscriptExpr 1.40.0, pinned by URL and
SHA-256 in source.json along with the hashes of the two archive members used.
Licence and data-use terms are recorded there and in NOTICE.md. The archive is
downloaded and verified by prepare.py. satuRn.R was actually executed on
2026-11-16 with the runtime listed above. Its outputs carry 17 significant digits. Re-running
prepare.py and reference.py reproduces the inputs and outputs byte for byte.
benchmarks/pasilla/manifest.json hashes the source descriptor, scripts, inputs,
and outputs; tests/test_pasilla.py and compare.py verify it. See
docs/realdata.md.

## Second real-data benchmark (GSE172421)

benchmarks/gse172421 records a recipe, not data. Its inputs are the Salmon
counts.RDS and targets.txt from ChenLaboratory/DTE_DTU_workflow at revision
e7dab35ccfbd34a7f0e49a10305db8c67cd8a971 and the T2T CHM13 draft v2.0 gene
annotation. check.R verifies all three SHA-256 digests before reading them.
The counts are not committed. satuRn.R, excluded.R and reference.py were
actually executed on 2026-12-17 with the runtime listed above. The committed
outputs are satuRn statistics and transcript and gene identifiers.
benchmarks/gse172421/manifest.json records hashes of the external inputs,
scripts, compressed and uncompressed outputs. The two compressed result
tables are kept in Git but excluded from the source archive.
So are the two uncompressed Pasilla reference tables, `primary.csv` and
`unrestricted.csv`. Run the Pasilla comparison from a Git checkout.

## Controlled mixtures

benchmarks/mixtures simulates seeded multinomial counts in Python. reference.R
applies satuRn's installed empirical correction to the same statistics.
The archived replicates.csv and trace.csv come from runs with the runtime
listed above; the seeds and settings are fixed in its README.

## Difficult transcripts and unfiltered data

reference/status holds small synthetic inputs and the output of unmodified satuRn
1.20.0 and limma 3.68.4 for them, made on 2026-12-22 with the runtime listed above. Two
runs gave identical files. The inputs are original and contain no patient or private
data. reference/status/manifest.json records the hashes. The error with which satuRn's
testDTU stops is stored in runtime.json.

benchmarks/unfiltered compares three real data sets without removing difficult genes.
The third is the data set of the satuRn vignette, which ships with that package. The
terms of the underlying data were not checked, so neither the data nor derived tables
are stored here; the archived report holds only counts and maximum differences.

The R sources of satuRn 1.22.0 (Bioconductor 3.24) were compared with 1.20.0 and are
identical.

## Bioconductor 3.24

benchmarks/bioc-3.24 repeats the main references in a copy of the repository with satuRn 1.22.0,
limma 4.0.1, edgeR 5.0.1 and SummarizedExperiment 1.44.0 under R 4.6.1, run on 2026-12-23. The
source packages were those listed by Bioconductor 3.24 on that day. Only the report with the
differences is stored. The committed references remain those of 3.23.

## Formulas and contrasts

reference/design holds R's `model.matrix` for 43 formulas, `limma::makeContrasts` for 14
texts and unmodified `testDTU` output for three contrasts, made on 2026-12-22 with the
runtime listed above. Two runs gave identical files. A third run on 2026-12-23 added two
formulas and changed nothing else. The inputs are original synthetic data.

_design.py and _contrasts.py are original code. The coding of categories follows the
behaviour of R 4.6.1, checked against `model.matrix`: it is slightly wider than the
description in R's help page `terms.object`. The orthogonal polynomials are the standard QR
construction. [formulaic](https://github.com/matthewwardrop/formulaic) (MIT) is an optional
dependency that expands formula operators; none of its code is included.

## Filter and plots

_filter.py is adapted from filterByExpr.default of edgeR 4.10.7 (GPL >= 2); see NOTICE.md. It
was written after reading that function and edgeR's code for counts per million. R's `hat` was
read for the leverage of a design. reference/filter holds synthetic inputs and the
transcripts that edgeR keeps, made on 2026-12-23 with R 4.6.1 and hashed in its
manifest.json.

plot_dtu in _plot.py shows what satuRn's plotDTU (Artistic-2.0) shows and was written after
reading it; no code was copied. plot_empirical_null is written from the published idea of an
empirical null. locfdr's plotting code was not used. The colours are those published by Okabe
and Ito.

## Two-stage testing

_stagewise.py was written from the paper on stage-wise testing (Van den Berge et al., 2017), Shaffer
(1986), stageR's help pages, and DEXSeq's function perGeneQValueExact (GPL >= 3) with its paper. stageR's
R source was not used, because it is GPL-3 without "or later"; see NOTICE.md. reference/stagewise
holds made-up p-values and the output of stageR 1.33.0 and DEXSeq 1.60.0 for them, made on
2026-12-23 with R 4.6.1. The Bioconductor 3.24 repository listed stageR as 1.33.0 on that day.

## Vignette and null study

benchmarks/vignette follows the published vignette of satuRn 1.20.0 (Artistic-2.0). Its cells
come from Tasic et al. (2018) through satuRn's package; their terms were not checked, so the
counts and full results are not stored. benchmarks/null uses only simulated counts.
benchmarks/null-gtex uses 250 samples of the GTEx v8 inputs named in benchmarks/gtex-v8. Only summary
numbers per split are stored, without sample IDs or transcripts.

## Fitting and moderation code

The handling of zero degrees of freedom and zero variances in _moderation.py was
written from limma's fitFDist and squeezeVar at the revisions above and checked against
the installed 3.68.4. The bounded minimizer is Brent's published method, known as fmin
in Netlib and in the public domain, with the constants of R's `optimize`. The batched fit in _glm.py is original code that follows the documented
conventions of R's `glm`. The scalar fit it replaced is kept in tests/scalar_glm.py to
check it.

## Synthetic fixtures

Covered inputs: 24 balanced transcripts, 24 transcripts with gene-specific zero
samples/unequal residual df, 24 transcripts with a continuous covariate and a
multi-coefficient contrast, and 720 transcripts with empirical correction. A
separate 950-statistic shifted/widened null tests empirical correction. Five
direct limma fixtures cover finite/infinite prior df, zeros and two-feature behavior.

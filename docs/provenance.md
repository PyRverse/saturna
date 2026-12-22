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

## Synthetic fixtures

Covered inputs: 24 balanced transcripts, 24 transcripts with gene-specific zero
samples/unequal residual df, 24 transcripts with a continuous covariate and a
multi-coefficient contrast, and 720 transcripts with empirical correction. A
separate 950-statistic shifted/widened null tests empirical correction. Five
direct limma fixtures cover finite/infinite prior df, zeros and two-feature behavior.

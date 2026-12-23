# Authors, licenses, and modifications

Saturna modifications and original Python code: Copyright 2026 PyRverse
contributors. Distributed under GNU GPL version 3 or any later version; see
LICENSE. Saturna is independently maintained and is not an official upstream
satuRn or limma release.

## satuRn

The supported model/test workflow is adapted from satuRn 1.20.0, by Jeroen Gilis,
with contributors Kristoffer Vitting-Seerup, Koen Van den Berge, and Lieven Clement.
The standard version is available at
https://github.com/bioc/satuRn/tree/51f8364f4f1a0ca606bd5f7c6ad4caac47d3cfae
and https://bioconductor.org/packages/satuRn . Upstream is Artistic License 2.0;
the complete license is retained in licenses/Artistic-2.0.txt. This modified
version is named Saturna and made available under GPL-3.0-or-later, with source
and modifications available to recipients. Changes include a new Python API,
NumPy/SciPy implementation, explicit failure checks, dense bulk-only inputs,
and a separately authored empirical-null optimizer. plot_dtu in src/saturna/_plot.py is
new code that shows the same quantities as satuRn's plotDTU. Upstream containers,
locfdr-derived routines and locfdr's plots are not distributed here.

## limma

src/saturna/_moderation.py is adapted from fitFDist.R, fitFDistUnequalDF1.R,
and squeezeVar.R in limma, by Gordon Smyth, Belinda Phipson, and Lizhong Chen
(as attributed in these source files). limma is licensed GPL (>= 2), and these
adaptations are distributed under GPL-3.0-or-later. The audited source was
limma 3.68.5, revision 825d1c8330d024adb6c54af66d79b0f4ec258530:
https://github.com/bioc/limma/tree/825d1c8330d024adb6c54af66d79b0f4ec258530/R .
The actual reference runtime was limma 3.68.4, revision
7c11dae9f0568f17d879280450e557f8851743d5. These routines were checked against
that runtime. Changes include NumPy arrays, SciPy special functions, Brent's bounded
minimizer (fmin, Netlib, public domain) with the constants of R's optimize, explicit supported-input validation, and omission of robust and
covariate-trend estimators. Further upstream authors are listed in limma's
DESCRIPTION at the cited revision.

## edgeR

filter_transcripts in src/saturna/_filter.py is adapted from filterByExpr.default in edgeR
4.10.7 (Bioconductor 3.23), by Gordon Smyth; the count scaling follows cpm.R and
compute_cpm.c by Davis McCarthy, Yunshun Chen, Gordon Smyth, Aaron Lun and Lizhong Chen.
edgeR is licensed GPL (>= 2) and is available at https://bioconductor.org/packages/edgeR .
The adaptation is distributed under GPL-3.0-or-later. Changes include NumPy arrays, sparse
counts, formulas, matching by name, explicit input checks and a wider allowance for
rounding when a design is given.

## DEXSeq and stageR

The gene-level step of stage_wise_test in src/saturna/_stagewise.py computes the same values as
perGeneQValueExact in DEXSeq 1.60.0, by Simon Anders, Alejandro Reyes and Wolfgang Huber
(GPL >= 3, https://bioconductor.org/packages/DEXSeq ). It was written with NumPy after reading that
function; the method is that of Anders et al. (2012, doi:10.1101/gr.133744.111).

The second step follows the published procedure of Van den Berge, Soneson, Robinson and Clement
(2017, doi:10.1186/s13059-017-1277-0). stageR, by Koen Van den Berge and Lieven Clement,
declares GPL version 3 without a later-version grant. Its R source was not copied or
translated. reference/stagewise/stagewise.R repeats the last section of satuRn's vignette
(Artistic-2.0) and calls the installed packages. It is reference tooling and not part of the
wheel.

## Empirical-null implementation boundary

locfdr 1.1-8 (Bradley Efron, Brit Turnbull, Balasubramanian Narasimhan) declares
GPL-2 without a later-version grant in the inspected distribution. Its Newton
iteration and covariance code, including copies named locfdr_locmle and
locfdr_loccov in satuRn, have **not** been copied or translated into this package.
The original code in _empirical.py instead optimizes the standard conditional
truncated-normal log likelihood with SciPy. Upstream source was inspected during
the audit; no clean-room development claim is made. R fixtures execute the
installed reference packages separately; neither R nor locfdr is a runtime
dependency or bundled with Saturna.

benchmarks/pasilla/satuRn.R and benchmarks/gse172421/satuRn.R repeat the
estimation steps of satuRn's p.adjust_empirical in R so the fitted null can be
reported. They and benchmarks/mixtures/reference.R call the locfdr_locmle
function installed with satuRn rather than copying it. These scripts are
reference tooling and are not part of the Python package or wheel.

The Saturna IRLS implementation uses standard grouped-binomial equations and
matches R GLM initialization and stopping conventions. It is newly written
Python code. Mathematical methods and third-party package names retain their
original attribution; this package makes no upstream endorsement claim.

## Benchmark data

benchmarks/pasilla/inputs contains a filtered subset of the transcript counts in
PasillaTranscriptExpr 1.40.0 (Malgorzata Nowicka; Bioconductor; GPL (>= 3)).
Those counts were quantified with kallisto from GEO GSE18508, produced by
Brooks et al. (2011, Genome Research 21:193-202) for the modENCODE project. They
are used under the ENCODE/modENCODE data release policy, which places no
restrictions on use and asks users to cite the consortium. Only the filtering
and reformatting described in benchmarks/pasilla/prepare.py were applied.

benchmarks/gse172421 distributes no input data. It records download URLs,
SHA-256 digests and processing scripts for the GSE172421 Salmon counts from
ChenLaboratory/DTE_DTU_workflow (Chen Laboratory; see that repository's
license) and the T2T CHM13 draft v2.0 annotation (T2T Consortium; see
https://github.com/marbl/CHM13). Users obtain these inputs themselves under
the GEO, workflow and T2T terms linked in benchmarks/gse172421/README.md. The
committed outputs are satuRn statistics computed from them, with transcript
and gene identifiers from the annotation. Please cite the original study
(PubMed 37783886) and the workflow protocol (doi:10.1038/s41596-026-01443-w)
when using these results.

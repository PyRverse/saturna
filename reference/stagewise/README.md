# References for two-stage testing

Outputs of stageR 1.33.0 (the version in Bioconductor 3.24) and of `perGeneQValueExact` from
DEXSeq 1.60.0, for `stage_wise_test`. The steps are those at the end of satuRn's vignette: the
smallest p-value per gene, gene-level q-values, `stageRTx(pScreenAdjusted = TRUE)` and
`stageWiseAdjustment(method = "dtu", allowNA = TRUE)`.

From the repository root:

```bash
python reference/stagewise/make_inputs.py
Rscript --vanilla reference/stagewise/generate.R
python reference/stagewise/manifest.py
```

The inputs are made-up p-values, not counts:

| Input | Content |
| --- | --- |
| `mixed` | 600 genes with 2 to 12 transcripts; 150 of them have small p-values |
| `ties` | The same kind of data, rounded to two decimals, with zeros and ones |
| `pairs` | 400 genes with two transcripts each |
| `nothing` | Uniform p-values, no gene passes |
| `missing` | `mixed` with some genes without p-values and some with only a few |

Each is run with alpha 0.01, 0.05 and 0.2.

## Limits

Written on 2026-12-23 before the first comparison.

1. Gene-level q-values and adjusted p-values agree within 1e-11 + 1e-10 x |R|, with missing values
   in the same places.
2. The same genes and transcripts are significant.

For `missing`, R gets only the transcripts that have a p-value, because
`stage_wise_test` leaves the others out. In genes that lost some transcripts this way, stageR
does not know the full number, so its adjusted values may differ on purpose; these genes are
exempt from 1 and 2 for the transcripts, but not for the gene. The result of the vignette's
own code, which keeps missing values, is stored too and only described.

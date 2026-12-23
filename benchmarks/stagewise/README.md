# Two-stage testing on real data

reference/stagewise compares `stage_wise_test` with stageR on made-up p-values. This benchmark
does it on the p-values that satuRn itself gives for four real data sets.

| Data | Transcripts | p-values |
| --- | ---: | --- |
| pasilla, filtered | 10,003 | regular, empirical |
| GSE172421 | 46,688 | regular, empirical |
| GTEx heart | 37,870 | regular, empirical |
| satuRn vignette, contrasts 1 and 2 | 9,151 | regular, empirical |

stageR.R runs the last section of the vignette with alpha 0.05 and 0.2, once for the tested
transcripts and once as the vignette does it, with missing values kept.

```bash
python benchmarks/stagewise/compare.py prepare "$work" "$vignette"
Rscript --vanilla benchmarks/stagewise/stageR.R "$work"
python benchmarks/stagewise/compare.py compare "$work" "$gse" "$gtex" "$vignette"
```

`$vignette` is the output of benchmarks/vignette/reference.R. `$gse` and `$gtex` are the inputs of
benchmarks/gse172421 and benchmarks/gtex-sequence.

## Limits

Written on 2026-12-23 before the first run.

**A. The same p-values in both tools.**

1. Gene-level q-values and adjusted p-values agree within 1e-11 + 1e-10 x |R|, with missing values
   in the same places.
2. The same genes and transcripts are significant.

**B. The whole analysis**, with Saturna's own p-values from the counts, `divergent="satuRn"` for
GSE172421: the same genes and transcripts are significant at 0.05 and 0.2. Every difference is
listed. A gene with a q-value within 1e-6 of alpha could differ because of the known difference in
empirical p-values; it would still be a failure.

The vignette's own code sets the smallest p-value of a gene to one if any of its transcripts has
no result, and counts the gene. `stage_wise_test` leaves such transcripts out. The effect is
reported for the vignette data, the only ones here with missing results.

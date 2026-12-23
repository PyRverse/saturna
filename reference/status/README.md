# References for transcripts that cannot be fitted normally

These synthetic inputs contain the cases that used to stop a run: groups without
reads, single-transcript and empty genes, genes without residual degrees of freedom,
zero dispersion, fits that run away, a redundant design column and a badly scaled
covariate. generate.R fits them with unmodified satuRn 1.20.0 and limma 3.68.4.

```bash
python reference/status/make_inputs.py
Rscript --vanilla reference/status/generate.R
python reference/status/manifest.py
```

| Output | Input and design | What it covers |
| --- | --- | --- |
| groups_intercept, groups_means | groups, `~group` and `~0 + group` | g1 and g6 lack reference group A, g2 lacks C, g3 has reads in C only, g4 has one sample per group, g5 has one sample |
| structural | structural, `~0 + group` | Two single-transcript genes and one empty gene. Only the model types are stored, because satuRn's testDTU stops with "argument is of length zero" |
| structural_filtered | the same, without those three genes | What satuRn reports for the other transcripts |
| zero_equal_df, zero_unequal_df | `~0 + group` | Two genes with identical isoforms and one with constant usage |
| redundant | base, `~group + copy + batch` | copy repeats the group B column |
| depth | base, `~group + depth` | A covariate near 4e7 |
| divergent | divergent, `~group` | Four transcripts whose satuRn coefficients reach 3e15 |
| divergent_refitted | the same | The same four models started at the exact maximum, then satuRn's own moderation and test. satuRn does not report these numbers |

Files ending in -design.csv hold R's design matrices. runtime.json records versions,
warnings, the error above, the priors and five direct limma cases.

## Limits

Written on 2026-12-22 before any of these files was compared with Python.

- Coefficients, dispersions, residual and posterior degrees of freedom, posterior
  variances, the prior, estimates, standard errors, t, p and BH values must agree
  within 2e-10 + 2e-8 x |R|, the budget of the older synthetic comparisons.
- The same values must be missing, and the same transcripts must be called at BH
  0.05, except for the differences below.
- divergent is compared in the "satuRn" mode with the same budget. Those numbers
  are rounding artefacts, so the test runs on Linux x86-64 only.
- divergent_refitted is compared with the default mode and the same budget.

Allowed differences, from the list in docs/support.md:

- S1. Structural cases have a status and missing results where satuRn stops.
  The remaining transcripts are compared with structural_filtered.
- S3. In groups_intercept, a coefficient or contrast that a gene cannot estimate is
  missing even if satuRn reports a number. A contrast that it can estimate has a
  value even if satuRn reports none, and must then match groups_means.
- S9. In redundant, copy cannot be separated from group B. satuRn's "B vs A" treats copy
  as zero. Saturna leaves it missing, and its B + copy must match satuRn's number. This
  entry was added after the first comparison, when a review found that the result
  depended on the order of the columns.
- S4. Genes without residual degrees of freedom (g4, g5) are missing. satuRn tests
  g4 with the prior variance alone.

BH values change with the number of tests. Where S3 or S4 changes that number, BH is
recomputed from R's p-values over the transcripts tested in Python.

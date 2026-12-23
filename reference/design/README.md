# References for formulas and contrasts

R's design matrices for a list of formulas, limma's weights for contrasts written as
text, and satuRn's results for three contrasts tested in one call.

```bash
python reference/design/make_inputs.py
Rscript --vanilla reference/design/generate.R
python reference/design/manifest.py
```

| Output | Content |
| --- | --- |
| designs.csv | One row per column of `model.matrix` for each line of inputs/formulas.txt. The first 20 formulas are the ones collected before the formula support was written. The others cover R's less obvious rules. The last two were added on 2026-12-23 after a review, under the limits below |
| contrasts.csv | `limma::makeContrasts` for each line of inputs/contrasts.csv |
| dtu.csv | `testDTU` with three contrasts on 600 transcripts, `~ group * batch` |
| runtime.json | Versions, the variance prior and the warnings |

R sorts text by the rules of the session's language. generate.R sorts it by character
code, as Python does, and sets the order of `group` and `stage` explicitly.
makeContrasts needs names that are valid in R, so generate.R passes them and the names in
backticks through `make.names`.

## Limits

Written on 2026-12-22 before any of these files was compared with Python.

- Design matrices: the same column names in the same order, and values within
  1e-12 + 1e-12 x |R|.
- Contrast weights: within 1e-15.
- testDTU: estimates, standard errors, df, t, p and BH values within
  2e-10 + 2e-8 x |R|, empirical p and BH values within 3e-8 + 3e-6 x |R|, missing values
  in the same places and the same calls at 0.05. These are the limits of
  docs/acceptance.md.

## Result

All 43 design matrices, 14 contrasts and all regular values are within the limits. The
calls are the same. **One comparison fails:** six empirical BH values of the contrast BvA
are up to 7.5e-7 away from satuRn, 1.25 times the limit. The empirical p-values are within
their limit. The pattern is that of the controlled mixtures in docs/support.md, where the
two optimizers stop at slightly different null scales; that was not checked separately
here. The test marks this column as failing and keeps the limit.

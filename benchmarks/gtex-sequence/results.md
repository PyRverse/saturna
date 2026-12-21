# GTEx heart comparison, 2026-12-21

The [protocol](README.md) merged in PR #24 at 78fb016 before any model was
fitted to these contrasts. The first contrast, atrial appendage versus left
ventricle, qualified. The esophagus and muscle-heart contrasts were **not
fitted**, as the stopping rule requires. The satuRn results were committed
before Saturna's first fit. See the
[comparison report](../../reports/validated/gtex-heart-2026-12-21.json).

| Outcome | Result |
| --- | --- |
| Coverage | **Pass.** 22 R empirical BH values in [0.045, 0.05) and 27 in [0.05, 0.055] |
| Decisions at BH < 0.05 | **Pass.** The same 3,113 regular and 270 empirical calls |
| Numerical budgets | **Fail** for empirical p and empirical BH |
| Overall | **Fail** (exit 1) |

## Numerical failure

37,870 transcripts from 9,022 genes, 24 independent donors per site.

| Quantity | Outside | Max abs. error | Max error / allowed |
| --- | ---: | ---: | ---: |
| Empirical p | 1,692 | 4.57e-7 | 1.12 |
| Empirical BH | 4,379 | 1.99e-6 | 2.96 |
| Any regular quantity | 0 | 3.16e-11 | 3.1e-4 |

| Fitted null | Saturna | satuRn | Difference |
| --- | ---: | ---: | ---: |
| Location | 0.027699473 | 0.027699773 | 3.00e-7 |
| Scale | 1.394474398 | 1.394475394 | 9.96e-7 |

The null parameters and moderation prior pass their budgets. On R's own
statistics, substituting only Saturna's fitted scale gives 4,066 BH failures,
substituting only its location gives none, and substituting both gives all
4,379. With R's null, Saturna's formula reproduces R's empirical p within
1.9e-15. This is the pattern already [traced on skin](../sensitivity/README.md).

## Decisions near 0.05

**All 49 values in the two coverage intervals are among the numerical
failures.** Their largest error is 5.6e-7. The value closest to the threshold
is 2.08e-4 away, about 370 times that error, so no call was near changing.

| Side | Transcript | satuRn | Saturna |
| --- | --- | ---: | ---: |
| Below | ENST00000379540.7 | 0.0497917602 | 0.0497912343 |
| At or above | ENST00000513650.1 | 0.0505733361 | 0.0505728032 |

A dataset with an adjusted value within about 1e-6 of 0.05 could still
give different calls.

## Checks

- Two R runs and two Python runs each gave byte-identical outputs. No warnings
  were recorded and no fit exceeded the coefficient or dispersion guards.
- R independently recomputed both BH adjustments, all calls, both interval
  counts and every ID outside a tolerance from the two result tables.
- NumPy 1.26.0, SciPy 1.12.0 and pandas 2.1.0 gave the same failure counts,
  null parameters within 1e-15 and the same calls.

## Interpretation

This is the first real dataset here on which decisions near the threshold
could be compared. It shows matching decisions on one contrast chosen for
having such values. It does not show FDR control.

The type-7 central scale of the regular z values is 1.504, so the 1.3 limit
used for the artery and skin studies would have stopped this contrast. The
protocol removed that limit before fitting, for the reasons given there. A
fitted null this wide may reflect real differences in cell composition
between the sites, and it reduces 3,113 regular calls to 270.

## Reproduce

[Rebuild the inputs](README.md#rebuild-outside-git), then run from a Git
checkout. The R step needs the pinned packages. The comparison does not.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:. LC_ALL=C
out=reports/latest/gtex-heart
Rscript --vanilla benchmarks/gtex-sequence/satuRn.R "$work" heart "$out"
gzip -dc benchmarks/gtex-sequence/archive/heart/results.csv.gz | cmp - "$out/results.csv"
python benchmarks/gtex-sequence/compare_sequence.py --input "$work" --candidate heart --output "$out"
```

The last command exits 1 for the retained failure. The two compressed tables
stay in Git and are excluded from distributions. The GTEx Consortium provided
the open-access v8 data through the [GTEx Portal](https://gtexportal.org/). We
thank the donors and their families, and cite the
[GTEx atlas](https://doi.org/10.1126/science.aaz1776).

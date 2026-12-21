# How fitted nulls affect empirical BH, 2026-12-21

[Issue #22](https://github.com/PyRverse/saturna/issues/22) investigates
the [GTEx skin comparison](../gtex-skin/results.md) and the four failing
[mixtures](../mixtures/README.md). **All five families still fail.**
The fitted scale explains most of the skin discrepancy. BH amplifies
small differences in tail probabilities even when the ordering stays fixed.

**Recommendation.** Keep the original tolerances and report empirical BH
parity as unresolved. Retain the independent optimizer. The two fits have
nearly equal conditional likelihoods, and the evidence gives no reason to
prefer the stopping point of either tool. Review any solver proposal
separately on fixed inputs and held-out families, checking both numerical
errors and decisions. Real-data coverage remains open in
[#15](https://github.com/PyRverse/saturna/issues/15).

## Skin results

All 50,862 tests enter every BH adjustment. Each row below uses the same
archived R empirical probabilities and BH values as its reference. The
original budget is `abs(error) <= 3e-8 + 3e-6 * abs(R)`. All unadjusted
empirical probabilities passed. One empirical call, ENST00000469435.1,
survived every swap at BH < 0.05.

| Variant | Regular inputs | Null location / scale | Max absolute p error | Max absolute BH error | BH misses |
| --- | --- | --- | ---: | ---: | ---: |
| native | Python | Python / Python | 2.577e-7 | 3.441e-6 | 1,507 |
| shared_r | Python | R / R | 3.104e-13 | 1.380e-13 | 0 |
| r_replay | R | R / R | 1.277e-15 | 1.388e-14 | 0 |
| location_only | R | Python / R | 6.398e-9 | 1.791e-8 | 0 |
| scale_only | R | R / Python | 2.538e-7 | 3.430e-6 | 1,514 |
| both | R | Python / Python | 2.577e-7 | 3.441e-6 | 1,507 |

The Python scale was smaller by 6.557e-7 and the location smaller by
1.003e-8. Of the scale-only misses, 14 pass in the native run and seven
other transcripts fail. Both fitting procedures select the same 40,334 and
40,281 observations at stages one and two, respectively. On either fixed
second window the mean negative log likelihood differs by less than
3e-14 between pairs. Different bounds change the normalization, so compare
fits **within** a window.

### Rank amplification

Sort empirical p-values stably in increasing order. A row's driver is the
first rank `j` at or after that row minimizing `n * p[j] / j`. Track this
suffix minimum before the cap at one. A single driver can determine many
adjusted values.

The 1,507 misses share 262 drivers. All have smaller BH values in Python.
No failing row changed driver or rank. Multiplying the driver's signed
p difference by `50862 / j` reproduces every failed BH difference to
within 2e-16. The largest error includes rank 119, driven by
ENST00000474413.5 at rank 120. Its p difference of −8.117e-9 becomes
−3.441e-6 after multiplication by 423.85, exceeding the 1.798e-6 budget.
Two pairs swapped ranks (8,357–8,358 and 23,930–23,931). One other row,
ENST00000301332.2, changed driver.

The closest R BH below 0.05 was 0.044551404. Five transcripts tied above
at 0.097248379. The same rows gave 0.044550815 and 0.097247347 in Python.
The [trace](summary.json) lists all tied IDs and all changes from R for
every variant, with ranks and drivers ordered as R then replay.

### Controlled crossing, synthetic only

Freeze the skin nulls. Construct a separate family of 50,862 signed z
scores with all but one at zero. Set the one nonzero score to the
midpoint of the two upper cutoffs `location + scale * isf(0.05 / (2*n))`
using the standard normal inverse survival function. Its rank-one BH is
0.0500003274 with the R pair and 0.0499996726 with the Python pair.
This example was constructed to cross the cutoff. It gives no estimate
of the frequency of such changes and contributes nothing to #15.

## Mixture controls

Each complete 600-test family retains one failed BH row. Every empirical
p-value passed. No rankings or calls changed, and no empirical BH was
below 0.05. The shared R pair reproduced BH within 1.8e-14. The effects
below are signed BH changes from swapping just one parameter relative to
the R replay, measured at the originally failing row.

| Seed | Failed ID | Driver rank | Location effect | Scale effect | Nearest R BH above 0.05 (ties) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64110 | 266 | 1 | +2.125e-7 | +9.451e-7 | 0.224650 (1) |
| 64201 | 40 | 9 | −2.465e-7 | −9.495e-7 | 0.174640 (2) |
| 64209 | 37 | 10 | +2.064e-7 | +1.351e-6 | 0.472029 (9) |
| 64216 | 82 | 2 | −4.285e-7 | −8.416e-7 | 0.191750 (1) |

## A separate refit can drift

Two minimum-dependency CI jobs on the same code disagreed on whether
a fresh skin fit reproduced the archived Python pair within 1e-8. The
[local minimum-dependency run](minimum-refit.json) reproduced the larger
difference twice. Its location shifted by −2.564e-8 and its scale by
−8.971e-9. The refit gave 1,559 BH misses, including 63 new misses and
11 previously failing rows now within budget. The largest error was
3.529e-6. The same one empirical call remained. These runs do not
isolate which dependency or platform detail accounts for the variation.

To reproduce the check, run the skin command below without `--mixtures`
with NumPy 1.26.0, SciPy 1.12.0 and pandas 2.1.0 on Python 3.11.18.
Compare the `sha256`, `stages` and `refit` sections of the skin result.
The refit criterion remains 1e-8 absolute per parameter. A mismatch
produces **exit 2** after writing the measurements. The frozen pair
still reproduces all 1,507 original misses on these dependencies.

## Reproduce

Use a Git checkout with the development dependencies. The archived run
used Saturna 4a99aa6 (runtime unchanged since 78f7377), Python 3.11.18,
NumPy 2.4.6, SciPy 1.17.1 and pandas 3.1.2. Skin alone needs only the
committed tables. For the mixtures, put R 4.6.1 with satuRn 1.20.0,
limma 3.68.4 and locfdr 1.1.8 on PATH. The existing external
[reference script](../mixtures/reference.R) handles calibration in R.
No warnings were observed in this replay.

```sh
export PYTHONPATH=src:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LC_ALL=C
python -m pytest -q tests/test_sensitivity.py
python -m benchmarks.sensitivity.replay --mixtures
```

Omit `--mixtures` for skin alone. With the archived dependencies the
benchmark exits 1 in either mode for the retained discrepancies. Check
the printed counts and the new outputs in `reports/latest/sensitivity/`.
The archived joint run produced the following SHA-256 digests.

```text
eadc50e44c4080ab0a8f09d55f3d9503e32fe0bbba67cfe35138ca67108bad2e  failures.csv
6c13aeee4f6ef0b95eaeacc5ca75cbea40a51dc1fbae8ee02b29a5847823d623  selection.csv
```

- [summary.json](summary.json) records SHA-256 digests of uncompressed
  input and reference CSVs, stage fits in location/scale order, windows,
  selected counts and ID hashes, and full-family comparisons. The skin
  loader checks the original digests, ordered IDs, regular tolerances and
  [failed ID list](../../reports/validated/gtex-skin-2026-12-21.json).
  The mixture replay regenerates shared regular inputs and checks the
  archived fits, maxima and failed IDs. The swaps always use the archived
  final pairs. The separate `refit` check uses a fresh Python fit on the
  same regular inputs. The windows come from this run's first-stage fits,
  with both frozen second-stage pairs evaluated on each window.
- `selection.csv` gives both inclusion masks per stage in input order.
  Hash the selected UTF-8 IDs joined by LF without a final newline.
  Reconstruct the initial windows from each regular table using the
  [central statistics](../../src/saturna/_empirical.py). The midpoint of R's recorded
  second window gives its first location. Divide the half-width by the
  width factor to recover its first scale. Evaluate each fit with
  SciPy's truncated normal log density on the same inclusive interval
  and selected z scores. The R-side reconstruction uses SciPy quantiles
  on R's regular inputs and is subject to floating-point rounding.
- `failures.csv` gives one row per original BH miss. Add the R replay
  residual, location effect, scale effect, their interaction and the
  remaining regular-input effect to recover the native BH difference.
  The interaction is the joint shift minus both single shifts. The last
  effect switches from R to Python inputs with the Python null fixed.
  A separate multiplier residual subtracts `(n/j) * driver_p_delta` from
  the native difference. Ranks start at one. Mixture IDs start at zero.

# Empirical correction in controlled bulk mixtures

Freeze these settings before the opt-in run. Use NumPy PCG64 seeds
64100–64123, 64200–64223 and 64300–64323 for null, weak and mixed cases.
Generate 200 genes with three isoforms each in two groups of four independent
libraries. Draw each sample's gene totals uniformly from integers 80 through
800. Use multinomial probabilities (0.25, 0.35, 0.40). In the first 30 genes
transfer 0, 0.03 or 0.15 from the second to the first isoform in group two.
Only the first two isoforms of those genes are alternatives for nonzero shifts.
Use an intercept and group contrast. Separately check 499 and 500 valid
tests with two- and three-isoform genes, and fixed extreme and degenerate tails.

Isolate calibration by supplying the same Saturna moderated statistics and
regular p-values to both estimators. Compare with satuRn 1.20.0 on R 4.6.1,
limma 3.68.4, locfdr 1.1.8. Require null location and scale errors below
1e-5, empirical and BH differences within 3e-8 plus 3e-6 relative, and
identical transcript decisions at BH < 0.05. Report all exceedances,
the largest absolute error for R empirical p ≤ 0.01 and all rejected fits.
Use the installed R implementation for reference only. Keep the independent
SciPy optimizer and the licensing boundary in NOTICE.md.

Estimate the mean per-run false discovery proportion (zero if no calls)
and power (undefined with no alternatives) separately for each tool. Use
24 independent replicates per condition, sample SD divided by the square
root of completed replicates for Monte Carlo SE, target ≤0.05. Report missed
targets and failed seeds without replacement. This is a precision target,
not a test of FDR control. A zero observed SE cannot exclude rare events.

Run `python benchmarks/mixtures/run.py` with the reference R environment
on PATH. The output is reports/latest/mixtures/replicates.csv. Compare
with the archived replicates.csv beside this document. Exit 1 indicates
a failed comparison. CI uses only `python -m pytest -q tests/test_mixtures.py`.
The case label `null` is a default missing-value marker in pandas, so read the
CSV with `pd.read_csv(path, keep_default_na=False, na_values=[""])`.

| Scenario | Mean FDP ± MCSE | Power ± MCSE | Limitation |
| --- | --- | --- | --- |
| Null | 0.0417 ± 0.0417 | undefined | Only one replicate had any calls |
| Weak | 0 ± 0 | 0.0313 ± 0.0117 | Very few true calls |
| Mixed | 0.0472 ± 0.0066 | 1 ± 0 | Strong effects saturate power |

All 72 fits completed. Both tools had identical decisions and met the
precision target. Null location and scale errors were below 4.1e-7.
All empirical probabilities passed, with maximum tail error 2.87e-8.
**The BH comparison failed** at seeds 64110, 64201, 64209 and 64216,
one adjusted value each. Maximum BH error was 1.97e-6 or less. R printed
72 warnings, one per replicate. Each is the benign data.frame message "row
names were found from a short variable and have been discarded", raised
because reference.R stores the named null parameters. satuRn's
p.adjust_empirical emitted no warnings on any of the 72 inputs. Keep the
original gate and investigate #10. The scope decision is recorded under
[Known limitations](../../docs/support.md#known-limitations).
These measurements isolate correction on shared inputs and do not validate
a complete R fit or biological FDR control.

## Calibration and BH diagnostic for #10

Run `python benchmarks/mixtures/trace.py` from the repository root using
the same pinned R environment. It replays the four archived failures and
writes reports/latest/mixtures/trace.csv. It first stops unless each
regenerated Python null matches the archived py_location and py_scale within
1e-8. Exit 1 means an original BH threshold still fails. The [observed trace](trace.csv) uses zero-based
transcript IDs and one-based ranks.

| Seed | Transcript | Rank | Empirical p difference (Python − R) | Absolute BH error | Allowed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64110 | 266 | 1 | 1.93e-9 | 1.158e-6 | 7.040e-7 |
| 64201 | 40 | 9 | -1.79e-8 | 1.196e-6 | 1.162e-6 |
| 64209 | 37 | 10 | 2.60e-8 | 1.557e-6 | 1.503e-6 |
| 64216 | 82 | 2 | -4.23e-9 | 1.270e-6 | 1.082e-6 |

In each case the transcript itself sets its adjusted value. Multiplication
by 600/rank explains the discrepancy. With R's empirical p-values, Python
reproduces BH within 1e-12 absolute. With R's null parameters, Python also
reproduces both empirical probabilities and BH within 1e-12.

The two second-stage intervals retain the same observations on the shared
z scores. An independent SciPy solve equates the truncated normal's first
two conditional moments to sample moments on each interval. The maximum
parameter distance to the corresponding root was 9.49e-10 for Python and
4.51e-7 for R. Changing intervals moved the root by at most 4.82e-8.
This isolates optimizer differences without translating locfdr code. The
original gate remains failed pending independent review.

For this diagnostic, reference.R now stores unnamed null parameters and two
interval bounds, so it no longer prints the data.frame warnings noted above.
tests/test_mixtures.py exercises the trace without R on synthetic outputs
whose fitted nulls differ only in location.

## Acceptance criteria for #5

| Criterion | Evidence |
| --- | --- |
| Seeded independent simulations covering all-null, mixed and weak signals and unequal gene totals | Frozen settings at the top of this document; `run.py` uses PCG64 seeds 64100–64323 and draws gene totals uniformly from 80 to 800 |
| 499/500-test switch | `test_auto_switch_with_valid_bulk_transcripts` (499 transcripts with a three-isoform gene, 500 with only two-isoform genes and 500 with three-isoform genes) and `test_switch_counts_valid_tests_not_rows` (one missing p-value or statistic among 500 rows disables the fit) |
| Replicates and uncertainty targets recorded before measuring | 24 replicates per condition, MCSE target ≤0.05, stated above and in the claim on #5 before the run |
| R versus Python null location, scale, empirical tail probabilities and BH decisions | `run.py` output archived in [replicates.csv](replicates.csv); summary above. Location and scale errors below 4.1e-7, maximum empirical tail error 2.87e-8, all 43,200 BH decisions identical. Four BH values fail the original gate (#10) |
| FDP and power with uncertainty, rejected fits retained | Scenario table above. All 72 fits completed, so no fits were rejected. Failed seeds are listed without replacement |
| Deterministic degeneracy and extreme-tail tests | `test_extreme_pvalues_transform_and_degenerate_tails_are_rejected` (zero and underflowing p-values, all-zero and constant statistics) and `test_few_extreme_statistics_leave_the_null_fit_stable` (see below) |
| Opt-in simulation command | `python benchmarks/mixtures/run.py`. CI runs only tests/test_mixtures.py |
| Independent optimizer and NOTICE.md boundary | src/saturna/_empirical.py uses SciPy L-BFGS-B. reference.R calls satuRn's locfdr routine only in the installed R package. trace.py solves moment equations independently with SciPy |

`test_few_extreme_statistics_leave_the_null_fit_stable` fits 2000 seeded
normal statistics with location 0.1 and scale 1.1 (seeds 64600–64602).
Adding statistics with |z| ≥ 10 or p = 0 leaves the fitted location, scale
and observation count identical, because they are filtered before the fit.
Adding five finite extremes between |z| = 6 and 9, all outside the
second-stage window, moves location and scale by less than 2.5e-3 (observed
at most 2.1e-3). That bound is about a tenth of the location's sampling SE.
The same test confirms that 10% contamination at z = 5 exceeds the bound.

## Limitations

| Limitation | Consequence |
| --- | --- |
| Shared moderated statistics feed both estimators | Measures calibration only, not a full R fit or moderation |
| Four BH values outside 3e-8 + 3e-6 relative (#10) | Original gate fails and stays failed. Decisions at 0.05 agree |
| 24 replicates per condition | MCSE target met, but rare false discovery events cannot be excluded |
| Null scenario had calls in one replicate only | Mean null FDP is driven by a single run |
| Weak signal power is about 3% | Little information about power near the detection limit |
| Mixed signal power saturates at 1 | No discrimination between tools at strong effects |
| One design (two groups of four), three isoforms, 200 genes | No claims for other designs, isoform counts or sizes |
| Robustness bound covers only a few extremes | Heavier contamination near the central window moves the fit more |
| Simulated multinomial counts | Not evidence of biological FDR control |

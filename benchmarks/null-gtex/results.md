# Results of the null study on real data, 2026-12-23

The [protocol](README.md) was written first. The numbers are in
[null-gtex-2026-12-23.json](../../reports/validated/null-gtex-2026-12-23.json), and one row per split
in null-gtex-2026-12-23.csv beside it. About 45,000 transcripts were tested in each split.

Bold numbers are an excess by the rule in the protocol. The columns are the mean share of p-values
below each level, the share of splits with at least one call at FDR 0.05 with its 95% interval, and
the mean and largest number of false calls.

| Design | Values | p < 0.05 | p < 0.01 | p < 0.001 | Any call | Mean | Most |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| 5 v 5 | regular | **0.0554** | 0.0105 | 0.0009 | 0.050 (0.024 to 0.090) | 0.12 | 9 |
| 5 v 5 | empirical | 0.0297 | 0.0046 | 0.0004 | 0.055 (0.028 to 0.096) | 0.15 | 6 |
| 10 v 10 | regular | **0.0569** | **0.0116** | 0.0012 | **0.090** (0.054 to 0.139) | 7.3 | 1,411 |
| 10 v 10 | empirical | 0.0379 | 0.0067 | 0.0007 | 0.080 (0.046 to 0.127) | 0.27 | 13 |

**Regular values.** With 10 against 10 samples, 9% of the splits had a false call, where at most 5% is
right. With 5 against 5 it was 5%.

**Empirical values were not clearly better in this respect.** They had a call in 5.5% and 8.0% of
the splits. Both intervals include 5%, so the rule finds no excess, but 200 splits cannot rule one
out. Fewer than 5% of the empirical p-values were below 0.05.

**A split can go badly wrong with regular values.** The splits differ far more from each other than
the averages suggest: between 2% and 22% of the regular p-values were below 0.05. In 38 of the 400
splits it was more than 10%. In the worst one, 1,411 transcripts were called at a regular FDR of
0.05. The two random halves probably differ in something that was not measured or not used here, such
as cell composition or sample quality. The empirical null was wide there (1.62) and left no call. The
largest number of empirical calls in any split was 13.

## Comparison with the simulated study

| | Simulated, 5 v 5 | Real, 5 v 5 | Simulated, 10 v 10 | Real, 10 v 10 |
| --- | ---: | ---: | ---: | ---: |
| Regular p < 0.05 | 6.5% and 7.2% | 5.5% | 6.9% and 8.1% | 5.7% |
| Range between data sets | 3.1% to 11.4% | 2.0% to 21.8% | 4.3% to 12.3% | 2.4% to 20.4% |
| Regular, any call | 6.4% and 6.4% | 5.0% | 11.2% and 13.2% | 9.0% |
| Empirical, any call | 2.4% and 0.8% | 5.5% | 1.8% and 1.0% | 8.0% |

The two simulated values are for `ordinary` and `noisy`. On average the excess of small regular p-values is
smaller in real data. The variation between splits is much larger, as expected
if genes vary together. The simulation was too kind to the empirical values: on real samples they had
false calls more often.

## When empirical calls appeared

This was looked at after the results were known and is an observation, not a test. The fitted null was
narrower than the standard normal (width below 1) in 146 of the 400 splits. The correction then makes
p-values smaller. 25 of the 27 splits with an empirical call were among these 146, and only 2 among the
254 others. In the simulated data the width was below 1 in 2% of the data sets. So a fitted width below 1
is a reason to doubt empirical calls. It is in `result.attrs["empirical_null"]["scale"]`, and
`plot_empirical_null` shows it.

## Comparison with satuRn

satuRn 1.22.0 analysed the first 5 splits of each size. **All limits were met.** The filter kept the
same transcripts, regular p-values differed by at most 4.1e-12 relative, the null by at most
1.5e-6 and empirical p-values by at most 6.0e-7. The calls were the same, but there was only one
regular and one empirical call in these ten splits. In 9 of the 10 the protocol excused the p-values
and the null (S5); they met the limits anyway.

Because these splits say so little about calls, the two extreme ones were added afterwards. They are
not part of the protocol. satuRn made the same 1,411 regular calls in split 34 of 10 against 10, and
the same 13 empirical calls in split 47. So these false calls come from the method and
not from the port.

The counts of calls in this study were made before the version number was raised to 0.2.0rc1, with
the same statistical code.

## Limits of this study

- One tissue, one quantifier and one annotation. The donors differ in age, sex, cause of death and
  time to preservation, none of which was used. A planned experiment may vary less.
- The splits share samples, so the intervals are approximate and probably too narrow.
- That the halves do not differ is true by design on average, not for each split. A call can reflect a
  real difference between the people in the two halves. For a study of a treatment it would still be a
  false one.
- Nothing is said about false discoveries among real differences, or about power.
- No independent statistician has reviewed the study.

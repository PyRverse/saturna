# Results of the null study, 2026-12-23

The [protocol](README.md) was written first. The numbers are in
[null-2026-12-23.json](../../reports/validated/null-2026-12-23.json), and one row per data
set in null-2026-12-23.csv.gz beside it.

**Regular p-values are too small in every design tested.** Between 6.3% and 8.1% of them were
below 0.05 where 5% should be. The excess grows with the number of samples and with the
noise. From 5 samples per group on it is larger, relative to the nominal level, for smaller
p-values.

**With 10 against 10 samples, regular results at FDR 0.05 gave false calls too often.** At
least one appeared in 11% (`ordinary`) and 13% (`noisy`) of the data sets, where at most 5% is
right. With 5 against 5 it was 6.4% in both settings, and the interval includes 5%. With 3
against 3 it was 4.4%.

**Empirical results showed no excess.** Slightly fewer than 5% of the p-values were below
0.05, and between 0.6% and 2.4% of the data sets had a call.

Bold numbers are an excess by the rule in the protocol. The columns are the share of p-values
below each level, the share of data sets with at least one call at FDR 0.05 with its 95%
interval, and the mean and largest number of false calls.

| Setting and design | Values | p < 0.05 | p < 0.01 | p < 0.001 | Any call | Mean | Most |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| `ordinary`, 3 v 3 | regular | **0.0626** | **0.0130** | **0.0012** | 0.044 (0.028 to 0.066) | 0.05 | 2 |
| `ordinary`, 3 v 3 | empirical | 0.0447 | 0.0074 | 0.0005 | 0.014 (0.006 to 0.029) | 0.02 | 2 |
| `ordinary`, 5 v 5 | regular | **0.0653** | **0.0143** | **0.0016** | 0.064 (0.044 to 0.089) | 0.09 | 4 |
| `ordinary`, 5 v 5 | empirical | 0.0456 | 0.0079 | 0.0006 | 0.024 (0.012 to 0.042) | 0.03 | 4 |
| `ordinary`, 10 v 10 | regular | **0.0691** | **0.0159** | **0.0019** | **0.112** (0.086 to 0.143) | 0.17 | 5 |
| `ordinary`, 10 v 10 | empirical | 0.0473 | 0.0085 | 0.0007 | 0.018 (0.008 to 0.034) | 0.02 | 2 |
| `noisy`, 3 v 3 | regular | **0.0634** | **0.0128** | 0.0011 | 0.044 (0.028 to 0.066) | 0.06 | 3 |
| `noisy`, 3 v 3 | empirical | 0.0410 | 0.0064 | 0.0004 | 0.006 (0.001 to 0.017) | 0.01 | 3 |
| `noisy`, 5 v 5 | regular | **0.0718** | **0.0158** | **0.0016** | 0.064 (0.044 to 0.089) | 0.09 | 4 |
| `noisy`, 5 v 5 | empirical | 0.0416 | 0.0066 | 0.0004 | 0.008 (0.002 to 0.020) | 0.01 | 2 |
| `noisy`, 10 v 10 | regular | **0.0806** | **0.0198** | **0.0025** | **0.132** (0.104 to 0.165) | 0.27 | 9 |
| `noisy`, 10 v 10 | empirical | 0.0438 | 0.0077 | 0.0005 | 0.010 (0.003 to 0.023) | 0.02 | 2 |

Standard errors of the shares below 0.05 are 0.0003 to 0.0006. Single data sets vary much
more: the regular share ranged from 0.024 to 0.123 between data sets. About 1,590 transcripts
were tested in an `ordinary` and 890 in a `noisy` data set. The fitted null had an average
width of 1.08 to 1.14.

Later, a [study with real samples](../null-gtex/results.md) found false empirical calls more often.

## Comparison with satuRn

satuRn 1.20.0 analysed the first 20 data sets of each design, 120 in all. All limits were met:
the filter kept the same transcripts, regular p-values differed by at most 4.6e-12, the null by
at most 6.2e-7 and empirical p-values by at most 3.7e-7. All calls were the same, 18 regular
and 4 empirical ones. So the excess is a property of the method and not of the port.

## A fault found on the way

In the first run, 6 of the 3,000 data sets had no empirical results. The optimizer had reached
the minimum, but its line search ended without reporting success. Such a fit is now accepted
if the gradient has vanished. All data sets were run again. Only the empirical values of those
6 changed.

## Limits of this study

- The settings were chosen by hand. Real data have correlated genes, outlying samples and
  hidden batches. In a pilot with real heart samples the results varied more
  (docs/support.md, Known limitations).
- Nothing differs in these data. False discovery rates among real differences, and power,
  were not studied.
- No fit ran away in any of the 3,000 data sets, so the refitting of such transcripts was not
  tested here.
- The random numbers depend on the NumPy version, so another version gives other data sets.
  This run used NumPy 2.5.5.
- No independent statistician has reviewed the study.

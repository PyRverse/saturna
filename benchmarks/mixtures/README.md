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

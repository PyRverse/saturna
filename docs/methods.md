# Numerical method

For transcript t in gene g and sample j, Saturna models the paired counts
`(count[t,j] + 1, sum_other_transcripts[g,j] + 1)` using a logit-link
quasi-binomial GLM. Samples with original gene total zero are omitted before
the one-count additions. A numeric design, given directly or built from a formula, defines
the linear predictor.
No library-size normalization precedes this within-gene usage model.

The optional filter before the fit follows edgeR's `filterByExpr` ([support.md](support.md#filter)).

Many transcripts are fitted at once in blocks of limited size. A sample without counts
for a gene gets weight zero, which gives the same result as leaving it out.

Grouped-binomial IRLS uses R's initial mean `(successes + 0.5)/(total + 1)`
and relative deviance convergence rule with tolerance 1e-8. Covariance is the
inverse last weighted design crossproduct, evaluated through a QR factor rather
than normal equations. Contrasts are normalized before inference; triangular
solves avoid cancellation in their variances. Pearson dispersion uses the final
working residuals and last stored IRLS weights, matching R's GLM conventions.
Saturna defaults to 100 iterations rather than R's 25.

If a fit does not converge, or the linear predictor of a used sample goes beyond ±30,
the transcript is refitted from zero with Newton steps that are halved until the
deviance falls. The added counts keep all proportions strictly between zero and one, so
a full-rank design has one finite maximum. A transcript for which this also fails has
missing results.

If the samples left for a gene do not identify every coefficient, redundant columns are
dropped from the right, as in R. The dropped columns are written as combinations of the
kept ones. A contrast is estimable if it has the same value whichever redundant columns
are dropped; otherwise it is reported as missing. A single coefficient is shown only if
it is identified by itself.

Across transcripts, nonrobust limma variance moderation estimates a scaled
inverse-chi-squared prior. Equal residual df uses the adjusted-log-variance
moment estimator; unequal df uses limma's newer weighted likelihood estimator.
The posterior combines residual and prior sums of squares. Infinite prior df
uses the common prior variance; fewer than three transcripts stay unmoderated.
Dispersions of zero are kept. As in limma, they are raised to a small floor only while
the prior is estimated. Transcripts without a fit are left out. The bounded minimizer
for unequal df uses the same constants as R's `optimize`, because the estimate is only
as precise as the stopping rule.

A numeric contrast c has estimate c′β, standard error
sqrt(c′ covariance_unscaled c × posterior variance), and a t statistic with
residual + prior df. Regular p-values are two-sided and adjusted by BH within
the tested contrast. Coefficients describe natural-log odds, not log2 expression
fold changes or raw usage differences.

The empirical path follows satuRn's sign convention
`z = qnorm(p / 2) * sign(t)` and excludes nonfinite z and |z| >= 10 from fitting.
It first estimates a truncated normal in a median/IQR-based window, then refits
using a window centered/scaled by the first estimate. The width factor is
`4.3 * exp(-0.26 * log10(N))`. This implementation minimizes the conditional
normal negative log likelihood with analytic derivatives using SciPy L-BFGS-B.
If its line search stops without success, the result is accepted only if the largest
element of the gradient is below 1e-7. It does not implement locfdr's Newton/covariance
routines or diagnostic plots.
Empirical p-values use the resulting centered/scaled z values and normal tails.

`stage_wise_test` works on the p-values of one contrast. A gene with n tested transcripts and
smallest p-value t gets the value `sum over genes g of (1 - (1 - t)^n_g)`, the expected number
of genes without changes with such a small value, divided by the number of genes observed with
one. Genes with at most alpha pass. If R of G genes pass, the transcripts of each are tested at
level alpha × R / G. Their sorted p-values are multiplied by `min(k, N - 2)`, where k is the
number of tested transcripts from this one on and N the number of transcripts of the gene, and
made nondecreasing. The table shows them divided by R / G.

The checked-in synthetic comparisons permit rtol=2e-8 and atol=2e-10 for fit and
regular-test quantities; empirical p-values/FDR permit rtol=3e-6 and atol=3e-8
because a different optimizer is used. These tolerances are regression gates,
not a proof of agreement on every dataset. The report records actual differences.
On the pasilla real data, the two empirical nulls differ by about 1e-6. locfdr
stops its Newton iterations once a step falls below 1e-5, so this is within its
precision. The difference grows in the tails, giving relative empirical p-value
differences up to 1.1e-5, above the synthetic tolerance (docs/realdata.md, D2).

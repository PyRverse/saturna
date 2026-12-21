# Ordered GTEx v8 contrasts for empirical BH coverage

Protocol for [#15](https://github.com/PyRverse/saturna/issues/15).
Merge this input-only plan before fitting any model to these contrasts.

[GSE172421](../gse172421/README.md) and the [skin contrast](../gtex-skin/results.md)
had no R empirical BH value in the required intervals. The
[artery contrast](../gtex-v8/results.md) stopped at its regular screen. Each
was a single attempt with no planned successor. This plan fixes a short ordered list
and a rule for moving through it, so the number of attempts is known in
advance and every attempt is reported.

## What changes from the earlier plans

- **Selection uses satuRn alone.** Coverage is a property of the reference
  values. A contrast is chosen from R's empirical BH values before Saturna is
  fitted to any candidate, so agreement cannot influence the choice.
- **No limit on the central z scale.** The earlier limit of 1.3 was a
  heuristic for avoiding datasets without empirical calls. It also rejects
  contrasts with many real differences, which are the ones likely to have
  adjusted values near 0.05. Step 2 checks coverage directly instead. The
  scale is still reported. The artery and skin outcomes stand, and neither
  contrast is reopened.
- **Expression is required at both sites.** Isoforms absent from one group
  push fitted probabilities to 0 or 1, as in GSE172421. The rule below uses
  counts only. The tested family therefore excludes site-specific isoforms.

The comparison tolerances, the 0.05 threshold and the coverage intervals are
unchanged.

## Candidates, in order

| Order | Name | First site | Second site | Transcripts | Genes |
| ---: | --- | --- | --- | ---: | ---: |
| 1 | `heart` | Heart - Atrial Appendage | Heart - Left Ventricle | 37,870 | 9,022 |
| 2 | `esophagus` | Esophagus - Mucosa | Esophagus - Muscularis | 40,544 | 9,375 |
| 3 | `muscle-heart` | Muscle - Skeletal | Heart - Left Ventricle | 33,210 | 8,197 |

The order runs from two sites of one organ to two different organs. It was set
from tissue identity and sample metadata. No usage statistic was computed.

## Rebuild outside Git

Download `counts.gz` and `samples.txt` with the
[pinned generations and SHA-256 digests](../gtex-v8/README.md#pin-the-public-inputs)
into a new directory named by `$work`. Keep counts, sample IDs and donor
metadata outside Git. Run from the repository root on Linux with Python 3.11,
the development dependencies, gzip and GNU cut.

```sh
python benchmarks/gtex-sequence/prepare_sequence.py "$work"
```

1. Exclude the 32 artery and 48 skin donors, reconstructed from metadata.
2. Select 24 pairs per candidate with the
   [skin matching rule](../gtex-skin/README.md#rebuild-outside-git): one pair
   per expression batch, distinct donors, RNA integrity ≥ 7 at both sites and
   a difference ≤ 0.2, ordered by SHA-256. Select in candidate order. A donor
   used by one candidate is unavailable to later ones, so the three cohorts
   contain 144 different donors.
3. Keep transcripts with at least 10 expected counts in at least 12 of the 24
   samples **at each site**. Then require at least two such transcripts per
   gene and a retained gene total ≥ 20 in every sample. Drop a gene if any
   retained isoform's usage range is ≤ 1e-10 within both sites. Record the
   first failed rule for each excluded row.
4. Write `$work/<name>/counts.csv` with the original count strings and
   `design.csv` with `sample_id,intercept,site` (site 0, then 1). Fit
   independent samples with contrast (0, 1), 46 residual df, no trend and no
   robust moderation. Pairs balance the sampling and are not modeled.

The script exits nonzero unless every digest, dimension and exclusion count
matches [hashes.json](hashes.json). `binary64` is the digest of the numeric
matrix in row-major order, little endian. Two builds gave identical files, and
R 4.6.1 parsed the same doubles for all three candidates.

## Run order and stopping rule

1. Take the next candidate. Verify its digests, then run satuRn 1.20.0
   (R 4.6.1, limma 3.68.4, locfdr 1.1.8) on the complete family, recovering
   the two-stage null as in the [skin reference](../gtex-skin/satuRn.R).
2. The candidate **qualifies** if both hold:
   - every test is finite, with absolute coefficients ≤ 30 and
     dispersions ≤ 1e6;
   - at least one unrounded R empirical BH value lies in [0.045, 0.05) and at
     least one in [0.05, 0.055].
3. If it does not qualify, archive its result and reason and return to step 1.
   If it qualifies, stop. Do not fit the later candidates.
4. Commit the R results and their digests before fitting Saturna. Then run
   Saturna on **every** candidate R was run on, including those that did not
   qualify, and report each comparison.

If no candidate qualifies, report that and leave #15 open. Do not add a
candidate, resample, change a filter or drop genes. A Saturna failure on the
qualifying candidate fails the comparison and does not move the sequence on.

## Comparison

Apply the [existing rules](../gtex-v8/README.md#comparison-and-decision-rule)
to each fitted candidate over all retained transcripts, with
`abs(Python - R) <= atol + rtol * abs(R)`:

| Quantity | Requirement |
| --- | --- |
| Transcript and gene IDs | identical and in the same order |
| Regular quantities and moderation prior | atol 2e-10, rtol 2e-8 |
| Empirical p and BH | atol 3e-8, rtol 3e-6 |
| Null location and scale | absolute error < 1e-5 each |
| Rejection sets at BH < 0.05, regular and empirical | identical |

Report numerical agreement, decision agreement and coverage as three separate
outcomes. Include maxima, every failing and discordant ID, the values nearest
0.05 with ties, warnings, versions, BLAS and digests. Exit nonzero if any
criterion fails.

Expect numerical failures. Small differences in the fitted null scale caused
1,507 empirical BH failures on skin ([analysis](../sensitivity/README.md)),
and the runtime has not changed. Those budgets stay as they are, and any
failure is reported as one.

## What a result can show

Agreement near 0.05 would show that the two implementations make the same
decisions on this family where small numerical differences could matter. It
would not show FDR control or biological truth. These sites differ in cell
composition, so a wide empirical null may reflect real differences. The
contrast is chosen for having values near the threshold and is not a random
sample of studies.

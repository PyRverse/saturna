# The comparisons again, with Bioconductor 3.24

All references in this repository were made with Bioconductor 3.23: satuRn 1.20.0, limma
3.68.4 and edgeR 4.10.7. Release 3.24 of 2026-11-26 has satuRn 1.22.0, limma 4.0.1 and edgeR
5.0.1. This benchmark repeats the main comparisons with those versions, under the same R
4.6.1. The pinned reference stays 3.23, and no committed reference file is replaced.

run.sh copies the repository, changes the version numbers in the copy, and runs the
unchanged R scripts there. check.sh runs the Python comparisons of the copy on the new R output.
compare.py also compares the new R output with the committed one, to separate changes in R from
differences between the languages.

| Part | Data |
| --- | --- |
| `fixtures` | reference/, reference/status, reference/design, reference/filter: every synthetic reference |
| `pasilla` | 10,003 filtered and all 10,107 transcripts, 7 samples |
| `gse172421` | 46,688 transcripts, 6 samples |
| `heart` | GTEx heart, 37,870 transcripts, 48 samples |
| `vignette` | The satuRn vignette from the count table to the figure |
| `filter` | `filterByExpr` on GSE172421 and three GTEx contrasts, five calls each |

```bash
bash benchmarks/bioc-3.24/run.sh "$work" "$gse" "$gtex" tx2gene.csv
bash benchmarks/bioc-3.24/check.sh "$work" "$gse" "$gtex"
python benchmarks/bioc-3.24/compare.py "$work" "$gse" --output reports/latest/bioc-3.24.json
```

`$work` is a new folder. `$gse`, `$gtex` and tx2gene.csv are the inputs described in
benchmarks/gse172421, benchmarks/gtex-sequence and benchmarks/vignette. `Rscript` must find the
3.24 packages first. The vignette also needs `$work/vignette-3.23`, the output of
benchmarks/vignette/reference.R with the 3.23 packages.

## Limits

Written on 2026-12-23 before any of these runs. Nothing is loosened for the newer packages.

**A. R 3.24 against R 3.23.** Every number within 2e-10 + 2e-8 x |3.23 value|, missing values in
the same places, the same calls at 0.05, the same transcripts kept by the filter.

**B. Saturna against R 3.24.** The limits each comparison already had against 3.23:

1. the test files of the synthetic references pass, and so does the parity report;
2. pasilla (all transcripts), GSE172421 and the vignette meet the criteria of
   benchmarks/unfiltered and benchmarks/vignette; `divergent="satuRn"` is used for GSE172421;
3. heart: regular values within 2e-10 + 2e-8 x |R|, null location and scale within 1e-5, and the
   same regular and empirical calls;
4. the filter keeps the same transcripts in all 20 calls.

Every call that differs is listed with its cause. For GSE172421 this includes the default
mode, which refits two transcripts and so differs from satuRn on purpose (S2 in
docs/support.md).

The older budget for empirical values, 3e-8 + 3e-6 x |R|, is reported. It has failed on
filtered and full pasilla, GSE172421, heart and the vignette with 3.23, and is expected to fail
again.

## A correction

The limits and the first form of run.sh were committed before the first run. While R was running,
check.sh was split off from run.sh. It was committed before any Python comparison started.
compare.py was committed only with the report. **Its first run ended with "failed" for limit A.**
The cause was the script: it counted eight empty entries (`test_error`, where no error occurred)
in runtime.json of reference/status as different, although they are empty in both files. Nothing
else was beyond a limit. The script was corrected and run again on the same R output. The limits
did not change.

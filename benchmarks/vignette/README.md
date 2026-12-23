# The satuRn vignette in both languages

reference.R follows the vignette of satuRn 1.20.0 from the count table to the tested
contrasts and the usage plots. compare.py does the same steps in Python from the same count
table, and compares each step. benchmarks/unfiltered already compared fits and tests on
data that R had filtered; here Python filters, builds the design and picks the transcripts
itself.

| Step | R | Python |
| --- | --- | --- |
| Drop genes with one transcript | `duplicated` | `Series.duplicated` |
| Filter | `edgeR::filterByExpr` | `filter_transcripts` |
| Fit `~ 0 + group` | `fitDTU` | `fit_dtu` |
| Two contrasts | `limma::makeContrasts`, `testDTU` | `test_dtu` with text |
| Top transcripts | `order(empirical_pval)` | `sort_values` |
| Usage plots | `plotDTU` | `plot_dtu` |

After filtering, the vignette drops genes with one transcript once more. Python leaves them
in, where they get the status `single_transcript`.

```bash
Rscript --vanilla benchmarks/vignette/reference.R tx2gene.csv "$vignette"
python benchmarks/vignette/compare.py "$vignette"
```

The data are the 60 cells that ship with satuRn. tx2gene.csv has the columns isoform_id
and gene_id for every transcript of Ensembl 98 mouse genes (GRCm38.98), without version
suffixes; it takes the place of the vignette's AnnotationHub download. The terms of the
cell data were not checked, so the counts and full results are not stored here. The report
has numbers of transcripts, largest differences, and the identifiers of the ten top
transcripts.

These are single cells. The comparison shows that both tools compute the same numbers. It
does not make single-cell use supported (docs/support.md). stageR, the last and optional
part of the vignette, is compared in benchmarks/stagewise.

## Limits

Written on 2026-12-23 before compare.py was run. The numbers after filtering were already
known to agree from benchmarks/unfiltered.

1. Python keeps exactly the transcripts that `filterByExpr` keeps.
2. The rows that only Python has afterwards all have the status `single_transcript`.
   The other rows are the same transcripts, with missing results in the same places.
3. Estimates, standard errors, degrees of freedom, t, p and BH values agree within
   2e-10 + 2e-8 x |R|.
4. The calls at 0.05 are identical, for regular and for empirical BH values. Every call
   that differs is listed.
5. The location and scale of the empirical null differ by less than 1e-5.
6. The ten transcripts with the smallest empirical p-values are the same, in the same order.
7. For the three transcripts of the vignette's figure and the six top ones, the plotted
   usage, gene totals and fitted usage agree within 1e-9 with the data in R's plots.

reference.R was corrected once after these limits were written, in the commit that has the
report. It read the plotted values from the data of the whole plot, but satuRn adds the fitted
usage only to the data of the last layer. It now reads that layer. The limits did not change.

The older budget for empirical values, 3e-8 + 3e-6 x |R|, is reported and is no criterion.
It failed on these data before.

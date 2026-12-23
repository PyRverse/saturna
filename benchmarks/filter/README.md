# The filter on larger real data

reference/filter compares `filter_transcripts` with edgeR's `filterByExpr` on small inputs
and pasilla. This benchmark repeats it on the inputs of two older ones: GSE172421
(46,688 transcripts, 6 samples; benchmarks/gse172421) and the three GTEx v8 contrasts of
benchmarks/gtex-sequence (48 samples each). The vignette data are in benchmarks/vignette.

Each argument is a folder with counts.csv and design.csv, as the older benchmarks write
them. The last column of the design is the group.

```bash
Rscript --vanilla benchmarks/filter/filter.R "$out" "$gse" "$heart" "$esophagus" "$muscle"
python benchmarks/filter/compare.py "$out" "$gse" "$heart" "$esophagus" "$muscle"
```

Five calls are made on each: by group and by design with the default settings, the strict
settings of the satuRn vignette (`min.count = 10, min.total.count = 30, large.n = 20`),
`min.count = 100`, and no group at all.

**Limit**, written on 2026-12-23 before the run: the same transcripts are kept in every
call, without exception.

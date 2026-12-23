# Inputs with transcripts that cannot be fitted normally

The older benchmarks removed difficult genes first, because one of them stopped the
whole run. These three comparisons keep them.

| Name | Input | Difficult cases |
| --- | --- | --- |
| pasilla | All 10,107 committed pasilla transcripts | 104 transcripts with zero dispersion |
| gse172421 | The 46,688 transcripts of benchmarks/gse172421 | Two runaway fits |
| vignette | The filtered data of the satuRn vignette, 9,151 transcripts in 60 cells | One gene without counts in a whole group; many cells without counts for a gene |

The vignette data are single cells. They are used only because they are satuRn's own
example. Agreement on them is numerical agreement with satuRn and does not make
single-cell use supported (see docs/support.md).

```bash
python benchmarks/unfiltered/compare.py pasilla
python benchmarks/unfiltered/compare.py gse172421 --input "$gse"
Rscript --vanilla benchmarks/unfiltered/vignette.R tx2gene.csv "$vignette"
python benchmarks/unfiltered/compare.py vignette --input "$vignette"
Rscript --vanilla benchmarks/unfiltered/reorder.R reordering.csv
```

`$gse` is the folder written by benchmarks/gse172421/check.R. tx2gene.csv has the
columns isoform_id and gene_id for every transcript of Ensembl 98 mouse genes
(GRCm38.98), without version suffixes. The vignette counts ship with satuRn; the terms
of the underlying data were not checked, so neither they nor derived tables are
stored here.

reorder.R measures how far satuRn itself moves when the pasilla samples are reordered.
Results are in docs/realdata.md.

previous.py measures how far results moved from an older version of Saturna, on the
archived inputs that the older version accepts: the synthetic sets, filtered pasilla,
GSE172421 without the genes in benchmarks/gse172421/posthoc-genes.txt, and the three GTEx
contrasts. Run it once with each version, then compare the two files. The folders are
those made by the scripts in the benchmark folders of the same data; any may be left out.

```bash
git worktree add ../saturna-rc2 v0.1.0rc2
set -- --gse172421 "$gse" --artery "$artery" --skin "$skin" --heart "$heart"
PYTHONPATH=../saturna-rc2/src python benchmarks/unfiltered/previous.py fit old.npz "$@"
PYTHONPATH=src python benchmarks/unfiltered/previous.py fit new.npz "$@"
python benchmarks/unfiltered/previous.py compare old.npz new.npz
```

## Limits

Written on 2026-12-22 before compare.py was run. Trial code had already been compared
with satuRn on these data, so the outcome was not unknown.

1. The same transcripts have missing results, apart from the differences listed in
   docs/support.md.
2. Every regular quantity agrees within 2e-10 + 2e-8 x |R|, and the calls at BH 0.05
   are identical. For gse172421 this applies to `divergent="satuRn"`.
3. Empirical calls at 0.05 are identical and the null location and scale differ by
   less than 1e-5. The older budget of 3e-8 + 3e-6 x |R| for empirical values is
   applied too and reported. It has failed on earlier real data.

For gse172421 the default mode is also run. It changes the variance prior on
purpose, so only the coefficients and dispersions of the transcripts that were not
refitted have a limit (the one in 2). The effect on calls is reported.

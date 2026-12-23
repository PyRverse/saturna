# Tutorial

This page goes from a table of transcript counts to a table of results and a figure, first
with a small bulk example and then with the steps of satuRn's own vignette, next to the R
calls. Every Python block is run by the test suite.

This page needs version 0.2.0rc1, which is not yet released: 0.1.0rc2 has no formulas, filter,
plots or two-stage test. Until then, install from a source checkout. Formulas and plots use two
optional packages, formulaic and matplotlib:

```bash
python -m pip install -e ".[formula,plot]"
```

**Independent bulk samples only.** Single-cell use is not supported until it has been
tested with several donors. The satuRn vignette uses single cells. It is shown below to
help R users find the matching calls, not as advice for such data.

## A bulk study

### Example data

You need two files: counts with one row per transcript, and a table with one row per
sample. This block writes small simulated ones, so skip it if you have your own. In the
first 40 of 400 genes, two transcripts swap places in the treated samples.

```python
import numpy as np
import pandas as pd

rng = np.random.default_rng(1)
samples = pd.DataFrame({
    "sample": [f"s{i}" for i in range(1, 11)],
    "group": ["control"] * 5 + ["treated"] * 5,
    "batch": ["b1", "b2"] * 5,
})
rows = []
for gene in range(400):
    usage = np.tile(rng.dirichlet([2, 2, 2]), (10, 1))
    if gene < 40:
        usage[5:] = usage[5:, [1, 0, 2]]
    total = rng.negative_binomial(5, 5 / (5 + rng.lognormal(5, 1.5)), size=10)
    reads = rng.multinomial(total, [rng.dirichlet(50 * u + 0.01) for u in usage]).T
    rows += [[f"tx{gene}.{k}", f"gene{gene}", *reads[k]] for k in range(3)]
counts = pd.DataFrame(rows, columns=["transcript", "gene", *samples["sample"]])
counts.to_csv("counts.csv", index=False)
samples.to_csv("samples.csv", index=False)
```

### Read and filter

```python
from saturna import filter_transcripts, fit_dtu, plot_dtu, plot_empirical_null, test_dtu

counts = pd.read_csv("counts.csv", index_col="transcript")
genes = counts.pop("gene")
samples = pd.read_csv("samples.csv", index_col="sample")

keep = filter_transcripts(counts, group=samples["group"])
print(f"{keep.sum()} of {len(keep)} transcripts have enough reads")
counts, genes = counts[keep], genes[keep]
```

`filter_transcripts` uses the rule of edgeR's `filterByExpr`: about 10 reads at the median
library size, in at least as many samples as the smallest group has. Samples are matched by
name, so the two files can have different orders.

Usage is a share of the gene's reads, so a gene with one transcript cannot be tested. In R
you remove such genes yourself, before and after filtering. Here they can stay. They get the
status `single_transcript`, have missing results, and do not influence the others.

### Fit and test

```python
fit = fit_dtu(counts, genes, "~ batch + group", samples=samples)
print(fit.coefficient_names)
print(fit.reference_levels)

result = test_dtu(fit, "grouptreated")
print(result.attrs["status_counts"])
print(result.sort_values("empirical_pvalue").head())
```

`grouptreated` compares treated with control, because `control` comes first in
the alphabet. `fit.reference_levels` shows this. Use `pandas.Categorical` to choose another
reference, or `test_dtu(fit, "-grouptreated")` for the opposite direction.

The important columns are:

- `estimate`: change in the log odds of usage. Above zero, treated samples use the
  transcript more;
- `fdr`: the adjusted regular p-value;
- `empirical_fdr`: the same after correction with the empirical null. The authors of satuRn
  recommend this one. It needs at least 500 tested transcripts;
- `status`: `ok`, or why a transcript needs attention. The
  [list](support.md#status-of-each-transcript) explains each value.

### Check the empirical null

The correction assumes that most transcripts do not change, so that the middle of all
z-scores shows what "no change" looks like. Look at the fit before you trust it:

```python
ax = plot_empirical_null(result)
ax.figure.savefig("null.png", dpi=100)
```

![Histogram of z-scores with the fitted null and the standard normal](images/null.png)

The fitted curve should follow the middle of the histogram. Its centre should be near 0. A
width well above 1 means that the regular p-values are too small. A missing covariate is one
possible reason. A width below 1 makes p-values smaller, and most
[false empirical calls on real samples](../benchmarks/null-gtex/results.md) came from such fits.
`plot_empirical_null(result, adjusted=True)` shows the z-scores after correction,
which should follow the standard normal.

### Save the table and a figure

```python
hits = result[result["empirical_fdr"] < 0.05].sort_values("empirical_pvalue")
print(f"{len(hits)} transcripts in {hits['gene_id'].nunique()} genes")
result.sort_values("empirical_pvalue").to_csv("results.csv")

figure = plot_dtu(counts, fit, result, samples["group"], top=3)
figure.savefig("usage.png", dpi=100)
```

![Usage of three transcripts in both groups](images/usage.png)

Each point is a sample, and its area grows with the reads of the gene. The diamond is the
usage fitted by the model and the line is the median. Use `transcripts=` or `genes=` to
choose what to draw. A CSV file does not keep `result.attrs`, which has the fitted null, so
draw that plot first.

With few samples per group, treat single calls with care: see
[how often false calls happen](support.md#known-limitations).

### Genes first, then their transcripts

The table above treats every transcript as a separate question. Often the first question is
which genes changed. `stage_wise_test` does what satuRn's guide does with stageR: it finds the
genes, and then looks for the transcripts responsible only within those genes.

```python
from saturna import stage_wise_test

staged = stage_wise_test(result, alpha=0.05)
print(staged.attrs["stage_wise"])
found = staged[staged["transcript_significant"]].sort_values("gene_fdr")
print(found[["gene_id", "gene_fdr", "transcript_pvalue_adjusted"]].head())
```

- `gene_fdr` belongs to the gene and is repeated for each of its transcripts.
- `transcript_pvalue_adjusted` can only be compared with the `alpha` of this call. It is missing
  for transcripts of genes that did not pass.
- A gene can pass without any single transcript passing.
- In a gene with two transcripts, both pass together with the gene, and their adjusted p-value
  is zero. One share cannot change without the other.

Choose between `empirical_fdr` and this table before you look at the results. It uses the
empirical p-values; with fewer than 500 tested transcripts there are none, and
`pvalues="regular"` has to be given. See [two-stage testing](support.md#two-stage-testing).

## The satuRn vignette, step by step

The R code is that of satuRn 1.20.0, slightly shortened. The Python code reads three
files that you export from R once:

```r
data(Tasic_counts_vignette); data(Tasic_metadata_vignette)
write.csv(as.matrix(Tasic_counts_vignette), "tasic_counts.csv")
write.csv(Tasic_metadata_vignette, "tasic_cells.csv", row.names = FALSE)
write.csv(txInfo[, c("isoform_id", "gene_id")], "tx2gene.csv", row.names = FALSE)
```

`txInfo` is the vignette's table of transcripts and genes from AnnotationHub.

### Import, and drop genes with one transcript

```r
rownames(counts) <- sub("\\..*", "", rownames(counts))
txInfo <- txInfo[txInfo$isoform_id %in% rownames(counts), ]
txInfo <- subset(txInfo, duplicated(gene_id) | duplicated(gene_id, fromLast = TRUE))
counts <- counts[which(rownames(counts) %in% txInfo$isoform_id), ]
```

```python
counts = pd.read_csv("tasic_counts.csv", index_col=0)
cells = pd.read_csv("tasic_cells.csv", index_col="sample_name")
tx2gene = pd.read_csv("tx2gene.csv", index_col="isoform_id")["gene_id"]

counts.index = counts.index.str.replace(r"\..*", "", regex=True)
counts = counts[counts.index.isin(tx2gene.index)]
genes = tx2gene[counts.index]
several = genes.duplicated(keep=False)
counts, genes = counts[several], genes[several]
```

Dropping them here is only needed to reproduce the vignette exactly, because their reads
count towards the library sizes that the filter uses.

### Filter

```r
keep <- filterByExpr(counts, design = NULL, group = info$brain_region, lib.size = NULL,
                     min.count = 10, min.total.count = 30, large.n = 20, min.prop = 0.7)
counts <- counts[keep, ]
# ... and once more drop genes with one transcript
```

```python
keep = filter_transcripts(counts, group=cells["brain_region"], min_count=10,
                          min_total_count=30, large_n=20, min_prop=0.7)
counts, genes = counts[keep], genes[keep]
```

### Fit

```r
info$group <- paste(info$brain_region, info$cluster, sep = ".")
sumExp <- SummarizedExperiment(assays = list(counts = counts), colData = info,
                               rowData = txInfo)
sumExp <- fitDTU(sumExp, formula = ~ 0 + group)
```

```python
cells["group"] = cells["brain_region"] + "." + cells["cluster"]
fit = fit_dtu(counts, genes, "~ 0 + group", samples=cells)
```

### Two contrasts

```r
L <- limma::makeContrasts(
    Contrast1 = VISp.L5_IT_VISp_Hsd11b1_Endou - ALM.L5_IT_ALM_Tnc,
    Contrast2 = VISp.L5_IT_VISp_Hsd11b1_Endou - ALM.L5_IT_ALM_Tmem163_Dmrtb1,
    levels = design)
sumExp <- testDTU(sumExp, contrasts = L, diagplot1 = TRUE, diagplot2 = TRUE, sort = FALSE)
head(rowData(sumExp)[["fitDTUResult_Contrast1"]])
```

```python
results = test_dtu(fit, {
    "Contrast1": "groupVISp.L5_IT_VISp_Hsd11b1_Endou - groupALM.L5_IT_ALM_Tnc",
    "Contrast2": "groupVISp.L5_IT_VISp_Hsd11b1_Endou - groupALM.L5_IT_ALM_Tmem163_Dmrtb1",
})
first = results["Contrast1"]
print(first.head())
plot_empirical_null(first)                 # diagplot1
plot_empirical_null(first, adjusted=True)  # diagplot2
```

satuRn 1.20.0 draws the wrong curve in `diagplot2`. It divides by the third number of its
null fit, which is the share of null transcripts and not a width. The curve is then not the
standard normal it is meant to be. Saturna draws the standard normal. satuRn's p-values
are not affected. The first plot has no central matching estimate and no smoothed
density, which satuRn takes from locfdr.

### Plot usage

```r
group1 <- colnames(sumExp)[sumExp$group == "VISp.L5_IT_VISp_Hsd11b1_Endou"]
group2 <- colnames(sumExp)[sumExp$group == "ALM.L5_IT_ALM_Tnc"]
plotDTU(sumExp, contrast = "Contrast1", groups = list(group1, group2),
        coefficients = list(c(0, 0, 1), c(0, 1, 0)), summaryStat = "model",
        transcripts = c("ENSMUST00000081554", "ENSMUST00000195963", "ENSMUST00000132062"))
```

```python
figure = plot_dtu(
    counts, fit, first, cells["group"],
    levels=["VISp.L5_IT_VISp_Hsd11b1_Endou", "ALM.L5_IT_ALM_Tnc"],
    transcripts=["ENSMUST00000081554", "ENSMUST00000195963", "ENSMUST00000132062"],
)
```

There is no need for `coefficients`. The fitted usage of a group comes from the average design
row of its samples.

### Two-stage testing

```r
pvals <- rowData(sumExp)[["fitDTUResult_Contrast1"]]$empirical_pval
geneID <- factor(rowData(sumExp)$gene_id)
geneSplit <- split(seq(along = geneID), geneID)
pGene <- sapply(geneSplit, function(i) min(pvals[i]))
pGene[is.na(pGene)] <- 1
theta <- unique(sort(pGene))
q <- DEXSeq:::perGeneQValueExact(pGene, theta, geneSplit)
qScreen <- pmin(1, q[match(pGene, theta)])
names(qScreen) <- names(geneSplit)
tx2gene <- as.data.frame(rowData(sumExp)[c("isoform_id", "gene_id")])
pConfirmation <- matrix(pvals, ncol = 1, dimnames = list(rownames(tx2gene), "transcript"))
stageRObj <- stageR::stageRTx(pScreen = qScreen, pConfirmation = pConfirmation,
                              pScreenAdjusted = TRUE, tx2gene = tx2gene)
stageRObj <- stageR::stageWiseAdjustment(stageRObj, method = "dtu", alpha = 0.05,
                                         allowNA = TRUE)
padj <- stageR::getAdjustedPValues(stageRObj, order = TRUE, onlySignificantGenes = FALSE)
```

```python
staged = stage_wise_test(first, alpha=0.05)
print(staged.sort_values(["gene_fdr", "transcript_pvalue_adjusted"]).head())
```

The vignette gives a gene the p-value 1 if one of its transcripts has no result. Saturna leaves
transcripts without a result out, which changes `gene_fdr` a little
([S12](support.md#named-differences-from-saturn)).

### Does it give the same numbers?

Yes, on the vignette's data, with one allowance: empirical values differ slightly, as
described under [known limitations](support.md#known-limitations). The
[comparison](realdata.md#the-saturn-vignette-from-start-to-end-2026-12-23) lists every step, and
[another one](realdata.md#two-stage-testing-2026-12-23) covers the two-stage test.

## Sparse counts

`counts` can also be a SciPy sparse matrix, with transcripts in rows. The results are
identical. It has no labels, so genes, transcript IDs and samples must be in the order of the
matrix:

```python
from scipy import sparse

thin = sparse.csr_matrix(counts)
fit = fit_dtu(thin, genes.to_numpy(), "~ 0 + group", samples=cells, transcript_ids=counts.index)
```

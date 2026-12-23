# satuRn 1.20.0 on the exported data sets; see README.md.
# Usage: Rscript --vanilla satuRn.R <folder written by run.py export>
suppressPackageStartupMessages({
    library(satuRn); library(SummarizedExperiment); library(edgeR); library(jsonlite)
})
work <- commandArgs(TRUE)[1]
fmt <- function(x) sprintf("%.17g", x)
pdf(NULL)
null <- list()
for (folder in list.dirs(work, recursive = FALSE)) {
    table <- read.csv(file.path(folder, "counts.csv"), row.names = 1)
    genes <- table$gene_id
    counts <- as.matrix(table[, -1])
    group <- factor(rep(c("a", "b"), each = ncol(counts) / 2))
    keep <- filterByExpr(counts, group = group)
    write.csv(data.frame(keep = keep), file.path(folder, "keep.csv"), quote = FALSE)
    counts <- counts[keep, ]
    genes <- genes[keep]
    several <- genes %in% genes[duplicated(genes)] & rowsum(rowSums(counts), genes)[genes, 1] > 0
    counts <- counts[several, ]
    se <- SummarizedExperiment(
        list(counts = counts), colData = DataFrame(group, row.names = colnames(counts)),
        rowData = DataFrame(isoform_id = rownames(counts), gene_id = genes[several]))
    se <- suppressWarnings(fitDTU(se, ~ group, parallel = FALSE, verbose = FALSE))
    se <- suppressWarnings(testDTU(se, cbind(b = c(0, 1))))
    r <- rowData(se)[["fitDTUResult_b"]]
    write.csv(data.frame(lapply(r, fmt), row.names = rownames(counts)),
              file.path(folder, "result.csv"), quote = FALSE)
    # Two z-scores on either side of the centre give satuRn's null, which it does not return.
    z <- qnorm(r$pval / 2) * sign(r$t)
    e <- qnorm(r$empirical_pval / 2)
    low <- which.min(abs(z + 2.5))
    high <- which.min(abs(z - 2.5))
    scale <- (z[high] - z[low]) / -(e[high] + e[low])
    null[[basename(folder)]] <- list(location = z[low] - scale * e[low], scale = scale)
}
versions <- vapply(c("satuRn", "limma", "edgeR"), function(x) as.character(packageVersion(x)), "")
write_json(list(R = as.character(getRversion()), packages = as.list(versions), null = null),
           file.path(work, "runtime.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

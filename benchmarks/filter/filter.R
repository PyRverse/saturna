# Run filterByExpr on real count tables; see README.md.
# Usage: Rscript --vanilla filter.R <output folder> <input folder>...
suppressPackageStartupMessages({library(edgeR); library(jsonlite)})
args <- commandArgs(TRUE)
dir.create(args[1], showWarnings = FALSE, recursive = TRUE)
keep <- lapply(args[-1], function(folder) {
    counts <- read.csv(file.path(folder, "counts.csv"), row.names = 1, check.names = FALSE)
    counts <- as.matrix(counts[, names(counts) != "gene_id"])
    design <- as.matrix(read.csv(file.path(folder, "design.csv"), row.names = 1))
    stopifnot(identical(rownames(design), colnames(counts)))
    group <- design[, ncol(design)]
    calls <- list(group = filterByExpr(counts, group = group),
                  design = filterByExpr(counts, design = design),
                  vignette = filterByExpr(counts, group = group, min.count = 10,
                                          min.total.count = 30, large.n = 20, min.prop = 0.7),
                  high = filterByExpr(counts, group = group, min.count = 100),
                  none = suppressMessages(filterByExpr(counts)))
    lapply(calls, function(x) unname(which(x)))
})
write_json(list(edgeR = as.character(packageVersion("edgeR")), keep = keep),
           file.path(args[1], "keep.json"), auto_unbox = TRUE)

# The satuRn 1.20.0 vignette without its stageR part; see README.md.
# Usage: Rscript --vanilla reference.R <tx2gene.csv> <output folder>
suppressPackageStartupMessages({
    library(satuRn); library(SummarizedExperiment); library(edgeR); library(limma)
    library(jsonlite)
})
args <- commandArgs(TRUE)
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
fmt <- function(x) sprintf("%.17g", x)
save <- function(x, name) write.csv(x, file.path(out, name), quote = FALSE, row.names = FALSE)

data(Tasic_counts_vignette)
data(Tasic_metadata_vignette)
counts <- as.matrix(Tasic_counts_vignette)
info <- Tasic_metadata_vignette
stopifnot(all(info$sample_name == colnames(counts)))
save(data.frame(isoform_id = rownames(counts), apply(counts, 2, fmt), check.names = FALSE),
     "counts.csv")
save(info[, c("sample_name", "brain_region", "cluster")], "cells.csv")
txInfo <- read.csv(args[1])[, c("isoform_id", "gene_id")]
save(txInfo, "tx2gene.csv")

# From here on the vignette's own steps.
rownames(counts) <- sub("\\..*", "", rownames(counts))
txInfo <- txInfo[txInfo$isoform_id %in% rownames(counts), ]
txInfo <- subset(txInfo, duplicated(gene_id) | duplicated(gene_id, fromLast = TRUE))
counts <- counts[which(rownames(counts) %in% txInfo$isoform_id), ]
keep <- filterByExpr(counts, design = NULL, group = info$brain_region, lib.size = NULL,
                     min.count = 10, min.total.count = 30, large.n = 20, min.prop = 0.7)
save(data.frame(isoform_id = rownames(counts), keep = keep), "keep.csv")
counts <- counts[keep, ]
txInfo <- txInfo[which(txInfo$isoform_id %in% rownames(counts)), ]
txInfo <- subset(txInfo, duplicated(gene_id) | duplicated(gene_id, fromLast = TRUE))
counts <- counts[which(rownames(counts) %in% txInfo$isoform_id), ]
txInfo <- txInfo[match(rownames(counts), txInfo$isoform_id), ]
info$group <- paste(info$brain_region, info$cluster, sep = ".")
sumExp <- SummarizedExperiment(assays = list(counts = counts), colData = info, rowData = txInfo)
seconds <- system.time(
    sumExp <- suppressWarnings(fitDTU(sumExp, formula = ~ 0 + group, parallel = FALSE,
                                      verbose = FALSE)))[["user.self"]]
group <- as.factor(info$group)
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
L <- makeContrasts(
    Contrast1 = VISp.L5_IT_VISp_Hsd11b1_Endou - ALM.L5_IT_ALM_Tnc,
    Contrast2 = VISp.L5_IT_VISp_Hsd11b1_Endou - ALM.L5_IT_ALM_Tmem163_Dmrtb1,
    levels = design)
pdf(NULL)
sumExp <- suppressWarnings(testDTU(sumExp, contrasts = L, diagplot1 = TRUE, diagplot2 = TRUE,
                                   sort = FALSE))
results <- lapply(c(Contrast1 = "Contrast1", Contrast2 = "Contrast2"), function(name)
    rowData(sumExp)[[paste0("fitDTUResult_", name)]])
for (name in names(results)) {
    save(data.frame(isoform_id = rownames(sumExp), as.data.frame(lapply(results[[name]], fmt))),
         paste0(name, ".csv"))
}

cells <- function(name) colnames(sumExp)[sumExp$group == name]
draw <- function(...) {
    plotDTU(sumExp, contrast = "Contrast1",
            groups = list(cells("VISp.L5_IT_VISp_Hsd11b1_Endou"), cells("ALM.L5_IT_ALM_Tnc")),
            coefficients = list(c(0, 0, 1), c(0, 1, 0)), summaryStat = "model", ...)
}
plots <- c(draw(transcripts = c("ENSMUST00000081554", "ENSMUST00000195963",
                                "ENSMUST00000132062")), draw(top.n = 6))
invisible(dev.off())
plotted <- do.call(rbind, lapply(plots, function(p) {
    d <- p$layers[[length(p$layers)]]$data  # the last layer has the fitted usage
    data.frame(isoform_id = d$variable, cell = rownames(d), group = d$group,
               usage = fmt(d$usage), total = fmt(d$totalCount), fitted = fmt(d$modelled_value))
}))
save(unique(plotted), "plotted.csv")

# satuRn does not return its fitted null. |z - location| / scale = -e holds for every
# transcript, so one z on each side of the centre gives both numbers.
null <- lapply(results, function(r) {
    z <- qnorm(r$pval / 2) * sign(r$t)
    e <- qnorm(r$empirical_pval / 2)
    low <- which.min(abs(z + 3))
    high <- which.min(abs(z - 3))
    scale <- (z[high] - z[low]) / -(e[high] + e[low])
    list(location = z[low] - scale * e[low], scale = scale)
})
versions <- vapply(c("satuRn", "limma", "edgeR"), function(x) as.character(packageVersion(x)), "")
write_json(list(R = as.character(getRversion()), packages = as.list(versions), null = null,
                fit_cpu_seconds = seconds),
           file.path(out, "runtime.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

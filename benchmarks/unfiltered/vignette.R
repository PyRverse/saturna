# satuRn 1.20.0 on the data and filter of its own vignette; see README.md.
# Usage: Rscript --vanilla vignette.R <tx2gene.csv> <output folder>
suppressPackageStartupMessages({
    library(satuRn); library(SummarizedExperiment); library(edgeR); library(jsonlite)
})
args <- commandArgs(TRUE)
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
fmt <- function(x) sprintf("%.17g", x)
several <- function(x) x[x$gene_id %in% x$gene_id[duplicated(x$gene_id)], ]

data(Tasic_counts_vignette)
data(Tasic_metadata_vignette)
counts <- as.matrix(Tasic_counts_vignette)
info <- Tasic_metadata_vignette
rownames(counts) <- sub("\\..*", "", rownames(counts))
tx <- read.csv(args[1])[, c("isoform_id", "gene_id")]
tx <- several(tx[tx$isoform_id %in% rownames(counts), ])
counts <- counts[rownames(counts) %in% tx$isoform_id, ]
keep <- filterByExpr(counts, design = NULL, group = info$brain_region, lib.size = NULL,
                     min.count = 10, min.total.count = 30, large.n = 20, min.prop = 0.7)
counts <- counts[keep, ]
tx <- several(tx[tx$isoform_id %in% rownames(counts), ])
counts <- counts[rownames(counts) %in% tx$isoform_id, ]
tx <- tx[match(rownames(counts), tx$isoform_id), ]

stopifnot(all(info$sample_name == colnames(counts)))
rownames(info) <- info$sample_name
info$group <- factor(paste(info$brain_region, info$cluster, sep = "."))
design <- model.matrix(~ 0 + group, info)
se <- SummarizedExperiment(list(counts = counts), colData = info, rowData = tx)
se <- suppressWarnings(fitDTU(se, ~ 0 + group, verbose = FALSE))
models <- rowData(se)[["fitDTUModels"]]
contrasts <- cbind(Contrast1 = c(0, -1, 1), Contrast2 = c(-1, 0, 1))
pdf(NULL)
tested <- suppressWarnings(testDTU(se, contrasts))
invisible(dev.off())

colnames(design) <- c("Tmem163", "Tnc", "Hsd11b1")
write.csv(data.frame(gene_id = tx$gene_id, apply(counts, 2, fmt), row.names = rownames(counts),
                     check.names = FALSE),
          file.path(out, "counts.csv"), quote = FALSE)
write.csv(design, file.path(out, "design.csv"), quote = FALSE)
coefs <- t(vapply(models, function(m) as.numeric(getCoef(m)), numeric(3)))
fit <- data.frame(apply(coefs, 2, fmt))
names(fit) <- paste0("coef_", colnames(design))
fit$dispersion <- fmt(vapply(models, satuRn::getDispersion, numeric(1)))
fit$residual_df <- fmt(vapply(models, getDF, numeric(1)))
fit$variance_posterior <- fmt(vapply(models, function(m) m@varPosterior, numeric(1)))
fit$df_posterior <- fmt(vapply(models, getDfPosterior, numeric(1)))
for (k in colnames(contrasts)) {
    r <- as.data.frame(lapply(rowData(tested)[[paste0("fitDTUResult_", k)]], fmt))
    write.csv(cbind(transcript_id = rownames(counts), fit, r),
              file.path(out, paste0(k, ".csv")), quote = FALSE, row.names = FALSE)
}
# satuRn does not return its fitted null. |z - location| / scale = -e holds for every
# transcript, so one z on each side of the centre gives both numbers.
null <- lapply(colnames(contrasts), function(k) {
    r <- rowData(tested)[[paste0("fitDTUResult_", k)]]
    z <- qnorm(r$pval / 2) * sign(r$t)
    e <- qnorm(r$empirical_pval / 2)
    low <- which.min(abs(z + 3))
    high <- which.min(abs(z - 3))
    scale <- (z[high] - z[low]) / -(e[high] + e[low])
    list(location = z[low] - scale * e[low], scale = scale)
})
names(null) <- colnames(contrasts)
versions <- vapply(c("satuRn", "limma", "edgeR"), function(x) as.character(packageVersion(x)),
                   character(1))
write_json(list(R = as.character(getRversion()), packages = as.list(versions), null = null,
                transcripts = nrow(counts), genes = length(unique(tx$gene_id))),
           file.path(out, "runtime.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

# stageR on the p-values written by compare.py prepare; see README.md.
# Usage: Rscript --vanilla benchmarks/stagewise/stageR.R <folder>, from the repository root.
suppressPackageStartupMessages({library(stageR); library(DEXSeq); library(jsonlite)})
source("reference/stagewise/stagewise.R")
work <- commandArgs(TRUE)[1]
dir.create(file.path(work, "stageR"), showWarnings = FALSE)
for (path in list.files(work, "\\.csv$", full.names = TRUE)) {
    data <- read.csv(path)
    out <- data["transcript_id"]
    for (kind in c("regular", "empirical")) for (alpha in c(0.05, 0.2)) {
        for (own in c(FALSE, TRUE)) {
            r <- two_stages(data[[kind]], data$transcript_id, data$gene_id, alpha, vignette = own)
            if (!is.null(r$error)) stop(basename(path), ": ", r$error)
            label <- paste(kind, alpha, if (own) "vignette" else "tested", sep = "_")
            out[[paste0("gene_", label)]] <- fmt(r$gene)
            out[[paste0("transcript_", label)]] <- fmt(r$transcript)
        }
    }
    write.csv(out, file.path(work, "stageR", basename(path)), quote = FALSE, row.names = FALSE)
}
versions <- vapply(c("stageR", "DEXSeq"), function(x) as.character(packageVersion(x)), "")
write_json(list(R = as.character(getRversion()), packages = as.list(versions)),
           file.path(work, "stageR", "runtime.json"), auto_unbox = TRUE, pretty = TRUE)

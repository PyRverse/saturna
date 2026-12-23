# stageR and DEXSeq on made-up p-values, as in the last section of satuRn's vignette.
# Usage: Rscript --vanilla reference/stagewise/generate.R, from the repository root.
suppressPackageStartupMessages({library(stageR); library(DEXSeq); library(jsonlite)})
folder <- "reference/stagewise"
dir.create(file.path(folder, "outputs"), showWarnings = FALSE)
source(file.path(folder, "stagewise.R"))

notes <- list()
for (path in list.files(file.path(folder, "inputs"), full.names = TRUE)) {
    name <- sub("\\.csv$", "", basename(path))
    data <- read.csv(path)
    out <- data["transcript_id"]
    for (alpha in c(0.01, 0.05, 0.2)) {
        label <- paste0(name, "_", alpha)
        r <- two_stages(data$pvalue, data$transcript_id, data$gene_id, alpha)
        # The vignette's own code differs only if p-values are missing.
        own <- two_stages(data$pvalue, data$transcript_id, data$gene_id, alpha, vignette = TRUE)
        notes[[label]] <- list(error = r$error, level = r$level, vignette_error = own$error,
                               vignette_level = own$level)
        out[[paste0("gene_", alpha)]] <- fmt(r$gene)
        out[[paste0("transcript_", alpha)]] <- fmt(r$transcript)
        if (anyNA(data$pvalue)) {
            out[[paste0("vignette_gene_", alpha)]] <- fmt(own$gene)
            out[[paste0("vignette_transcript_", alpha)]] <- fmt(own$transcript)
        }
    }
    write.csv(out, file.path(folder, "outputs", paste0(name, ".csv")), quote = FALSE,
              row.names = FALSE)
}
versions <- vapply(c("stageR", "DEXSeq", "jsonlite"),
                   function(x) as.character(packageVersion(x)), "")
write_json(list(R = as.character(getRversion()), packages = as.list(versions), runs = notes),
           file.path(folder, "outputs", "runtime.json"), auto_unbox = TRUE, pretty = TRUE,
           digits = NA, null = "null", na = "null")

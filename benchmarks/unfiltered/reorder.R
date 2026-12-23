# How far satuRn's own results move when the samples of a data set are reordered.
#
# Usage: Rscript --vanilla benchmarks/unfiltered/reorder.R output.csv
#
# Refits all 10,107 pasilla transcripts for 20 random orderings of the seven samples and
# compares each run with the original order. limit is the one used for Python.
suppressPackageStartupMessages({
  library(satuRn)
  library(SummarizedExperiment)
})
output <- commandArgs(TRUE)[1]
counts <- read.csv("benchmarks/pasilla/inputs/counts.csv", row.names = 1)
design <- as.matrix(read.csv("benchmarks/pasilla/inputs/design.csv", row.names = 1))
genes <- counts$gene_id
values <- as.matrix(counts[, rownames(design)])
n <- ncol(values)

run <- function(order) {
  data <- SummarizedExperiment(
    list(counts = values[, order]), colData = DataFrame(design[order, ]),
    rowData = DataFrame(isoform_id = rownames(values), gene_id = genes))
  formula <- as.formula(paste("~ 0 +", paste(colnames(design), collapse = " + ")))
  # fitDTU and testDTU draw diagnostic plots.
  pdf(NULL)
  on.exit(dev.off())
  fitted <- suppressWarnings(fitDTU(data, formula, verbose = FALSE))
  tested <- suppressWarnings(testDTU(fitted, cbind(knockdown = c(0, 1, 0)), FALSE, FALSE))
  as.data.frame(rowData(tested)$fitDTUResult_knockdown)
}

set.seed(20261222)
orders <- unique(lapply(1:60, function(i) sample(n)))[1:20]
original <- run(seq_len(n))
rows <- list()
for (order in orders) {
  moved <- run(order)
  for (name in names(original)) {
    a <- moved[[name]]
    b <- original[[name]]
    error <- abs(a - b)
    limit <- if (startsWith(name, "empirical")) 3e-8 + 3e-6 * abs(b) else 2e-10 + 2e-8 * abs(b)
    rows[[length(rows) + 1]] <- data.frame(
      ordering = paste(order, collapse = ""), quantity = name,
      max_absolute = max(error, na.rm = TRUE),
      max_relative = max((error / abs(b))[which(b != 0)]),
      outside_limit = sum(error > limit, na.rm = TRUE),
      missing_changed = sum(is.na(a) != is.na(b)),
      calls_changed = if (grepl("FDR", name)) sum((a < 0.05) != (b < 0.05), na.rm = TRUE) else NA)
  }
  message("Finished ordering ", paste(order, collapse = ""))
}
write.csv(do.call(rbind, rows), output, row.names = FALSE, quote = FALSE)

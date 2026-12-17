# List transcripts removed by the frozen GSE172421 filter, with the first failed rule.
# Usage: Rscript --vanilla benchmarks/gse172421/excluded.R <input dir> <output csv>
# Run check.R on the same input directory first. This script repeats check.R's
# rules independently, labels each removed row, and checks that the retained
# rows equal counts.csv in order. Rows that fail mapping or expression are
# counted only, because they are most of the 232,530 Salmon rows.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- normalizePath(args[1], mustWork = TRUE)
file <- function(name) file.path(root, name)

x <- readRDS(file("counts.RDS"))$counts
samples <- read.delim(file("targets.txt"), row.names = 1)
stopifnot(identical(dim(x), c(232530L, 6L)))
colnames(x) <- samples$GEO
cmd <- paste("LC_ALL=C awk -F '\\t' '$3 == \"transcript\" {print $9}'",
             shQuote(file("chm13.gff3")))
attrs <- system(cmd, intern = TRUE)
stopifnot(is.null(attr(attrs, "status")))
field <- function(key) {
    sub(paste0(".*;", key, "=([^;]+);.*"), "\\1", paste0(";", attrs, ";"), perl = TRUE)
}
id <- field("ID")
gene <- field("gene_id")
ambiguous <- duplicated(id) | duplicated(id, fromLast = TRUE)
mapping <- setNames(gene[!ambiguous], id[!ambiguous])[rownames(x)]
mapped <- !is.na(mapping) & nzchar(mapping)
expressed <- mapped & rowSums(x >= 10) >= 3L

reason <- rep(NA_character_, nrow(x))
idx <- split(which(expressed), mapping[expressed])
for (i in idx) {
    totals <- colSums(x[i, , drop = FALSE])
    usage <- sweep(x[i, , drop = FALSE], 2, totals, "/")
    constant <- apply(usage, 1, function(u) {
        max(diff(range(u[1:3])), diff(range(u[4:6]))) <= 1e-10
    })
    reason[i] <- if (length(i) < 2L) {
        "single retained isoform"
    } else if (any(totals < 10)) {
        "retained gene total below 10 in a sample"
    } else if (any(constant)) {
        "isoform usage constant within both lines"
    } else {
        "retained"
    }
}
retained <- which(reason == "retained")
counts <- read.csv(file("counts.csv"), check.names = FALSE, colClasses = "character")
stopifnot(identical(counts$transcript_id, rownames(x)[retained]),
          identical(counts$gene_id, unname(mapping[retained])))
removed <- which(expressed & reason != "retained")
out <- data.frame(transcript_id = rownames(x)[removed], gene_id = unname(mapping[removed]),
                  reason = reason[removed])
write.csv(out, args[2], row.names = FALSE, quote = FALSE)
print(c(rows = nrow(x), unmapped_or_ambiguous = sum(!mapped),
        below_expression = sum(mapped & !expressed), table(reason[expressed])))

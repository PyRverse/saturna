# Input validation only. Run from the repository root on Linux with R 4.6.1.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[1], mustWork = TRUE)
file <- function(name) file.path(root, name)
verify <- function(name, expected) {
    line <- system2("sha256sum", shQuote(file(name)), stdout = TRUE)
    if (!identical(substr(line, 1, 64), expected)) stop("Invalid SHA-256 for ", name)
}
verify("counts.RDS", "2f853dde6d80c34f158a84e4cb51089e026c868c6bb3db0ad0dc9db084be68d1")
verify("targets.txt", "fc55eaecf51b503a7533ead2d0ed4fabfeba08bdf4b1a77955472bc7fb258915")
verify("chm13.gff3", "208916f524867f125d5372d57481dc0845f0a74fce9c1f39a0a5f8ea02732d98")

x <- readRDS(file("counts.RDS"))$counts
samples <- read.delim(file("targets.txt"), row.names = 1)
runs <- c("SRR14286057", "SRR14286058", "SRR14286059",
          "SRR14286066", "SRR14286069", "SRR31761441_merged")
stopifnot(identical(basename(colnames(x)), runs),
          identical(samples$SRA, c(runs[1:5], "SRR31761441, SRR31761442")),
          identical(samples$CellLine, rep(c("H1975", "HCC827"), each = 3)),
          identical(dim(x), c(232530L, 6L)), !anyDuplicated(rownames(x)),
          !anyDuplicated(samples$GEO), all(is.finite(x)), all(x >= 0))
colnames(x) <- samples$GEO
design <- cbind(intercept = 1, HCC827 = as.integer(samples$CellLine == "HCC827"))
rownames(design) <- samples$GEO
stopifnot(qr(design)$rank == 2L)

# Stream the large GFF and keep only the attributes of transcript features.
cmd <- paste("LC_ALL=C awk -F '\\t' '$3 == \"transcript\" {print $9}'",
             shQuote(file("chm13.gff3")))
attrs <- system(cmd, intern = TRUE)
stopifnot(is.null(attr(attrs, "status")))
field <- function(key) {
    pattern <- paste0(".*;", key, "=([^;]+);.*")
    sub(pattern, "\\1", paste0(";", attrs, ";"), perl = TRUE)
}
id <- field("ID")
gene <- field("gene_id")
stopifnot(!any(grepl(";", id)), !any(grepl(";", gene)))
ambiguous <- duplicated(id) | duplicated(id, fromLast = TRUE)
mapping <- setNames(gene[!ambiguous], id[!ambiguous])[rownames(x)]
pass <- !is.na(mapping) & nzchar(mapping) & rowSums(x >= 10) >= 3L
idx <- split(which(pass), mapping[pass])
retain <- function(i) {
    if (length(i) < 2L) return(FALSE)
    totals <- colSums(x[i, , drop = FALSE])
    if (any(totals < 10)) return(FALSE)
    # Require nonconstant usage within at least one cell line for every isoform.
    usage <- sweep(x[i, , drop = FALSE], 2, totals, "/")
    all(apply(usage, 1, function(u) {
        max(diff(range(u[1:3])), diff(range(u[4:6]))) > 1e-10
    }))
}
selected <- idx[vapply(idx, retain, logical(1))]
rows <- sort(unlist(selected, use.names = FALSE))
print(c(mapped = sum(!is.na(mapping)), expressed = sum(pass),
        transcripts = length(rows), genes = length(selected)))
stopifnot(length(rows) == 46688L, length(selected) == 10671L, sum(pass) == 53304L)
# Write 17 significant digits so both tools read the same doubles, then verify the round trip.
values <- x[rows, , drop = FALSE]
ids <- c(rownames(values), unname(mapping[rows]))
stopifnot(!any(grepl("[,\"\n]", ids)))
text <- matrix(sprintf("%.17g", values), nrow(values), dimnames = dimnames(values))
out <- data.frame(transcript_id = rownames(values), gene_id = unname(mapping[rows]),
                  text, check.names = FALSE)
write.csv(out, file("counts.csv"), row.names = FALSE, quote = FALSE)
written <- read.csv(file("counts.csv"), check.names = FALSE, colClasses = "character")
stopifnot(identical(written$transcript_id, rownames(values)),
          identical(unname(as.matrix(written[, colnames(values)])), unname(text)),
          identical(matrix(as.numeric(as.matrix(written[, colnames(values)])), nrow(values)),
                    unname(values)))
write.csv(data.frame(sample_id = samples$GEO, design), file("design.csv"), row.names = FALSE)

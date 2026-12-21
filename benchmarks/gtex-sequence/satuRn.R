# Reference for one candidate of the ordered GTEx sequence, adapted from
# benchmarks/gtex-skin/satuRn.R. Applies the frozen qualification rule to R values only.
# Usage: Rscript --vanilla satuRn.R <work> <candidate> <output>, from the repository root.
suppressPackageStartupMessages(library(satuRn))
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(jsonlite))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
expected <- read_json("benchmarks/gtex-sequence/hashes.json")
stopifnot(args[2] %in% names(expected))
expected <- expected[[args[2]]]
input <- normalizePath(file.path(args[1], args[2]), mustWork = TRUE)
out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sha <- function(path) substr(system2("sha256sum", shQuote(path), stdout = TRUE), 1, 64)
for (name in c("counts.csv", "design.csv", "excluded.csv"))
    stopifnot(sha(file.path(input, name)) == expected[[name]])
stopifnot(as.character(getRversion()) == "4.6.1",
          packageVersion("satuRn") == "1.20.0",
          packageVersion("limma") == "3.68.4",
          packageVersion("locfdr") == "1.1.8")

inputs <- read.csv(file.path(input, "counts.csv"), check.names = FALSE,
                   colClasses = c("character", "character", rep("numeric", 48)))
design <- read.csv(file.path(input, "design.csv"), row.names = 1)
samples <- rownames(design)
stopifnot(identical(names(inputs), c("transcript_id", "gene_id", samples)),
          identical(names(design), c("intercept", "site")),
          all(design$intercept == 1), identical(design$site, rep(0:1, each = 24)),
          nrow(inputs) == expected$transcripts,
          length(unique(inputs$gene_id)) == expected$genes,
          !anyDuplicated(inputs$transcript_id))
counts <- as.matrix(inputs[, samples])
binary <- tempfile()
writeBin(as.double(t(counts)), binary, endian = "little")
stopifnot(sha(binary) == expected$binary64)
unlink(binary)

fmt <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))

# Repeats the estimation steps of satuRn:::p.adjust_empirical, which returns
# only p-values, so the fitted null itself can be reported and compared.
empirical_null <- function(pval, t) {
    z <- qnorm(pval / 2) * sign(t)
    zm <- z[abs(z) < 10]
    zm <- zm[!is.na(zm)]
    b <- 4.3 * exp(-0.26 * log(length(zm), 10))
    sc <- diff(quantile(zm)[c(2, 4)]) / (2 * qnorm(0.75))
    first <- satuRn:::locfdr_locmle(zm, xlim = c(median(zm), b * sc))
    breaks <- seq(min(zm), max(zm), length = 120)
    x <- (breaks[-1] + breaks[-length(breaks)]) / 2
    y <- hist(zm, breaks = breaks, plot = FALSE)$counts
    cov_in <- list(x = x, X = cbind(1, poly(x, df = 7)),
                   f = glm(y ~ poly(x, df = 7), poisson)$fit, sw = 0)
    second <- satuRn:::locfdr_locmle(zm, xlim = c(first[1], b * first[2]),
                                     d = first[1], s = first[2], Cov.in = cov_in)$mle
    list(location = unname(second[1]), scale = unname(second[2]),
         observations = length(zm), width_factor = b,
         first_stage = list(location = unname(first[1]), scale = unname(first[2])),
         second_stage_window = unname(c(first[1] - b * first[2], first[1] + b * first[2])),
         z = z)
}

rownames(counts) <- inputs$transcript_id
object <- SummarizedExperiment(assays = list(counts = counts),
    rowData = DataFrame(isoform_id = inputs$transcript_id, gene_id = inputs$gene_id),
    colData = DataFrame(design))
caught <- character()
keep_warning <- function(w) {
    caught <<- c(caught, conditionMessage(w))
    invokeRestart("muffleWarning")
}
object <- withCallingHandlers(
    fitDTU(object, formula = ~ 0 + intercept + site, verbose = FALSE),
    warning = keep_warning)
fit_warnings <- caught
caught <- character()
contrast <- matrix(c(0, 1), ncol = 1, dimnames = list(names(design), "site"))
plot_file <- tempfile(fileext = ".pdf")
pdf(plot_file)
tested <- withCallingHandlers(
    testDTU(object, contrast, diagplot1 = FALSE, diagplot2 = FALSE),
    warning = keep_warning)
dev.off()
unlink(plot_file)
test_warnings <- caught

stopifnot(identical(rownames(tested), inputs$transcript_id),
          identical(as.character(rowData(tested)$gene_id), inputs$gene_id))
models <- rowData(object)[["fitDTUModels"]]
params <- function(field) vapply(models, function(x) {
    value <- x@params[[field]]
    if (length(value) == 1 && is.na(value)) NA_real_ else as.numeric(value)
}, numeric(1))
coefs <- t(vapply(models, function(x) {
    value <- x@params$coefficients
    if (length(value) == 2) unname(value) else rep(NA_real_, 2)
}, numeric(2)))
result <- as.data.frame(rowData(tested)[["fitDTUResult_site"]])
moderation <- limma::squeezeVar(params("dispersion"), params("df.residual"), robust = FALSE)
null <- empirical_null(result$pval, result$t)
replayed <- 2 * pnorm(-abs((null$z - null$location) / null$scale))
stopifnot(isTRUE(all.equal(replayed, result$empirical_pval, tolerance = 1e-14)),
          isTRUE(all.equal(p.adjust(result$pval, "BH"), result$regular_FDR, tolerance = 1e-14)),
          isTRUE(all.equal(p.adjust(result$empirical_pval, "BH"), result$empirical_FDR,
                           tolerance = 1e-14)))
out <- data.frame(
    transcript_id = inputs$transcript_id,
    gene_id = inputs$gene_id,
    model_type = vapply(models, function(x) x@type, character(1)),
    coef_intercept = fmt(coefs[, 1]),
    coef_site = fmt(coefs[, 2]),
    dispersion = fmt(params("dispersion")),
    residual_df = fmt(params("df.residual")),
    variance_posterior = fmt(vapply(models, function(x) x@varPosterior, numeric(1))),
    df_posterior = fmt(vapply(models, function(x) x@dfPosterior, numeric(1))),
    estimates = fmt(result$estimates),
    se = fmt(result$se),
    df = fmt(result$df),
    t = fmt(result$t),
    pval = fmt(result$pval),
    regular_FDR = fmt(result$regular_FDR),
    empirical_pval = fmt(result$empirical_pval),
    empirical_FDR = fmt(result$empirical_FDR))
write.csv(out, file.path(out_dir, "results.csv"), row.names = FALSE, quote = FALSE)

# Transcripts without a finite test result in satuRn (none expected).
untested <- out$transcript_id[!is.finite(result$pval) | !is.finite(result$empirical_pval)]

# Frozen qualification rule: guards first, then coverage of both intervals.
finite <- all(vapply(result[c("estimates", "se", "df", "t", "pval", "regular_FDR",
                              "empirical_pval", "empirical_FDR")],
                     function(x) all(is.finite(x)), logical(1))) &&
    all(is.finite(coefs)) && all(is.finite(params("dispersion")))
guard <- !is.finite(coefs[, 1]) | !is.finite(coefs[, 2]) | abs(coefs[, 1]) > 30 |
    abs(coefs[, 2]) > 30 | !is.finite(params("dispersion")) | params("dispersion") > 1e6
q <- result$empirical_FDR
below <- sum(q >= 0.045 & q < 0.05, na.rm = TRUE)
above <- sum(q >= 0.05 & q <= 0.055, na.rm = TRUE)
qualification <- list(
    finite = finite, guard_failures = I(inputs$transcript_id[guard]),
    in_below = below, in_above = above,
    regular_calls = sum(result$regular_FDR < 0.05, na.rm = TRUE),
    empirical_calls = sum(q < 0.05, na.rm = TRUE),
    qualifies = finite && !any(guard) && below > 0 && above > 0)

info <- sessionInfo()
versions <- function(pkgs) lapply(pkgs, function(p) p$Version)
session <- list(
    R = info$R.version$version.string,
    platform = info$platform,
    running = info$running,
    matrix_products = info$matprod,
    blas = basename(info$BLAS),
    lapack = basename(info$LAPACK),
    locale = info$locale,
    attached = versions(info$otherPkgs),
    loaded = versions(info$loadedOnly))
write_json(list(
    candidate = args[2], qualification = qualification,
    R = as.character(getRversion()),
    packages = as.list(vapply(c("satuRn", "limma", "locfdr", "SummarizedExperiment",
                                "jsonlite"),
                              function(p) as.character(packageVersion(p)), character(1))),
    session = session,
    transcripts = nrow(out), genes = length(unique(out$gene_id)),
    results_sha256 = sha(file.path(out_dir, "results.csv")),
    model_types = as.list(table(out$model_type)),
    untested = I(untested),
    fit_warnings = as.list(table(fit_warnings)),
    test_warnings = as.list(table(test_warnings)),
    prior_df = moderation$df.prior, prior_variance = moderation$var.prior,
    empirical_null = null[c("location", "scale", "observations", "width_factor",
                            "first_stage", "second_stage_window")]),
    file.path(out_dir, "runtime.json"), digits = NA, auto_unbox = TRUE, pretty = TRUE)
cat(args[2], if (qualification$qualifies) "QUALIFIES" else "does not qualify",
    below, above, qualification$empirical_calls, "\n")

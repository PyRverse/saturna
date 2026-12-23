# Genuine satuRn references for transcripts that need a status; see README.md.
# Usage: Rscript --vanilla reference/status/generate.R (from the repository root)
suppressPackageStartupMessages({
    library(satuRn); library(SummarizedExperiment); library(jsonlite)
})
folder <- "reference/status"
fmt <- function(x) sprintf("%.17g", x)
save_csv <- function(x, name) write.csv(x, file.path(folder, "outputs", paste0(name, ".csv")),
                                        row.names = FALSE, quote = FALSE, eol = "\n")
quietly <- function(code) {
    seen <- character()
    value <- withCallingHandlers(tryCatch(code, error = function(e) {
        structure(list(message = conditionMessage(e)), class = "failed")
    }), warning = function(w) {
        seen <<- c(seen, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
    list(value = value, warnings = as.list(table(seen)))
}
load_input <- function(name) {
    counts <- read.csv(file.path(folder, "inputs", paste0(name, "-counts.csv")), row.names = 1)
    info <- read.csv(file.path(folder, "inputs", paste0(name, "-samples.csv")), row.names = 1)
    info$group <- factor(info$group)
    SummarizedExperiment(list(counts = as.matrix(counts[, -1])), colData = DataFrame(info),
        rowData = DataFrame(isoform_id = rownames(counts), gene_id = counts$gene_id))
}
summarise <- function(models, design, tested, contrasts) {
    p <- ncol(design)
    coefs <- t(vapply(models, function(m) rep_len(as.numeric(getCoef(m)), p), numeric(p)))
    out <- data.frame(transcript_id = names(models),
        type = vapply(models, function(m) m@type, character(1)))
    for (j in seq_len(p)) out[[paste0("coef_", colnames(design)[j])]] <- fmt(coefs[, j])
    out$dispersion <- fmt(vapply(models, getDispersion, numeric(1)))
    out$residual_df <- fmt(vapply(models, getDF, numeric(1)))
    out$variance_posterior <- fmt(vapply(models, function(m) m@varPosterior, numeric(1)))
    out$df_posterior <- fmt(vapply(models, getDfPosterior, numeric(1)))
    for (k in colnames(contrasts)) {
        r <- rowData(tested)[[paste0("fitDTUResult_", k)]]
        for (j in c("estimates", "se", "t", "pval", "regular_FDR"))
            out[[paste0(k, "_", j)]] <- fmt(r[[j]])
    }
    out
}
prior <- function(models) {
    h <- limma::squeezeVar(vapply(models, getDispersion, numeric(1)),
                           vapply(models, getDF, numeric(1)), robust = FALSE)
    list(df = fmt(h$df.prior), variance = fmt(h$var.prior))
}
log <- list()
run <- function(name, input, formula, contrasts, keep = NULL) {
    se <- load_input(input)
    if (!is.null(keep)) se <- se[keep(se), ]
    design <- model.matrix(formula, colData(se))
    k <- colnames(contrasts)
    contrasts <- matrix(contrasts, ncol = length(k), dimnames = list(colnames(design), k))
    fit <- quietly(fitDTU(se, formula, verbose = FALSE))
    models <- rowData(fit$value)[["fitDTUModels"]]
    test <- quietly(testDTU(fit$value, contrasts, diagplot1 = FALSE, diagplot2 = FALSE))
    entry <- list(input = input, formula = paste(deparse(formula), collapse = ""),
        fit_warnings = fit$warnings, test_warnings = test$warnings, test_error = NULL)
    if (inherits(test$value, "failed")) {
        entry$test_error <- test$value$message
        save_csv(data.frame(transcript_id = names(models),
            type = vapply(models, function(m) m@type, character(1))), name)
    } else {
        entry$prior <- prior(models)
        entry$contrasts <- as.list(as.data.frame(contrasts))
        write.csv(design, file.path(folder, "outputs", paste0(name, "-design.csv")),
                  quote = FALSE, eol = "\n")
        save_csv(summarise(models, design, test$value, contrasts), name)
    }
    log[[name]] <<- entry
    invisible(list(se = fit$value, models = models, design = design, contrasts = contrasts))
}
reference <- cbind(BvA = c(0, 1, 0), CvA = c(0, 0, 1), CvB = c(0, -1, 1))
means <- cbind(BvA = c(-1, 1, 0), CvA = c(-1, 0, 1), CvB = c(0, -1, 1))
run("groups_intercept", "groups", ~group, reference)
run("groups_means", "groups", ~0 + group, means)
run("structural", "structural", ~0 + group, means)
several <- function(se) {
    gene <- rowData(se)$gene_id
    gene %in% gene[duplicated(gene)] & rowSums(rowsum(assay(se), gene))[gene] > 0
}
run("structural_filtered", "structural", ~0 + group, means, keep = several)
run("zero_unequal_df", "zero_unequal_df", ~0 + group, means)
run("zero_equal_df", "zero_equal_df", ~0 + group, means)
run("redundant", "base", ~group + copy + batch,
    cbind(BvA = c(0, 1, 0, 0, 0), copy = c(0, 0, 0, 1, 0), batch = c(0, 0, 0, 0, 1)))
run("depth", "base", ~group + depth, cbind(BvA = c(0, 1, 0, 0), depth = c(0, 0, 0, 1)))
raw <- run("divergent", "divergent", ~group, cbind(BvA = c(0, 1)))

# The finite maximum for the runaway rows: the same glm call started at the pooled
# group proportions, which are the exact maximum for this design. Everything after
# the fits is satuRn's own code. This is not what satuRn itself reports.
models <- raw$models
counts <- assay(raw$se); gene <- rowData(raw$se)$gene_id; group <- raw$se$group
away <- names(models)[vapply(models, function(m) max(abs(getCoef(m))) > 30, logical(1))]
for (tx in away) {
    y <- counts[tx, ] + 1
    other <- colSums(counts[gene == gene[rownames(counts) == tx], ]) - counts[tx, ] + 1
    start <- (tapply(y, group, sum) / tapply(y + other, group, sum))[as.character(group)]
    fit <- glm(cbind(y, other) ~ -1 + raw$design, family = "quasibinomial",
               mustart = as.numeric(start), control = glm.control(epsilon = 1e-14, maxit = 100))
    models[[tx]]@params$coefficients <- setNames(coef(fit), colnames(raw$design))
    models[[tx]]@params$dispersion <- sum(fit$weights * fit$residuals^2) / fit$df.residual
    models[[tx]]@params$vcovUnsc <- chol2inv(fit$qr$qr[1:2, 1:2])
}
h <- limma::squeezeVar(vapply(models, getDispersion, numeric(1)),
                       vapply(models, getDF, numeric(1)), robust = FALSE)
for (i in seq_along(models)) {
    models[[i]]@varPosterior <- h$var.post[i]
    models[[i]]@dfPosterior <- h$df.prior + getDF(models[[i]])
}
refitted <- raw$se
rowData(refitted)[["fitDTUModels"]] <- models
tested <- quietly(testDTU(refitted, raw$contrasts, diagplot1 = FALSE, diagplot2 = FALSE))$value
save_csv(summarise(models, raw$design, tested, raw$contrasts), "divergent_refitted")
log$divergent$runaway <- away
log$divergent$refitted_prior <- prior(models)

# limma's own handling of zero variances and zero degrees of freedom.
cases <- list(
    df0_equal = list(var = c(.02, .2, 1, 2, 4, 16, 5), df = c(6, 6, 6, 6, 6, 6, 0)),
    df0_unequal = list(var = c(.02, .2, 1, 2, 4, 16, 5), df = c(4, 6, 8, 4, 6, 8, 0)),
    zero_unequal = list(var = c(0, .2, 1, 2, 4, 16, 0, 20), df = c(4, 6, 8, 4, 6, 8, 4, 6)),
    mostly_zero_equal = list(var = c(0, 0, 0, 0, 3), df = rep(5, 5)),
    one_informative = list(var = c(2, 1, 1), df = c(4, 0, 0)))
moderation <- lapply(cases, function(x) {
    h <- quietly(limma::squeezeVar(x$var, x$df, robust = FALSE))
    list(var = x$var, df = x$df, posterior = fmt(h$value$var.post), prior_df = fmt(h$value$df.prior),
         prior_variance = fmt(h$value$var.prior), warnings = h$warnings)
})
versions <- vapply(c("satuRn", "limma", "SummarizedExperiment", "jsonlite"),
                   function(x) as.character(packageVersion(x)), character(1))
write_json(list(R = as.character(getRversion()), packages = as.list(versions), scenarios = log,
                moderation = moderation), file.path(folder, "outputs", "runtime.json"),
           digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "string")

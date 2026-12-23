# Genuine R references for formulas and contrasts; see README.md.
# Usage: Rscript --vanilla reference/design/generate.R (from the repository root)
suppressPackageStartupMessages({
    library(satuRn); library(limma); library(SummarizedExperiment); library(jsonlite)
})
folder <- "reference/design"
fmt <- function(x) sprintf("%.17g", x)
save_csv <- function(x, name) {
    text <- vapply(x, is.character, logical(1)) & !names(x) %in% numeric_columns
    write.csv(x, file.path(folder, "outputs", name), row.names = FALSE, eol = "\n",
              quote = which(text))
}
numeric_columns <- character()
read_input <- function(name, ...) read.csv(file.path(folder, "inputs", name), ...)
in_code_order <- function(x) factor(x, levels = sort(unique(x), method = "radix"))

samples <- read_input("samples.csv", row.names = 1, check.names = FALSE)
text <- vapply(samples, is.character, logical(1))
samples[text] <- lapply(samples[text], in_code_order)
samples$group <- factor(samples$group, levels = c("ctl", "trtB", "trtA"))
samples$stage <- factor(samples$stage, levels = c("late", "never", "early"))

formulas <- readLines(file.path(folder, "inputs", "formulas.txt"))
designs <- do.call(rbind, lapply(formulas, function(f) {
    x <- model.matrix(as.formula(f), samples)
    data.frame(formula = f, column = colnames(x), matrix(fmt(t(x)), nrow = ncol(x),
        dimnames = list(NULL, rownames(x))))
}))
numeric_columns <- rownames(samples)
save_csv(designs, "designs.csv")

valid <- function(text) {
    found <- gregexpr("`[^`]+`", text)
    regmatches(text, found) <- lapply(regmatches(text, found),
                                      function(x) make.names(gsub("`", "", x)))
    text
}
wanted <- read_input("contrasts.csv")
weights <- do.call(rbind, lapply(seq_len(nrow(wanted)), function(i) {
    names <- colnames(model.matrix(as.formula(wanted$formula[i]), samples))
    w <- makeContrasts(contrasts = valid(wanted$contrast[i]), levels = make.names(names))
    data.frame(formula = wanted$formula[i], contrast = wanted$contrast[i], coefficient = names,
               weight = fmt(w[, 1]))
}))
numeric_columns <- "weight"
save_csv(weights, "contrasts.csv")

counts <- read_input("dtu-counts.csv", row.names = 1)
info <- read_input("dtu-samples.csv", row.names = 1, stringsAsFactors = TRUE)
se <- SummarizedExperiment(list(counts = as.matrix(counts[, -1])), colData = DataFrame(info),
    rowData = DataFrame(isoform_id = rownames(counts), gene_id = counts$gene_id))
seen <- character()
note <- function(w) { seen <<- c(seen, conditionMessage(w)); invokeRestart("muffleWarning") }
names <- colnames(model.matrix(~ group * batch, info))
contrasts <- makeContrasts(BvA = groupB, mean = (groupB + groupC)/2, interaction = groupB.batchy,
                           levels = make.names(names))
pdf(NULL)
result <- withCallingHandlers(warning = note, {
    fitted <- fitDTU(se, ~ group * batch, verbose = FALSE)
    testDTU(fitted, contrasts, diagplot1 = FALSE, diagplot2 = FALSE)
})
table <- data.frame(transcript_id = rownames(counts))
for (k in colnames(contrasts)) {
    r <- rowData(result)[[paste0("fitDTUResult_", k)]]
    for (j in colnames(r)) table[[paste0(k, "_", j)]] <- fmt(r[[j]])
}
numeric_columns <- names(table)[-1]
save_csv(table, "dtu.csv")

models <- rowData(result)[["fitDTUModels"]]
prior <- squeezeVar(vapply(models, getDispersion, numeric(1)), vapply(models, getDF, numeric(1)),
                    robust = FALSE)
versions <- vapply(c("satuRn", "limma", "SummarizedExperiment", "jsonlite"),
                   function(x) as.character(packageVersion(x)), character(1))
write_json(list(R = as.character(getRversion()), packages = as.list(versions),
                prior = list(df = fmt(prior$df.prior), variance = fmt(prior$var.prior)),
                warnings = as.list(table(seen))),
           file.path(folder, "outputs", "runtime.json"), auto_unbox = TRUE, pretty = TRUE)

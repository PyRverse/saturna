# Run edgeR's filterByExpr on every case in inputs/cases.json; see README.md.
suppressPackageStartupMessages({library(edgeR); library(jsonlite)})
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
cases <- fromJSON(file.path(here, "inputs/cases.json"), simplifyVector = FALSE)
pasilla <- file.path(here, "../../benchmarks/pasilla/inputs")
real <- read.csv(file.path(pasilla, "counts.csv"), row.names = 1, check.names = FALSE)
real <- real[, !names(real) %in% c("gene_id", "analysis_set")]
info <- read.csv(file.path(pasilla, "design.csv"), row.names = 1)
stopifnot(identical(rownames(info), names(real)))

keep <- lapply(cases, function(case) {
    if (case$table == "pasilla") {
        counts <- as.matrix(real)
    } else {
        counts <- as.matrix(read.csv(file.path(here, "inputs", paste0(case$table, ".csv")),
                                     row.names = 1))
    }
    group <- unlist(case$group)
    if (identical(group, "knockdown")) group <- info$knockdown
    design <- case$design
    if (identical(design, "all")) {
        design <- as.matrix(info)
    } else if (!is.null(design)) {
        design <- vapply(design, unlist, numeric(ncol(counts)))
    }
    call <- c(list(counts, group = group, design = design, lib.size = unlist(case$lib.size)),
              case$settings)
    unname(which(suppressMessages(do.call(filterByExpr, call))))
})
names(keep) <- vapply(cases, `[[`, "", "name")
write_json(keep, file.path(here, "outputs/keep.json"))
versions <- vapply(c("edgeR", "limma"), function(x) as.character(packageVersion(x)), "")
write_json(list(R = as.character(getRversion()), packages = as.list(versions)),
           file.path(here, "outputs/runtime.json"), auto_unbox = TRUE, pretty = TRUE)

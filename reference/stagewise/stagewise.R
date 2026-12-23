# The two-stage test at the end of satuRn's vignette (Artistic-2.0) as a function.
fmt <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))

# Returns stageR's values for each transcript in the given order. Without vignette = TRUE,
# transcripts without a p-value are removed first. The vignette keeps them and sets the
# smallest p-value of their genes to one.
two_stages <- function(pvals, transcript, gene, alpha, vignette = FALSE) {
    keep <- vignette | !is.na(pvals)
    geneID <- factor(gene[keep])
    p <- pvals[keep]
    geneSplit <- split(seq(along = geneID), geneID)
    pGene <- sapply(geneSplit, function(i) min(p[i]))
    pGene[is.na(pGene)] <- 1
    theta <- unique(sort(pGene))
    q <- DEXSeq:::perGeneQValueExact(pGene, theta, geneSplit)
    qScreen <- pmin(1, q[match(pGene, theta)])
    names(qScreen) <- names(geneSplit)
    tx2gene <- data.frame(transcript = transcript[keep], gene = as.character(geneID))
    confirmation <- matrix(p, ncol = 1, dimnames = list(tx2gene$transcript, "transcript"))
    result <- list(gene = unname(qScreen[gene]), transcript = rep(NA_real_, length(gene)))
    adjusted <- tryCatch({
        object <- stageRTx(pScreen = qScreen, pConfirmation = confirmation,
                           pScreenAdjusted = TRUE, tx2gene = tx2gene)
        object <- stageWiseAdjustment(object, method = "dtu", alpha = alpha, allowNA = TRUE)
        result$level <- adjustedAlphaLevel(object)
        suppressMessages(getAdjustedPValues(object, order = FALSE, onlySignificantGenes = FALSE))
    }, error = function(e) conditionMessage(e))
    if (is.character(adjusted)) {
        result$error <- adjusted
    } else if (!is.null(adjusted)) {
        result$transcript <- adjusted$transcript[match(transcript, adjusted$txID)]
    }
    result
}

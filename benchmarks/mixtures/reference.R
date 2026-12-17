# External R reference only. No optimizer code is distributed.
suppressPackageStartupMessages(library(satuRn))
stopifnot(getRversion()=="4.6.1", packageVersion("satuRn")=="1.20.0",
          packageVersion("limma")=="3.68.4", packageVersion("locfdr")=="1.1.8")
root <- commandArgs(TRUE)[1]
options(digits=17)
calibrate <- function(x) {
    adj <- satuRn:::p.adjust_empirical(x$pvalue, x$statistic, "simulation", FALSE, FALSE)
    z <- qnorm(x$pvalue/2) * sign(x$statistic)
    central <- z[is.finite(z) & abs(z)<10]
    width <- 4.3 * exp(-.26 * log10(length(central)))
    first <- satuRn:::locfdr_locmle(central, xlim=c(median(central), width*IQR(central)/(2*qnorm(.75))))
    bins <- hist(central, breaks=seq(min(central),max(central),length.out=120), plot=FALSE)
    mid <- bins$mids
    cov <- list(x=mid, X=cbind(1,poly(mid,7)),
                f=fitted(glm(bins$counts~poly(mid,7),family=poisson())), sw=0)
    mle <- satuRn:::locfdr_locmle(central, xlim=c(first[1],width*first[2]),
                                 d=first[1], s=first[2], Cov.in=cov)$mle
    stopifnot(max(abs(2*pnorm(-abs((z-mle[1])/mle[2]))-adj$pval))<1e-12,
              all(is.finite(adj$FDR)))
    data.frame(id=x$id, location=unname(mle[1]), scale=unname(mle[2]), p=adj$pval, bh=adj$FDR,
               lower=unname(first[1]-width*first[2]), upper=unname(first[1]+width*first[2]))
}
for (path in list.files(root, "^input-", full.names=TRUE)) {
    out <- sub("input-", "ref-", basename(path))
    result <- tryCatch(calibrate(read.csv(path)), error=function(e) data.frame(error=conditionMessage(e)))
    write.csv(result, file.path(root,out), row.names=FALSE)
}

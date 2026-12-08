# Review of lane slopes2: an independent reading of the maxima of the lane's
# outlier_dose design (dev/slopes2-designs.R): lme4 ML fits on the raw,
# standardized and robust (median/MAD) column, against frmtmb's default on
# the raw column and on the robust twin.
# Usage: Rscript dev/reviews/slopes2-rv-lme4.R <seeds>
.libPaths(c("C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(lme4)})
cat("frmtmb", as.character(packageVersion("frmtmb")), "lme4",
    as.character(packageVersion("lme4")), "lib:", dirname(find.package("frmtmb")), "\n")
seeds <- eval(parse(text = commandArgs(TRUE)[1]))
source("dev/slopes2-designs.R")
ds <- designs$outlier_dose
for (seed in seeds) {
  d <- ds$data(seed)
  tw <- list(raw = d$x, std = (d$x - mean(d$x)) / sd(d$x),
             rob = (d$x - median(d$x)) / mad(d$x))
  l4 <- vapply(tw, function(x) {
    dd <- d
    dd$x <- x
    f <- suppressWarnings(suppressMessages(
      lmer(y ~ x + (1 + x | g), data = dd, REML = FALSE)))
    as.numeric(logLik(f))
  }, 0)
  fr <- vapply(tw[c("raw", "rob")], function(x) {
    dd <- d
    dd$x <- x
    as.numeric(logLik(suppressWarnings(suppressMessages(frm(ds$form, data = dd)))))
  }, 0)
  cat(sprintf("seed %2d | lme4 raw %.4f std %.4f rob %.4f | frmtmb D raw %.4f rob twin %.4f\n",
              seed, l4[["raw"]], l4[["std"]], l4[["rob"]], fr[["raw"]], fr[["rob"]]))
}
cat("END\n")

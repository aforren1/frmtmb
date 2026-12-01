# rel085 key-table copy (lane slopecenter) of dev/reviews/slopecenter-rr3-cost.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - after arm .libPaths: c(rellib-r24, user lib) (was wt-slopecenter-lib, rellib-r23, user lib); before arm: c(rellib-r23, user lib) (unchanged)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Third re-review of lane slopecenter: a few costs measured directly,
# before (rellib-r23) and after (the lane build), one process at a time.
# For each design and arm: frm() alone, then summary() (the SE check's
# sdreport), then fitted() (the joint covariance), elapsed seconds,
# median of 3 repetitions. Arms: the default and autoscale = FALSE (does
# an autoscale = FALSE fit now pay a centered tape it did not before?).
# Usage: Rscript slopecenter-rr3-cost.R <before|after>
arm <- commandArgs(TRUE)[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r24" else
              "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
mkd <- function(seed, c0, s, ng) {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  n <- length(g)
  z <- rnorm(n)
  eta <- 0.5 + rnorm(ng, 0, 0.5)[g] + rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = c0 + s * z, y = eta + rnorm(n))
}
el <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
for (des in list(list("age n300", 40, 10, 20), list("age n6000", 40, 10, 400),
                 list("year n300", 2000, 3, 20), list("year n6000", 2000, 3, 400))) {
  d <- mkd(1, des[[2]], des[[3]], des[[4]])
  for (au in list(NULL, FALSE)) {
    tt <- replicate(3, {
      ctl <- frmtmb_control(autoscale = au)
      f <- NULL
      a <- el(f <- suppressWarnings(frm(y ~ x + (1 + x | g), data = d, control = ctl)))
      b <- el(suppressWarnings(summary(f)))
      cc <- el(suppressWarnings(fitted(f)))
      c(a, b, cc)
    })
    m <- apply(tt, 1, median)
    cat(sprintf("%-11s autoscale %-5s frm %.2f s | summary %.2f s | fitted %.2f s | total %.2f s\n",
                des[[1]], format(au %||% "NULL"), m[1], m[2], m[3], sum(m)))
  }
}

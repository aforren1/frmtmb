# rel085 key-table copy (lane slopecenter) of dev/reviews/slopecenter-rr2-mfx3.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - after arm .libPaths: c(rellib-r24, user lib) (was wt-slopecenter-lib, rellib-r23, user lib); before arm: c(rellib-r23, user lib) (unchanged)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Second re-review of lane slopecenter: marginaleffects::predictions()
# with its default vcov on a random slope whose column is far from zero
# against its spread at a modest ratio (an age 40 +- 10, ratio about 4;
# x = 2000 + s z at s = 300, 30, 3). Before (rellib-r23) and after.
# Usage: Rscript slopecenter-rr2-mfx3.R <before|after>
arm <- commandArgs(TRUE)[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r24" else
              "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(marginaleffects)})
cat("lib:", find.package("frmtmb"), "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
mkd <- function(seed, c0, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = c0 + s * z, y = eta + rnorm(300))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
for (cs in list(c(40, 10), c(2000, 300), c(2000, 30), c(2000, 3))) {
  for (seed in c(11, 12)) {
    d <- mkd(seed, cs[1], cs[2])
    dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
    w <- character(0)
    f <- withCallingHandlers(frm(y ~ x + (1 + x | g), data = d),
      warning = function(c) { w <<- c(w, conditionMessage(c))
                              invokeRestart("muffleWarning") })
    fz <- frm(y ~ x + (1 + x | g), data = dz)
    wp <- character(0)
    a <- withCallingHandlers(predictions(f), warning = function(c) {
      wp <<- c(wp, conditionMessage(c)); invokeRestart("muffleWarning") })
    b <- suppressWarnings(predictions(fz))
    cat(sprintf("x = %g + %g z seed %d ratio %.1f rb %-5s | fit warn %d | predictions(): NaN SE rows %d of %d, SE rel to twin %.1e, warn %d %s\n",
                cs[1], cs[2], seed, sqrt(mean(d$x^2)) / sd(d$x),
                !is.null(f$opt$prefit_point), length(w),
                sum(!is.finite(a$std.error)), nrow(a),
                suppressWarnings(rel(a$std.error, b$std.error)), length(wp),
                substr(paste(unique(wp), collapse = " || "), 1, 90)))
  }
}

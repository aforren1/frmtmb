# Second re-review of lane slopecenter: the public path to
# interop_joint_from_outer(), marginaleffects::predictions() with a
# cluster vcov (~ g), on y ~ x + (1 + x | g) with x = 2000 + s z, the
# default fit (route (b)). Reference: the twin on the standardized
# column, whose in-sample predictions are the same quantities. Also the
# model's own vcov (vcov = TRUE), which reads get_joint_cov().
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(marginaleffects)})
cat("lib:", find.package("frmtmb"), " marginaleffects",
    format(packageVersion("marginaleffects")), "\n")
mkd <- function(seed, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + rnorm(300))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
for (s in c(1, 0.03, 0.01)) for (seed in c(12)) {
  d <- mkd(seed, s)
  dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
  f <- frm(y ~ x + (1 + x | g), data = d)
  fz <- frm(y ~ x + (1 + x | g), data = dz)
  w <- character(0)
  one <- function(vc) {
    w <<- character(0)
    a <- withCallingHandlers(predictions(f, vcov = vc), warning = function(c) {
      w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    b <- suppressWarnings(predictions(fz, vcov = vc))
    c(rel(a$std.error, b$std.error), length(w), sum(!is.finite(a$std.error)), sum(!is.finite(b$std.error)))
  }
  r1 <- tryCatch(one(TRUE), error = function(e) paste("ERR", conditionMessage(e)))
  w1 <- w
  r2 <- tryCatch(one(~ g), error = function(e) paste("ERR", conditionMessage(e)))
  cat(sprintf("s %-4g seed %d rb %-5s | predictions SE rel, vcov = TRUE: %s | vcov = ~g: %s | warn %d %s\n",
              s, seed, !is.null(f$opt$prefit_point),
              if (is.numeric(r1)) paste(sprintf("%.1e", r1[1]), "warn", r1[2], "NaN rows", r1[3], "twin NaN", r1[4]) else substr(r1, 1, 80),
              if (is.numeric(r2)) paste(sprintf("%.1e", r2[1]), "warn", r2[2], "NaN rows", r2[3], "twin NaN", r2[4]) else substr(r2, 1, 80),
              length(w1), substr(paste(unique(c(w1, w)), collapse = " || "), 1, 300)))
}

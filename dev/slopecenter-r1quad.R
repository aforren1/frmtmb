# Lane slopecenter, fix round 2, R1: the quadratic in a year (seeds 7 to
# 9 of the test file): whether the joint readers warn, the probe's
# value, which route the covariance took, and the fitted() SEs against
# the twin.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
fo <- y ~ x + I(x^2) + (1 + x | g)
for (seed in 7:9) {
  d <- year_data(seed, 3)
  dz <- d
  dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
  f <- suppressMessages(frm(fo, data = d))
  fz <- suppressMessages(frm(fo, data = dz))
  w <- character(0)
  fs <- withCallingHandlers(fitted(f)[, "Est.Error"], warning = function(c) {
    w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
  })
  s <- ns$sdr_of(f)
  cat(sprintf(paste("seed %d rb %-5s ct %-5s prop %-5s root %-5s probe %s",
                    "lossy %-5s | fitted SE %.2e | warn %s\n"),
              seed, !is.null(f$opt$prefit_point),
              !is.null(ns$centered_tape(f)), !is.null(s$cov_fixed_prop),
              !is.null(s$joint_root),
              format(f$cache$joint_probe_loss %||% NA, digits = 2),
              isTRUE(s$joint_lossy),
              max(abs(fs / fitted(fz)[, "Est.Error"] - 1)),
              paste(w, collapse = ",")))
}

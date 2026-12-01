# Lane slopecenter, fix round 4 (G2): REML fits at the largest ratios of
# the third re-review's part C. Where the fitted() SE is off the twin's,
# is it the point (REML criterion, estimates) or the curvature? The
# fitted() SE of the fit against the twin's, and the same with the twin's
# SEs read at the fit's own estimates (the twin refitted from them).
# Usage: Rscript dev/slopecenter-g2reml.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("dev/reviews/slopecenter-rr3-acc.R")
eval(parse(text = src[grep("^rel <-", src):(grep("^if \\(part == \"A\"\\)", src) - 1L)]))
for (s in c(3, 0.3, 0.03)) for (seed in c(11, 12)) {
  d <- mk("year", seed, s)
  sx <- sd(d$x); m <- mean(d$x)
  dz <- std(d)
  w <- character(0)
  f <- withCallingHandlers(frm(y ~ x + (1 + x | g), data = d, REML = TRUE),
    warning = function(c) { w <<- c(w, substr(conditionMessage(c), 1, 60))
                            invokeRestart("muffleWarning") })
  fz <- suppressWarnings(frm(y ~ x + (1 + x | g), data = dz, REML = TRUE))
  ll <- as.numeric(logLik(f)) - as.numeric(logLik(fz))
  vc <- VarCorr(f); vz <- VarCorr(fz)
  fe <- rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"])
  ct <- ns$centered_tape(f)
  cat(sprintf(paste0("s %-4g seed %d | REML ll - twin %+.2e | sigma rel %.1e |",
                     " fitted SE rel %.1e | centered tape %s | joint_root",
                     " centered %s | fit warns: %s\n"),
              s, seed, ll, rel(sigma(f), sigma(fz)), fe, !is.null(ct),
              isTRUE(attr(ns$sdr_joint_of(f)$joint_root, "centered")),
              paste(w, collapse = " || ")))
}

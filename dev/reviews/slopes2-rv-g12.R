# Review of lane slopes2: the 12 calibration-grid fits that newly engage
# (calib2 unc cell, r = 1/sqrt(3), seed 6), default arm only: log-likelihood,
# fixed-effect SEs, group sds and correlation with their SEs (summary()),
# fitted() SEs on the first 5 rows, warnings and messages, per arm.
# Usage: Rscript dev/reviews/slopes2-rv-g12.R <lib|base> <out.rds>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
src <- system2("git", c("show", "c5198119:dev/slopecenter-calib2.R"), stdout = TRUE)
i <- grep("^mk <- function", src)
j <- grep("^run1 <- function", src) - 1L
res <- list()
for (fam in c("gau", "pois")) {
  eval(parse(text = src[i:j]))
  fm <- if (fam == "gau") gaussian() else poisson()
  for (c0 in c(1, 10, 1000)) for (k in 1:2) {
    cell <- list(design = "unc", c0 = c0, r = 1 / sqrt(3))
    d <- mk(cell, 6)
    fo <- list(y ~ 1 + (1 + x | g), y ~ x + (1 + x | g))[[k]]
    w <- character(0)
    m <- character(0)
    f <- withCallingHandlers(frm(fo, data = d, family = fm),
      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
      message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
    s <- suppressWarnings(summary(f))
    fe <- fixef(f)
    vc <- suppressWarnings(VarCorr(f))
    fs <- suppressWarnings(fitted(f)[1:5, "Est.Error"])
    res[[paste(fam, c0, k)]] <- list(ll = as.numeric(logLik(f)),
      as = isTRUE(f$autoscaled), fe = fe, vc = vc, fs = fs,
      w = w, m = m, conv = f$opt$convergence)
    cat(fam, c0, k, "as", isTRUE(f$autoscaled), "w", length(w), "m", length(m), "\n")
  }
}
saveRDS(res, a[2])
cat("END\n")

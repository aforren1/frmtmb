# Review of lane quadanchor: item 5128 on the lane library.
#   Rscript quadanchor-review-ald.R seeds   asym_laplace and quantile_elf
#                                           under quadrature, seeds 1..10
#   Rscript quadanchor-review-ald.R ulp     test 8's seed 1, y * (1 + 2e-15 k),
#                                           k = 0..20
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
mk <- function(s) {
  set.seed(s)
  d <- data.frame(x = stats::rnorm(80), g = factor(rep(1:20, each = 4)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(20, 0, 0.7)[as.integer(d$g)] +
    stats::rnorm(80)
  d
}
run <- function(d, fam) {
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  r <- tryCatch(withCallingHandlers(
    frm(y ~ x + (1 | g), family = fam, data = d, quadrature = TRUE),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage")),
    error = function(e) e)
  tm <- proc.time()[["elapsed"]] - t0
  if (inherits(r, "error")) {
    sprintf("ERROR class %s time %.1f", paste(class(r)[1:2], collapse = ","),
            tm)
  } else {
    sprintf("FIT ll %.6f code %d warn %s time %.1f",
            as.numeric(logLik(r)), r$opt$convergence,
            if (length(w)) paste(unique(w), collapse = ",") else "none", tm)
  }
}
if (a[1] == "seeds") {
  for (s in 1:10) {
    d <- mk(s)
    cat("seed", s, "asym_laplace:", run(d, asym_laplace()), "\n")
    cat("seed", s, "quantile_elf:", run(d, quantile_elf()), "\n")
  }
} else {
  d0 <- mk(1)
  for (k in 0:20) {
    d <- d0
    d$y <- d$y * (1 + 2e-15 * k)
    cat("k", k, "asym_laplace:", run(d, asym_laplace()), "\n")
  }
}
cat("END\n")

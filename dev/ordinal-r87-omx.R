# Lane ordinal, round of 2026-12-03: the fit of test-ordinal-mixture.R's
# "simulate() draws from the fitted category distribution" with x moved
# by k * 2e-15 relative, k = 0..19, on one build. How often does the
# fit end with a standard-error warning, and at what log-likelihood?
# Usage: Rscript <this> before|after   (run it with the OpenBLAS R too)
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", find.package("frmtmb"), "| BLAS",
    extSoftVersion()[["BLAS"]], La_library(), "\n")
omx_data <- function(seed, n = 400) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n),
                  g = factor(sample(c("a", "b"), n, TRUE)))
  cls <- stats::rbinom(n, 1, stats::plogis(-0.4 + 0.5 * d$z))
  lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) +
    stats::rlogis(n) / exp(0.3 * d$z * cls)
  d$y <- 1L + (lat > -1.5) + (lat > 0) + (lat > 1.5)
  d
}
d0 <- omx_data(20261011, n = 300)
for (k in 0:19) {
  d <- d0
  d$x <- d0$x * (1 + 2e-15 * k)
  w <- character(0)
  fit <- withCallingHandlers(
    frm(bf(y | thres(gr = g) ~ x), family = mixture(cumulative(), sratio()),
        data = d),
    message = function(m) invokeRestart("muffleMessage"),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    })
  cat(sprintf("OMX %s k=%d logLik=%.8f degenerate=%d se=%d conv=%d\n", arm,
              k, as.numeric(logLik(fit)),
              any(grepl("degenerate boundary", w, fixed = TRUE)),
              any(grepl("Standard errors are not available", w, fixed = TRUE)),
              fit$opt$convergence))
}

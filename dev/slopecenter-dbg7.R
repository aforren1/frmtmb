# Lane slopecenter: does the us() density through its triangular factor
# (no Sigma formed, no second factorization) remove the noise of a
# correlation far out? Refits the designs that still warn at the
# maximum, with the registry's us density as shipped and as patched.
# Usage: Rscript dev/slopecenter-dbg7.R <plain|tri>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
if (identical(a[1], "tri")) {
  reg <- ns$frmtmb_covstruct_registry
  e <- reg$reg$us
  e$nll <- function(b, theta, blk) {
    d <- blk[["dim"]]
    if (d == 1L) return(sum(RTMB::dnorm(b, 0, exp(theta), log = TRUE)))
    W <- ns$us_chol_L(theta[-seq_len(d)], d) * ns$sd_floored(theta[seq_len(d)])
    n <- length(b) %/% d
    dim(b) <- c(d, n)
    z <- RTMB::solve(W, b)
    -0.5 * sum(z * z) - n * sum(log(RTMB::diag(W))) - n * d / 2 * log(2 * pi)
  }
  reg$reg$us <- e
}
source("dev/slopecenter-designs.R")
cases <- list(c("grby3", 1), c("grby3", 4), c("grby3", 6), c("grby3", 7),
              c("nested_year", 1), c("nested_year", 10), c("grby_year", 3),
              c("grby_year", 5), c("ar_year", 6), c("subset_year", 5),
              c("fac_year", 1), c("fac_year", 3), c("two_slopes", 2))
for (cs in cases) {
  ds <- designs[[cs[1]]]
  d <- ds$data(as.integer(cs[2]))
  w <- character(0)
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(frm(ds$form, data = d, family = ds$family),
    warning = function(x) {
      w <<- c(w, substr(conditionMessage(x), 1, 70))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  cat(sprintf("%-12s %2s ll %.8f t %.2f warns %d %s\n", cs[1], cs[2],
              as.numeric(logLik(f)), proc.time()[["elapsed"]] - t0, length(w),
              paste(w, collapse = " || ")))
}

# Review of lane compoisk: per arm (RV_ARM), fractional q and y; on the
# lane arm also the mean form across a solved mode of 1, and the time and
# memory of one row near the term cap at derivative orders 1 and 4.
arm <- Sys.getenv("RV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "\n")
cat("fractional q, com_poisson (q = 2, 2.5, 3; mu 3 shape 2):\n")
r <- withCallingHandlers(frmtmb:::com_poisson_cdf_log(c(2, 2.5, 3), 3, 2),
                         warning = function(w) {
                           cat("  warning:", conditionMessage(w), "\n")
                           invokeRestart("muffleWarning")
                         })
print(r)
cat("lpdf at y = 2.5:", suppressWarnings(brmsfamily("com_poisson")$lpdf(
  2.5, list(mu = 3, shape = 2), list())), "\n")
if (arm == "after") {
  cat("\nmean form across a solved mode of 1 (llam = 0)\n")
  fam <- compois()
  for (nv in c(1e-3, 0.05, 2, 50)) {
    E <- frmtmb:::cmp_sums(0, nv, 0, -1, 1, 1L)$der[[1]][1, 1]
    ms <- E * (1 + c(-1e-8, -1e-12, 1e-12, 1e-8))
    ll <- frmtmb:::cmp_solve(log(ms), rep(nv, 4))
    lp <- vapply(ms, function(m) fam$lpdf(3, list(mu = m, nu = nv), list()), 0)
    tp <- function(m) {
      t <- RTMB::MakeTape(function(v) {
        sum(fam$lpdf(c(0, 3, 7), list(mu = exp(v[1]), nu = exp(v[2])), list()))
      }, c(log(m), log(nv)))
      H <- t$jacfun()$jacfun()
      c(t$jacobian(c(log(m), log(nv))), H(c(log(m), log(nv))))
    }
    g <- t(vapply(ms, tp, numeric(6)))
    # second differences: the jump across (cols 2-3) vs the step either
    # side (1-2, 3-4), scaled to the step widths
    sl <- function(v) c(left = (v[2] - v[1]) / (ms[2] - ms[1]),
                        across = (v[3] - v[2]) / (ms[3] - ms[2]),
                        right = (v[4] - v[3]) / (ms[4] - ms[3]))
    cat(sprintf("nu %g mean %.12g llam %s\n", nv, E,
                paste(sprintf("%.3e", ll), collapse = " ")))
    cat("  d lpmf / d mean (left, across, right):",
        paste(sprintf("%.10g", sl(lp)), collapse = " "), "\n")
    for (k in 1:6) {
      cat(sprintf("  deriv %d (left, across, right): %s\n", k,
                  paste(sprintf("%.6g", sl(g[, k])), collapse = " ")))
    }
  }
  cat("\none row near the cap: terms, time and memory\n")
  cs <- frmtmb:::cmp_sums
  for (p in list(c(1e4, 1e-5), c(1e4, 3e-6))) {
    for (ord in c(1L, 4L)) {
      invisible(gc(reset = TRUE))
      t0 <- proc.time()[[3]]
      r <- cs(p[2] * log(p[1]), p[2], 5, 5, 0, ord)
      el <- proc.time()[[3]] - t0
      g <- gc()
      cat(sprintf("mu %g nu %g order %d: %.1f s, max Vcells used %.0f MB, lpmf %s\n",
                  p[1], p[2], ord, el, g[2, 6], format(r$val)))
    }
  }
}
cat("RV5 DONE\n")

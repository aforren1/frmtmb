# Lane smallsilent: the GEV's tape Hessian at z = xi x = 1, the clamp of
# log1p_ratio(), on each slot.
#   Rscript dev/smallsilent-gevdbg2.R <base|lane>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(RTMB); library(frmtmb)})
cat("lib", dirname(find.package("frmtmb")), "\n")
fam <- gen_extreme_value()
tapev <- function(slot, y, mu, ls, xi) {
  p <- c(mu, ls, log1p(xi))
  tp <- RTMB::MakeTape(function(p) {
    fam[[slot]](y, list(mu = p[1], sigma = exp(p[2]), xi = expm1(p[3]),
                        .eta_sigma = p[2], .eta_xi = p[3]), list())
  }, p)
  list(v = tp(p), g = as.vector(tp$jacobian(p)),
       h = tp$jacfun()$jacobian(p))
}
for (xi in c(1e-12, 0.5, 1e-4)) for (zz in c(0.999, 1, 1.001)) {
  x <- zz / xi
  for (slot in c("lpdf", "cdf", "lccdf")) {
    r <- tapev(slot, x, 0, 0, xi)
    cat(sprintf("xi %g z %g %-5s v %.10g grad %s hessNaN %d\n", xi, zz, slot,
                r$v, paste(signif(r$g, 5), collapse = " "),
                sum(!is.finite(r$h))))
  }
}
f <- function(p) frmtmb:::log1p_ratio(p[1])
tp <- RTMB::MakeTape(f, 1)
for (z in c(0.999, 1, 1.001)) {
  cat(sprintf("log1p_ratio z %g v %.17g g %.17g h %.6g\n", z, tp(z),
              tp$jacobian(z), tp$jacfun()$jacobian(z)))
}

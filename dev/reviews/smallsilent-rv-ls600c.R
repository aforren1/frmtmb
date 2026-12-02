# Reviewer of lane smallsilent: below the new switch (w < 600) the tape
# still reads log(-expm1(-exp(-w))). Is the GEV lccdf Hessian finite on
# [20, 600] at xi near 0 (lane build)?
#   Rscript smallsilent-rv-ls600c.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
fam <- gen_extreme_value()
mk <- function(p) list(mu = p[1], sigma = exp(p[2]), xi = expm1(p[3]),
                       .eta_mu = p[1], .eta_sigma = p[2], .eta_xi = p[3])
xs <- seq(20, 600, by = 0.5)
for (xi in c(0, 1e-8, -1e-8, 1e-6, -1e-6, 1e-4, -1e-4, 0.01, -0.01)) {
  p0 <- c(0, 0, log1p(xi))
  bad <- vapply(xs, function(x) {
    tp <- RTMB::MakeTape(function(p) fam$lccdf(x, mk(p), list()), p0)
    !all(is.finite(c(tp$jacobian(p0), tp$jacfun()$jacobian(p0))))
  }, NA)
  cat(sprintf("BELOW xi %-6g x 20..600 (%d points): nonfinite %d%s\n", xi,
              length(xs), sum(bad),
              if (any(bad)) sprintf(" first x %g", xs[which(bad)[1]]) else ""))
}
cat("done\n")

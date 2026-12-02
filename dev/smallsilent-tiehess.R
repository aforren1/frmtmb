# Lane smallsilent, fix round 1: ad_min_far()'s own gradient and Hessian
# at a tie and next to it, in x alone (m a constant) and in (x, m), and
# the intermediate quotient i = p / (|x - m| + 1e-100).
#   Rscript dev/smallsilent-tiehess.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(RTMB))
amin <- get("ad_min_far", asNamespace("frmtmb"))
iq <- function(x, m) {
  d <- x - m
  a <- abs(d)
  0.5 * (d + a) / (a + 1e-100)
}
for (m in c(1, 0.69, 700)) for (x in m + c(0, 1e-99, -1e-99, 1e-90, 1e-3)) {
  t1 <- RTMB::MakeTape(function(p) amin(p[1], m), x)
  t2 <- RTMB::MakeTape(function(p) amin(p[1], p[2]), c(x, m))
  ti <- RTMB::MakeTape(function(p) iq(p[1], m), x)
  cat(sprintf(paste("m %-4g x-m %-7.2g | x alone: g %g h %g | (x, m): g %s",
                    "h %s | quotient i %.3g: g %.3g h %.3g\n"), m, x - m,
              t1$jacobian(x), t1$jacfun()$jacobian(x),
              paste(t2$jacobian(c(x, m)), collapse = " "),
              paste(t2$jacfun()$jacobian(c(x, m)), collapse = " "),
              ti(x), ti$jacobian(x), ti$jacfun()$jacobian(x)))
}

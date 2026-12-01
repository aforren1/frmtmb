# Lane quadanchor, item 5285: scan RTMB's pnorm(log.p = TRUE) derivative
# for non-finite values on both tails (4001 log-spaced points of |x| in
# [1e2, 1e16] per side), plain and through pnorm_log_tape() (the lane's
# installed copy).
#   Rscript dev/quadanchor-pnorm3.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
pll <- get("pnorm_log_tape", asNamespace("frmtmb"))
jp <- MakeTape(function(x) RTMB::pnorm(x, log.p = TRUE), 0)$jacfun()
jc <- MakeTape(function(x) pll(x), 0)$jacfun()
xs <- 10^seq(2, 16, length.out = 4001)
for (sgn in c(-1, 1)) {
  x <- sgn * xs
  dp <- vapply(x, jp, 0)
  dc <- vapply(x, jc, 0)
  bad_p <- !is.finite(dp)
  bad_c <- !is.finite(dc)
  cat(sprintf("side %+d: plain non-finite %d (range %s), clamped %d (range %s)\n",
              sgn, sum(bad_p),
              if (any(bad_p)) paste(format(range(x[bad_p]), digits = 3),
                                    collapse = " to ") else "-",
              sum(bad_c),
              if (any(bad_c)) paste(format(range(x[bad_c]), digits = 3),
                                    collapse = " to ") else "-"))
  if (sgn < 0) {
    rel <- abs(dc / (-x) - 1)
    cat(sprintf("  clamped derivative against -x: max rel %.2e over the side\n",
                max(rel)))
  }
}

# Lane quadanchor, item 5285: RTMB's pnorm(log.p = TRUE) on the tape, its
# value and first derivative, against the lane's pnorm_log_tape() (the
# installed copy in the lane library), at points in both tails. Inside
# [-1000, 1000] the two must agree bitwise in value, first and second
# derivative.
#   Rscript dev/quadanchor-pnorm.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
plain <- function(w) RTMB::pnorm(w, log.p = TRUE)
clamp <- get("pnorm_log_tape", asNamespace("frmtmb"))
tp <- MakeTape(function(x) plain(x), 0)
tc <- MakeTape(function(x) clamp(x), 0)
jp <- tp$jacfun()
jc <- tc$jacfun()
# the Mills-ratio series for the true derivative of log Phi at x < 0
dtrue <- function(x) {
  if (x > -30) return(stats::dnorm(x) / stats::pnorm(x))
  -x / (1 - 1 / x^2 + 3 / x^4 - 15 / x^6)
}
for (x in c(-3e12, -4.46e9, -3.5e9, -1e9, -1e8, -1e7, -1e6, -1e5, -1e4,
            -1001, -1000, -999, -10, 0, 10, 1e3, 1e6, 1e9, 1e12)) {
  cat(sprintf(paste0("x %+.4e plain %.10e d %+.6e | clamp %.10e d %+.6e |",
                     " R %.10e dtrue %+.6e\n"),
              x, tp(x), jp(x), tc(x), jc(x),
              stats::pnorm(x, log.p = TRUE), dtrue(x)))
}
set.seed(1)
xs <- c(stats::runif(20000, -1000, 1000), stats::rnorm(20000, 0, 3),
        -1000, 1000, 0)
vp <- vapply(xs, tp, 0)
vc <- vapply(xs, tc, 0)
dp <- vapply(xs, function(x) jp(x), 0)
dc <- vapply(xs, function(x) jc(x), 0)
cat("inside [-1000, 1000]:", length(xs), "points; value identical",
    sum(identical(vp, vc)), "/ per point", sum(vp == vc),
    "; derivative equal", sum(dp == dc), "\n")
cat("derivative not equal at:", format(xs[dp != dc], digits = 17), "\n")
# the second derivative, which sdreport()'s Hessian reads
hp <- tp$jacfun()$jacfun()
hc <- tc$jacfun()$jacfun()
h1 <- vapply(xs[1:2000], function(x) hp(x), 0)
h2 <- vapply(xs[1:2000], function(x) hc(x), 0)
cat("second derivative equal on", sum(h1 == h2), "of 2000\n")

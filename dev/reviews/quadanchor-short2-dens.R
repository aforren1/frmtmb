# Short check 2 of lane quadanchor: is the skew-normal quadrature
# slowdown on a fit without an escape the density's? The lane library,
# sn_quad of quadanchor-short2-time.R, timed with skew_normal_lpdf() as
# the lane wrote it and with RTMBdist::dskewnorm2() put back in its place.
#   Rscript quadanchor-short2-dens.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
set.seed(42)
d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:40, each = 5)))
eta <- 0.3 + 0.5 * d$x + stats::rnorm(40, 0, 0.5)[d$g]
invisible(stats::rpois(200, exp(eta)))
invisible(stats::rbinom(200, 1, stats::plogis(eta)))
invisible(eta + stats::rnorm(200))
d$ys <- 0.5 * d$x + stats::rnorm(40, 0, 0.6)[d$g] + sn(200, 4)
run <- function(lab) {
  tm <- numeric(5)
  for (i in 1:5) {
    t0 <- proc.time()[["elapsed"]]
    f <- suppressWarnings(frm(ys ~ x + (1 | g), family = skew_normal(),
                              data = d, quadrature = TRUE))
    tm[i] <- proc.time()[["elapsed"]] - t0
  }
  cat(sprintf("DENS %-12s min %.2f s (runs %s) ll %.10f\n", lab, min(tm),
              paste(format(tm, digits = 3), collapse = ","),
              as.numeric(logLik(f))))
}
run("lane")
ns <- asNamespace("frmtmb")
unlockBinding("skew_normal_lpdf", ns)
assign("skew_normal_lpdf", function(y, mu, sigma, alpha) {
  RTMBdist::dskewnorm2(y, mu, sigma, alpha, log = TRUE)
}, ns)
run("dskewnorm2")
cat("END\n")

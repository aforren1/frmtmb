# Lane seremeas (from dev/reviews/cumse-rr-secant.R at c5198119): can
# se_axis_remeasure() take a secant for the curvature? A mock fit whose
# objective along the first axis is C x^2 / 2 - A (1 - cos(kappa x)).
# With period 2048 the probe's step (4096) and half step (2048) land on
# whole periods; with period 1024 the quarter step (1024) does too. A
# quartic C x^2 / 2 + D x^4 shows the bound on a monotone curvature.
#   Rscript dev/seremeas-secant.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "\n")
mock <- function(fn, gr) {
  env <- new.env()
  env$last.par <- c(0, 0)
  list(opt = list(par = c(a = 0, b = 0)),
       obj = list(fn = fn, gr = gr, env = env),
       control = list(grad_tol = 1e-3))
}
H0 <- matrix(c(1e-9, 0, 0, 50), 2)
E0 <- matrix(c(0, 1e-7, 1e-7, 0), 2)
run <- function(label, fit, local) {
  ax <- frmtmb:::se_axis_remeasure(fit, H0, E0)
  got <- if (is.null(ax)) NA_real_ else ax$H[1, 1]
  cat(sprintf("RESULT %s: curvature at the estimate %.6g, measured %s, ratio %s\n",
              label, local, format(got, digits = 6),
              format(got / local, digits = 4)))
}
C <- 3e-9
for (per in c(2048, 1024)) {
  kap <- 2 * pi / per
  A <- C / (2 * kap^2)
  f1 <- function(x) C * x[1]^2 / 2 - A * (1 - cos(kap * x[1])) + 25 * x[2]^2
  g1 <- function(x) c(C * x[1] - A * kap * sin(kap * x[1]), 50 * x[2])
  run(sprintf("periodic, period %g", per), mock(f1, g1), C - A * kap^2)
}
for (D in c(0, 1e-17, 1e-16, 1e-15, 1e-14)) {
  f2 <- function(x) C * x[1]^2 / 2 + D * x[1]^4 + 25 * x[2]^2
  g2 <- function(x) c(C * x[1] + 4 * D * x[1]^3, 50 * x[2])
  run(sprintf("quartic D = %g", D), mock(f2, g2), C)
}

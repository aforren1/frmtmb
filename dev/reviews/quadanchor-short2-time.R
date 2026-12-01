# Short check 2 of lane quadanchor: fits the change should not touch,
# timed on one library (minimum of 3 runs per fit), with logLik so the
# two arms can be compared.
#   Rscript quadanchor-short2-time.R <lib|base>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "version",
    format(packageVersion("frmtmb")), "\n")
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
set.seed(42)
d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:40, each = 5)),
                h = factor(rep(1:8, each = 25)))
eta <- 0.3 + 0.5 * d$x + stats::rnorm(40, 0, 0.5)[d$g]
d$yp <- stats::rpois(200, exp(eta))
d$yb <- stats::rbinom(200, 1, stats::plogis(eta))
d$yg <- eta + stats::rnorm(200)
d$ys <- 0.5 * d$x + stats::rnorm(40, 0, 0.6)[d$g] + sn(200, 4)
d$yn <- 0.5 * d$x + stats::rnorm(8, 0, 0.6)[d$h] +
  stats::rnorm(40, 0, 0.4)[d$g] + stats::rnorm(200)
# the finite-design draw of short check 1 (true alpha 8, seed 1) whose
# start sits on alpha's stall and whose Laplace escape leaves it
set.seed(7000 + 800 + 1)
d8 <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
d8$y <- 0.5 * d8$x + stats::rnorm(15, 0, 0.8)[d8$g] + sn(60, 8)
cases <- list(
  pois_quad = function() frm(yp ~ x + (1 | g), family = poisson(), data = d,
                             quadrature = TRUE),
  bern_quad = function() frm(yb ~ x + (1 | g), family = bernoulli(),
                             data = d, quadrature = TRUE),
  gaus_quad = function() frm(yg ~ x + (1 | g), family = gaussian(), data = d,
                             quadrature = TRUE),
  nested_quad = function() frm(yn ~ x + (1 | h / g), family = gaussian(),
                               data = d, quadrature = TRUE),
  sn_fixed = function() frm(ys ~ x, family = skew_normal(), data = d),
  sn_laplace = function() frm(ys ~ x + (1 | g), family = skew_normal(),
                              data = d),
  sn_quad = function() frm(ys ~ x + (1 | g), family = skew_normal(),
                           data = d, quadrature = TRUE),
  sn_quad_stall = function() frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
                                 family = skew_normal(), data = d8,
                                 quadrature = TRUE,
                                 start = list(betad = c(0, 0)))
)
for (nm in names(cases)) {
  tm <- numeric(3)
  for (i in 1:3) {
    t0 <- proc.time()[["elapsed"]]
    f <- suppressWarnings(suppressMessages(cases[[nm]]()))
    tm[i] <- proc.time()[["elapsed"]] - t0
  }
  esc <- f$opt$stationary_escape
  cat(sprintf("TIME %-14s min %.2f s (runs %s) ll %.10f esc %s\n", nm,
              min(tm), paste(format(tm, digits = 3), collapse = ","),
              as.numeric(logLik(f)),
              if (is.null(esc)) "none" else
                paste(names(esc), format(esc, digits = 3), collapse = " ")))
}
cat("END\n")

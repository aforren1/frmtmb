# Lane drawlaw: the fits of the new tests in
# tests/testthat/test-predict-draw-check.R with the data perturbed by a
# few ulps, times 1 + 2e-15 k, k = 0 to 20 (y for the random-slope fit,
# x for the mixtures, whose counts must stay whole). Per rounding, what
# each test asserts:
#   slope    the verdict, warn-only, the direction maps, and the new
#            level's 98% and 90% widths over 2000 draws, seed 1, against
#            the normal law's (assertions: < 0.85 and > 0.9)
#   mixheavy the rows predict() (1000 draws, seed 1) says the mean is
#            driven at, and the largest k (assertion: it warns)
#   mixgood  the same on two-component data (assertion: no warning)
# Usage: Rscript dev/drawlaw-ulp.R <lib> <tag>
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), " tag", args[2], "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
slope <- function(k) {
  set.seed(2014)
  d <- data.frame(g = factor(rep(1:15, each = 8)), x = stats::rnorm(120))
  ug <- stats::rnorm(15, 0, 0.8)
  sg <- stats::rnorm(15, 0, 0.1)
  d$y <- 1 + 0.5 * d$x + ug[d$g] + sg[d$g] * d$x + stats::rnorm(120)
  d$y <- d$y * (1 + 2e-15 * k)
  q(frm(bf(y ~ x + (1 + x | g)), data = d))
}
mixheavy <- function(k) {
  set.seed(1)
  x <- stats::rnorm(300)
  invisible(stats::runif(300))
  d <- data.frame(x = x, y = stats::rpois(300, exp(1 + 0.3 * x)))
  d$x <- d$x * (1 + 2e-15 * k)
  q(frm(bf(y ~ x), family = mixture(poisson(), poisson()), data = d))
}
mixgood <- function(k) {
  set.seed(1)
  d <- data.frame(x = stats::rnorm(300))
  c2 <- stats::runif(300) < 0.4
  d$y <- stats::rpois(300, exp(ifelse(c2, 2.3, 0.7) + 0.3 * d$x))
  d$x <- d$x * (1 + 2e-15 * k)
  q(frm(bf(y ~ x), family = mixture(poisson(), poisson()), data = d))
}
heavy_said <- function(fit) {
  said <- character(0)
  set.seed(1)
  withCallingHandlers(predict(fit, ndraws = 1000),
    frmtmb_draw_heavy_mean = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }, warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage"))
  if (!length(said)) return("none")
  sub("^predict\\(\\): at ([0-9]+) of ([0-9]+) rows.*Pareto k up to ([-0-9.e]+),.*$",
      "rows \\1 of \\2, k up to \\3", said[1])
}
nd <- data.frame(x = 2, g = factor("new"))
w <- function(p, a) unname(diff(stats::quantile(p, c(a / 2, 1 - a / 2))))
for (k in 0:20) {
  fit <- slope(k)
  set.seed(1)
  p1 <- q(predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 2000,
                  summary = FALSE))
  chk <- fit$cache[["draw_check"]]
  dl <- fit$cache[["draw_dir_law"]]
  chk0 <- chk
  chk0$fire <- FALSE
  assign("draw_check", chk0, envir = fit$cache)
  set.seed(1)
  p0 <- q(predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 2000,
                  summary = FALSE))
  cat(sprintf("slope    k %2d fire %-5s warn_only %-5s dir %8.4f maps %s | w98 ratio %.4f w90 ratio %.4f | logLik %.10f\n",
              k, chk$fire, chk$warn_only, chk$dir,
              if (is.list(dl)) length(dl) else "-", w(p1, 0.02) / w(p0, 0.02),
              w(p1, 0.1) / w(p0, 0.1), -fit$opt$objective))
}
for (nm in c("mixheavy", "mixgood")) {
  for (k in 0:20) {
    fit <- get(nm)(k)
    cat(sprintf("%-8s k %2d %s | fire %s | logLik %.10f\n", nm, k,
                heavy_said(fit), isTRUE(fit$cache[["draw_check"]]$fire),
                -fit$opt$objective))
  }
}
cat("DONE\n")

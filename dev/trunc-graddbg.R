# Lane trunc: which parameter's gradient of a far-tail window disagrees
# with differences of the reference (dev/trunc-tails.R, GEV and student
# rows), and whether the doubles or the tape is the one that is off.
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
suppressPackageStartupMessages(library(Rmpfr))
B <- 2000
m <- function(v) mpfr(v, B)
fam_of <- function(f) frmtmb:::as_frmtmb_family(f)
cases <- list(
  gev = list(fam = gen_extreme_value(), p = c(mu = 0, sigma = 1, xi = 0.2),
             lo = 5e8, hi = 1e9,
             S = function(q, p) {
               t <- (1 + p$xi * (q - p$mu) / p$sigma)^(-1 / p$xi)
               -expm1(-t)
             }),
  student = list(fam = student(), p = c(mu = 0, sigma = 1, nu = 4),
                 lo = 1e6, hi = 2e6, fixed = "nu",
                 S = function(q, p) {
                   t <- (q - p$mu) / p$sigma
                   0.5 - t * (t * t + 6) / (2 * (t * t + 4)^1.5)
                 }))
for (nm in names(cases)) {
  k <- cases[[nm]]
  fam <- fam_of(k$fam)
  free <- setdiff(names(k$p), k$fixed)
  av <- list(cens = 2, cens_y2 = k$hi)
  f_dbl <- function(th) {
    dp <- as.list(k$p)
    dp[free] <- as.list(th)
    as.numeric(frmtmb:::row_lpdf(fam, k$lo, k$lo, dp, av, NULL))
  }
  f_ref <- function(th) {
    pp <- lapply(as.list(k$p), m)
    for (j in seq_along(free)) pp[[free[j]]] <- m(th[j])
    as.numeric(log(k$S(m(k$lo), pp) - k$S(m(k$hi), pp)))
  }
  th0 <- unname(k$p[free])
  tp <- RTMB::MakeTape(function(th) {
    dp <- as.list(k$p)
    for (j in seq_along(free)) dp[[free[j]]] <- th[j]
    sum(frmtmb:::row_lpdf(fam, k$lo, k$lo, dp, av, NULL))
  }, th0)
  # the reference's derivative by a 2000-bit central difference
  dref <- vapply(seq_along(free), function(j) {
    h <- 1e-30
    pp <- function(s) {
      q <- lapply(as.list(k$p), m)
      for (i in seq_along(free)) q[[free[i]]] <- m(th0[i])
      q[[free[j]]] <- q[[free[j]]] + s * m(h)
      log(k$S(m(k$lo), q) - k$S(m(k$hi), q))
    }
    as.numeric((pp(1) - pp(-1)) / (2 * m(h)))
  }, 0)
  cat("==", nm, "\n")
  cat("  value: tape", format(tp(th0), digits = 15), " doubles",
      format(f_dbl(th0), digits = 15), " ref", format(f_ref(th0), digits = 15),
      "\n")
  cat("  grad tape    :", format(as.numeric(tp$jacobian(th0)), digits = 10), "\n")
  cat("  grad nD(dbl) :", format(numDeriv::grad(f_dbl, th0), digits = 10), "\n")
  cat("  grad nD(ref) :", format(numDeriv::grad(f_ref, th0), digits = 10), "\n")
  cat("  grad mpfr cd :", format(dref, digits = 10), "\n")
}

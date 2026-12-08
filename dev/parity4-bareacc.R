# Accuracy of the cheap "bare" deviance form of dev/parity4-prof.R (bd0
# direct, Binet's remainder from lgamma()) against 256 bits, beside
# RTMB::dbeta() on the tape; 20 beta draws, p = 0.3, seed 20261205.
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
ns <- asNamespace("frmtmb"); ad_max <- ns$ad_max
bare <- function(z, zc, p, q, phi) {
  bd0 <- function(x, m) x * log(x / m) + m - x
  mm <- function(x) lgamma(x) - (x - 0.5) * log(x) + x - 0.5 * log(2 * pi)
  -phi * (bd0(p, z) + bd0(q, zc)) - log(z) - log(zc) +
    0.5 * (log(p) + log(q) + log(phi) - log(2 * pi)) -
    mm(p * phi) - mm(q * phi) + mm(phi)
}
set.seed(20261205)
p <- 0.3; q <- 1 - p
for (phi in 10^c(0, 2, 4, 6, 8)) {
  z <- stats::rbeta(20, p * phi, q * phi); z <- 1 - (1 - z); zc <- 1 - z
  Z <- mpfr(z, 256); A <- mpfr(p, 256) * phi; B <- (1 - mpfr(p, 256)) * phi
  ref <- as.numeric(lgamma(A + B) - lgamma(A) - lgamma(B) + (A - 1) * log(Z) +
                      (B - 1) * log(1 - Z))
  sc <- pmax(1, abs(ref))
  Fb <- MakeTape(function(t) bare(z, zc, t[1], 1 - t[1], t[2]), c(p, phi))
  Fr <- MakeTape(function(t) RTMB::dbeta(z, t[1] * t[2], (1 - t[1]) * t[2],
                                         log = TRUE), c(p, phi))
  cat(sprintf("phi %.0e: bare %.2g, RTMB::dbeta %.2g\n", phi,
              max(abs(Fb(c(p, phi)) - ref) / sc), max(abs(Fr(c(p, phi)) - ref) / sc)))
}

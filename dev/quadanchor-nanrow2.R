# Lane quadanchor, item 5285: the pieces of one row's skew-normal log
# density at the nodes where dev/quadanchor-nanrow.R found a non-finite
# gradient with a finite value (u = -3.16e3, alpha 3e7; u = -3.16e11,
# alpha 2). Each piece's gradient in (mu, log sigma, alpha).
#   Rscript dev/quadanchor-nanrow2.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
pll <- get("pnorm_log_tape", asNamespace("frmtmb"))
pieces <- list(
  z = function(p, u) {
    alpha <- p[3]
    delta <- alpha / sqrt(1 + alpha^2)
    omega <- exp(p[2]) / sqrt(1 - (2 * delta^2) / pi)
    xi <- p[1] + u - omega * delta * sqrt(2 / pi)
    (0.3 - xi) / omega
  },
  w = function(p, u) {
    alpha <- p[3]
    delta <- alpha / sqrt(1 + alpha^2)
    omega <- exp(p[2]) / sqrt(1 - (2 * delta^2) / pi)
    xi <- p[1] + u - omega * delta * sqrt(2 / pi)
    alpha * (0.3 - xi) / omega
  },
  lphi = function(p, u) {
    alpha <- p[3]
    delta <- alpha / sqrt(1 + alpha^2)
    omega <- exp(p[2]) / sqrt(1 - (2 * delta^2) / pi)
    xi <- p[1] + u - omega * delta * sqrt(2 / pi)
    pll(alpha * (0.3 - xi) / omega)
  },
  lphi_plain = function(p, u) {
    alpha <- p[3]
    delta <- alpha / sqrt(1 + alpha^2)
    omega <- exp(p[2]) / sqrt(1 - (2 * delta^2) / pi)
    xi <- p[1] + u - omega * delta * sqrt(2 / pi)
    RTMB::pnorm(alpha * (0.3 - xi) / omega, log.p = TRUE)
  },
  dnorm = function(p, u) {
    alpha <- p[3]
    delta <- alpha / sqrt(1 + alpha^2)
    omega <- exp(p[2]) / sqrt(1 - (2 * delta^2) / pi)
    xi <- p[1] + u - omega * delta * sqrt(2 / pi)
    RTMB::dnorm((0.3 - xi) / omega, log = TRUE)
  }
)
for (cs in list(c(-3162.2776601683795, 3e7), c(-3.1622776601683795e11, 2))) {
  u <- cs[1]
  p0 <- c(0, 0, cs[2])
  cat(sprintf("u %.6e alpha %.0e\n", u, cs[2]))
  for (nm in names(pieces)) {
    tp <- MakeTape(function(p) pieces[[nm]](p, u), p0)
    cat(sprintf("  %-10s value %s grad %s\n", nm, format(tp(p0), digits = 6),
                paste(format(as.numeric(tp$jacobian(p0)), digits = 4),
                      collapse = " ")))
  }
  x <- MakeTape(function(p) pieces$w(p, u), p0)(p0)
  jx <- MakeTape(function(x) RTMB::pnorm(x, log.p = TRUE), 0)$jacfun()
  cat(sprintf("  d/dx pnorm(x, log.p) at x = w = %.6e: %s\n", x,
              format(jx(x))))
}

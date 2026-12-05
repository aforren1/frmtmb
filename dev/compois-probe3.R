# Lane compois: RTMB::dcompois() (TMB's mode parameterization) on the
# tape. The AD gradient in (log mu, log shape) against Richardson
# differences of the long-series reference, the Hessian's finiteness, and
# the jump of TMB's normalizer where it switches to its Laplace form.
#
#   COMPOIS_ARM=before Rscript dev/compois-probe3.R > dev/compois-out/probe3.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
cat("rcompois exported:", exists("rcompois", asNamespace("RTMB")), "\n")

ref_logZ <- function(mu, nu) {
  K <- ceiling(max(2000, mu + 80 * sqrt(mu / min(nu, 1)) + 1000))
  k <- 0:K
  lw <- nu * (k * log(mu) - lgamma(k + 1))
  m <- max(lw)
  m + log(sum(exp(lw - m)))
}
ref_lp <- function(p, y) {
  mu <- exp(p[1]); nu <- exp(p[2])
  sum(nu * (y * log(mu) - lgamma(y + 1)) - ref_logZ(mu, nu))
}
f <- function(p) {
  sum(RTMB::dcompois(YY, exp(p[1]), exp(p[2]), log = TRUE))
}
for (pr in list(c(3, 2), c(0.5, 0.3), c(3, 1), c(20, 3), c(99, 3),
                c(101, 3), c(700, 0.3), c(5, 30))) {
  YY <- c(0, 1, floor(pr[1]), floor(pr[1]) + 4)
  p0 <- log(pr)
  tp <- RTMB::MakeTape(f, p0)
  g_ad <- tp$jacobian(p0)
  g_nd <- numDeriv::grad(function(p) ref_lp(p, YY), p0, method = "Richardson")
  h <- RTMB::MakeTape(function(p) tp$jacobian(p), p0)$jacobian(p0)
  cat(sprintf(paste0("mu %g shape %g: tape - double %.2e | grad rel err ",
                     "%.2e %.2e | hessian finite %s\n"),
              pr[1], pr[2], tp(p0) - f(p0),
              g_ad[1] / g_nd[1] - 1, g_ad[2] / g_nd[2] - 1,
              all(is.finite(h))))
}
cat("\n## the jump at TMB's Laplace switch (mu = 100, shape 3)\n")
for (mu in c(100 - 1e-9, 100 + 1e-9)) {
  cat(sprintf("mu %.10f: logZ TMB - reference %.3e\n", mu,
              -RTMB::dcompois(0, mu, 3, log = TRUE) - ref_logZ(mu, 3)))
}
cat("\nDONE probe3\n")

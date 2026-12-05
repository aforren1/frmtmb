# Reviewer: value and derivative of the changed log-odds forms across
# the lane's switch points (probit |eta| = 1000, cloglog 709.78 and
# 1000, cauchit far tails), on the tape, lane build. Jumps are measured
# between the last point inside and the first outside, against the
# smooth change the true function makes over that step.
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", find.package("frmtmb"), "\n")
L <- frmtmb:::frmtmb_links
tapeval <- function(f, x) {
  tp <- RTMB::MakeTape(function(p) f(p), x[1])
  cbind(x = x, v = vapply(x, function(z) as.numeric(tp(z)), 0),
        d = vapply(x, function(z) as.numeric(tp$jacobian(z)), 0))
}
show <- function(lab, m) {
  for (i in seq_len(nrow(m))) {
    cat(sprintf("%-10s x %.17g value %.17g deriv %.17g\n", lab, m[i, 1],
                m[i, 2], m[i, 3]))
  }
}
# probit across 1000: steps of a few ulps and of 1e-6
for (s in c(1, -1)) {
  x <- s * c(1000 - 1e-6, 1000 - 2.3e-13, 1000, 1000 + 2.3e-13, 1000 + 1e-6)
  show("probit", tapeval(L$probit$logit_eta, x))
}
# true derivative of the probit log-odds at 1000: dnorm/pnorm(-x) + dnorm/pnorm(x)
x <- 1000
cat(sprintf("probit true deriv at 1000 (series x + 1/x - 2/x^3): %.17g\n",
            x + 1 / x - 2 / x^3))
# cloglog across -40 (lower clamp, existing), 709.78 and 1000
show("cloglog", tapeval(L$cloglog$logit_eta,
                        c(-40 - 1e-9, -40, -40 + 1e-9, 709.78 - 1e-9,
                          709.78, 709.78 + 1e-9, 999.999999, 1000,
                          1000.000001, 1e14, 1e15, 1e300)))
# the composed quantities an ordinal density reads: log F and log(1 - F)
lF <- function(p) frmtmb:::log_inv_logit(L$cloglog$logit_eta(p))
l1mF <- function(p) frmtmb:::log1m_inv_logit(L$cloglog$logit_eta(p))
show("cll logF", tapeval(lF, c(3, 40, 709, 709.78, 710, 1e4)))
show("cll l1mF", tapeval(l1mF, c(3, 40, 709, 709.7, 709.78, 709.79, 710, 1e4)))
cat(sprintf("true l1mF = -exp(x): at 709.7 %.17g, deriv %.17g\n",
            -exp(709.7), -exp(709.7)))
# cauchit: value against pcauchy, derivative against 1 / (pi F (1 - F) (1 + x^2))
x <- c(-1e300, -1e200, -1e154, -1e16, -1e8, -1e3, -7, -1e-300, 0, 1e-300,
       7, 1e3, 1e8, 1e16, 1e154, 1e200, 1e300)
m <- tapeval(L$cauchit$logit_eta, x)
want <- pcauchy(x, log.p = TRUE) - pcauchy(x, lower.tail = FALSE, log.p = TRUE)
dw <- dcauchy(x) * (1 / pcauchy(x) + 1 / pcauchy(x, lower.tail = FALSE))
for (i in seq_along(x)) {
  cat(sprintf("cauchit x %9.3g value %.17g relerr %.2e deriv %.6e relerr %.2e\n",
              x[i], m[i, 2], abs(m[i, 2] - want[i]) / max(1, abs(want[i])),
              m[i, 3], abs(m[i, 3] - dw[i]) / abs(dw[i])))
}
cat("DONE switch\n")

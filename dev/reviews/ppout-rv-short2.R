# Reviewer short check (lane ppout, fix round 1): round trips on the
# counts that take the fuzzed bisection (no R quantile function), and
# their p = ppois-style ties. Data seed 20261203, 200 rows.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", dirname(find.package("frmtmb")), "\n")
est <- function(fit, ...) {
  predict(fit, summary = FALSE, ndraws = 1, propagate_error = FALSE, ...)
}
set.seed(20261203)
n <- 200
d <- data.frame(x = runif(n, -1, 1), tr = sample(5:12, n, TRUE))
d$yh <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(1 + d$x)) + 1)
d$yz <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(1 + d$x)))
d$yb <- rbinom(n, d$tr, rbeta(n, 3, 3))
d$yd <- floor(rweibull(n, 1.5, exp(1 + 0.5 * d$x)))
fits <- list(
  hurdle_poisson = frm(bf(yh ~ x), family = hurdle_poisson(), data = d),
  zero_inflated_poisson = frm(bf(yz ~ x), family = zero_inflated_poisson(), data = d),
  beta_binomial = frm(bf(yb | trials(tr) ~ x), family = beta_binomial(), data = d),
  discrete_weibull = suppressWarnings(frm(bf(yd ~ x), family = discrete_weibull(), data = d)))
for (nm in names(fits)) {
  f <- fits[[nm]]
  for (k in c(0, 1, 2, 4, 7)) {
    P <- as.numeric(est(f, output = "probability", q = k))
    Q <- as.numeric(est(f, output = "quantile", p = P))
    S <- as.numeric(est(f, output = "probability", q = k, lower.tail = FALSE))
    QS <- as.numeric(est(f, output = "quantile", p = S, lower.tail = FALSE))
    # one ulp either side of the attained value
    Qa <- as.numeric(est(f, output = "quantile", p = pmin(P * (1 + 2e-16), 1)))
    Qb <- as.numeric(est(f, output = "quantile", p = P * (1 - 4e-16)))
    cat(sprintf("%-22s k=%d: q(prob(k)) != k on %3d; upper %3d; p*(1+2e-16) != k on %3d; p*(1-4e-16) != k on %3d (of %d; rows with P=1: %d)\n",
                nm, k, sum(Q != k, na.rm = TRUE), sum(QS != k, na.rm = TRUE),
                sum(Qa != k, na.rm = TRUE), sum(Qb != k, na.rm = TRUE), n, sum(P == 1)))
  }
}
cat("done\n")

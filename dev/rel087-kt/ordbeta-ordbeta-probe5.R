# Lane ordbeta, probe 5: the rows where frmtmb and brms 2.24.0 differ
# on doubles (probe 4) against the density in 200-bit arithmetic
# (Rmpfr), from mu as given. Output: dev/ordbeta-out/probe5.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(brms); library(frmtmb); library(Rmpfr)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
ob <- frmtmb::ordbeta
exact <- function(y, mu, phi, xi, kap) {
  P <- 200
  mu <- mpfr(mu, P)
  m <- log(mu) - log(1 - mu)
  pl <- function(x) 1 / (1 + exp(-x))
  a <- mpfr(xi, P) - m
  b <- a + mpfr(kap, P)
  if (y == 0) return(asNumeric(log(pl(a))))
  if (y == 1) return(asNumeric(log(1 - pl(b))))
  # the beta term in doubles: both sides read it the same way from mu
  asNumeric(log(pl(b) - pl(a))) +
    dbeta(y, asNumeric(mu) * phi, asNumeric(1 - mu) * phi, log = TRUE)
}
set.seed(101)
n <- 2000
y <- c(rep(0, 300), rep(1, 300), runif(n - 600))
for (lkn in c("logit", "probit", "probit_approx", "cloglog", "cauchit")) {
  fam <- ob(lkn)
  eta <- rnorm(n, 0, 3)
  mu <- fam$linkinv(eta)
  phi <- exp(rnorm(n, 1.5, 0.5))
  xi <- rnorm(n, -1.5, 1)
  kap <- exp(rnorm(n, 1, 0.5))
  dp <- list(mu = mu, phi = phi, xi = xi, kappa = kap)
  ours <- fam$lpdf(y, dp, list())
  ref <- brms::dordbeta(y, mu, phi, xi, kap, log = TRUE)
  fin <- is.finite(ref) & is.finite(ours)
  # absolute difference on the log scale, relative above 1
  d <- abs(ours - ref) / pmax(abs(ref), 1)
  d[!fin] <- NA
  bad <- which(d > 1e-10)
  cat(sprintf("%-13s finite in both: %d; differ by more than 1e-10: %d\n",
              lkn, sum(fin), length(bad)))
  if (length(bad)) {
    ex <- vapply(bad, function(i) exact(y[i], mu[i], phi[i], xi[i], kap[i]),
                 0)
    eo <- abs(ours[bad] - ex) / pmax(abs(ex), 1)
    eb <- abs(ref[bad] - ex) / pmax(abs(ex), 1)
    cat(sprintf("  error against 200-bit: frmtmb max %.3g, brms max %.3g; frmtmb closer on %d of %d\n",
                max(eo), max(eb), sum(eo <= eb), length(bad)))
  }
  inf_b <- which(is.infinite(ref) & !is.infinite(ours) & mu > 0 & mu < 1)
  if (length(inf_b)) {
    ex <- vapply(inf_b, function(i) exact(y[i], mu[i], phi[i], xi[i],
                                          kap[i]), 0)
    cat(sprintf("  brms -Inf, frmtmb finite, mu inside (0, 1): %d rows; frmtmb error against 200-bit max %.3g\n",
                length(inf_b), max(abs(ours[inf_b] - ex) / pmax(abs(ex), 1))))
  }
}
cat("DONE\n")

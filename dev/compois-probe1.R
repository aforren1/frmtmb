# Lane compois, item 1 and 2: which parameterization each piece uses, and
# the accuracy of each normalizer and mean against a long-series
# reference (checked against Rmpfr at 200 bits).
#
#   COMPOIS_ARM=before Rscript dev/compois-probe1.R > dev/compois-out/probe1-before.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages({library(frmtmb); library(brms)})

# Exact log normalizer and mean of the MODE parameterization
# p(y) propto (mu^y / y!)^nu, by a long log-sum-exp series.
ref_mode <- function(mu, nu) {
  K <- ceiling(max(2000, mu + 80 * sqrt(mu / min(nu, 1)) + 1000))
  k <- 0:K
  lw <- nu * (k * log(mu) - lgamma(k + 1))
  m <- max(lw)
  w <- exp(lw - m)
  s <- sum(w)
  c(logZ = m + log(s), mean = sum(k * w) / s, last = lw[K + 1] - m)
}
ref_mpfr <- function(mu, nu, K = 4000) {
  k <- Rmpfr::mpfr(0:K, 200)
  lw <- nu * (k * log(Rmpfr::mpfr(mu, 200)) - lgamma(k + 1))
  w <- exp(lw)
  as.numeric(c(log(sum(w)), sum(k * w) / sum(w)))
}

grid <- expand.grid(mu = c(0.5, 1, 2, 5, 10, 20, 50, 100, 150, 200, 700,
                           1000),
                    nu = c(0.3, 1, 3))
rows <- list()
for (i in seq_len(nrow(grid))) {
  mu <- grid$mu[i]; nu <- grid$nu[i]
  r <- ref_mode(mu, nu)
  bz <- brms:::log_Z_com_poisson(log(mu), nu)
  bm <- brms:::mean_com_poisson(mu, nu)
  tz <- -RTMB::dcompois(0, mu, nu, log = TRUE)
  rows[[i]] <- data.frame(
    nu = nu, mu = mu,
    brms_approx = brms:::com_poisson_use_approx(log(mu), nu),
    tmb_laplace = mu > 100 && mu * nu > 200 && nu < 2 * mu,
    ref_logZ = r[["logZ"]], ref_mean = r[["mean"]],
    brms_dlogZ = bz - r[["logZ"]],
    tmb_dlogZ = tz - r[["logZ"]],
    brms_relmean = bm / r[["mean"]] - 1)
}
tab <- do.call(rbind, rows)
cat("\n## normalizer and mean of the mode parameterization\n")
print(format(tab, digits = 4), row.names = FALSE)

cat("\n## reference check against Rmpfr (200 bits, k = 0..4000)\n")
for (p in list(c(0.5, 0.3), c(5, 3), c(200, 1), c(1000, 0.3), c(50, 3))) {
  if (p[1] > 600) next
  m <- ref_mpfr(p[1], p[2])
  r <- ref_mode(p[1], p[2])
  cat(sprintf("mu %g nu %g: dlogZ %.3e  relmean %.3e\n", p[1], p[2],
              r[["logZ"]] - m[1], r[["mean"]] / m[2] - 1))
}

cat("\n## what frmtmb's family reads mu as (arm's build)\n")
fam <- frmtmb::compois()
for (p in list(c(3, 2), c(3, 0.3), c(20, 3))) {
  mu <- p[1]; nu <- p[2]
  y <- 0:3000
  lp <- fam$lpdf(y, list(mu = mu, nu = nu), list())
  pm <- exp(lp)
  cat(sprintf(paste0("mu %g nu %g: mass %.12f  mean of frmtmb pmf %.8f  ",
                     "mean_fn %.8f  mode-param mean %.8f  brms mean %.8f\n"),
              mu, nu, sum(pm), sum(y * pm),
              fam$post$mean_fn(list(mu = mu, nu = nu), list()),
              ref_mode(mu, nu)[["mean"]], brms:::mean_com_poisson(mu, nu)))
  lb <- brms:::dcom_poisson(0:5, mu, nu, log = TRUE)
  cat("  frmtmb lpdf - brms dcom_poisson at y = 0..5:",
      format(lp[1:6] - lb, digits = 4), "\n")
}
cat("\nDONE probe1\n")

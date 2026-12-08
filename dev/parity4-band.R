# Where should log_dbeta_blend()'s band in log(phi) sit, now that the
# deviance form has bd0_ad()? Per-cell errors on doubles of the
# written-out form, the deviance form, and the blend at three bands,
# against 256 bits, phi 1 to 1e3 at quarter decades, 40 draws a cell
# plus a fixed z grid. Seed 20261205.
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
dev <- ns$log_dbeta_dev
lbeta_ad <- ns$lbeta_ad
sm <- ns$ad_smooth01
wo <- function(z, zc, p, q, phi) {
  (p * phi - 1) * log(z) + (q * phi - 1) * log(zc) - lbeta_ad(p * phi, q * phi)
}
band <- function(lo, hi) function(z, zc, p, q, phi) {
  w <- sm((log(phi) - log(lo)) / (log(hi) - log(lo)))
  w * dev(z, zc, p, q, phi) + (1 - w) * wo(z, zc, p, q, phi)
}
arms <- list(wo = wo, dev = dev, b100 = band(100, 10^2.5),
             b31 = band(10^1.5, 100), b10 = band(10, 10^1.5))
prec <- 256
set.seed(20261205)
pair <- function(p) {
  if (p >= 0.5) c(p, 1 - p) else { q <- 1 - p; if (q == 1) c(p, 1) else c(1 - q, q) }
}
ref_ld <- function(z, p, phi) {
  Z <- mpfr(z, prec); ZC <- 1 - Z
  PHI <- mpfr(phi, prec); A <- mpfr(p, prec) * PHI; B <- (1 - mpfr(p, prec)) * PHI
  as.numeric(lgamma(A + B) - lgamma(A) - lgamma(B) + (A - 1) * log(Z) +
               (B - 1) * log(ZC))
}
ps <- c(1e-12, 1e-6, 1e-3, 0.1, 0.3, 0.5, 0.7, 0.9, 1 - 1e-3, 1 - 1e-6,
        1 - 1e-12)
zgrid <- c(1e-300, 1e-20, 1e-3, 0.1, 0.5, 0.9, 1 - 1e-3, 1 - 1e-9)
rows <- list()
for (phi in 10^seq(0, 3, by = 0.25)) for (p0 in ps) {
  pq <- pair(p0)
  zz <- t(vapply(c(zgrid, stats::rbeta(40, pq[1] * phi, pq[2] * phi)),
                 pair, numeric(2)))
  zz <- zz[zz[, 1] > 0 & zz[, 2] > 0, , drop = FALSE]
  ref <- ref_ld(zz[, 1], pq[1], phi)
  sc <- pmax(1, abs(ref))
  e <- vapply(arms, function(f) {
    max(abs(f(zz[, 1], zz[, 2], pq[1], pq[2], phi) - ref) / sc)
  }, 0)
  e["rdbeta"] <- max(abs(stats::dbeta(zz[, 1], pq[1] * phi, pq[2] * phi,
                                      log = TRUE) - ref) / sc)
  rows[[length(rows) + 1L]] <- data.frame(phi = phi, p = p0, t(e))
}
res <- do.call(rbind, rows)
agg <- aggregate(res[, -(1:2)], list(phi = res$phi), max)
print(format(agg, digits = 2), row.names = FALSE)
cat("max over phi 1 to 1e3:\n")
print(signif(apply(res[, -(1:2)], 2, max), 2))
cat("DONE\n")

# Prototype: the deviance terms of log_dbeta_dev() through a bd0() with
# a series where p is near z, as R's bd0() does, against the current
# r log r + (1 - r) form. Kernel table as dev/parity4-betadigits.R.
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
ad_smooth01 <- ns$ad_smooth01
ad_min <- ns$ad_min
ad_max <- ns$ad_max
lgamma_binet_any <- ns$lgamma_binet_any
lbeta_ad <- ns$lbeta_ad

# x log(x / m) + m - x for x, m > 0; near x = m by R's series in
# v = (x - m) / (x + m), whose x - m is exact there
bd0_ad <- function(x, m, K = 12L) {
  d <- x - m
  sm <- x + m
  v <- d / sm
  # the series is read at v held inside |v| <= 0.1, where K terms reach
  # 0.01^K; it carries weight 0 beyond
  vc <- ad_max(ad_min(v, 0.1), -0.1)
  ser <- d * vc
  ej <- 2 * x * vc
  v2 <- vc * vc
  for (j in seq_len(K)) {
    ej <- ej * v2
    ser <- ser + ej / (2 * j + 1)
  }
  w <- ad_smooth01((abs(v) - 0.05) / 0.05)
  dir <- x * log(x / m) + m - x
  (1 - w) * ser + w * dir
}
dev2 <- function(z, zc, p, q, phi) {
  -phi * (bd0_ad(p, z) + bd0_ad(q, zc)) -
    log(z) - log(zc) + 0.5 * (log(p) + log(q) + log(phi) - log(2 * pi)) -
    lgamma_binet_any(p * phi) - lgamma_binet_any(q * phi) +
    lgamma_binet_any(phi)
}
blend2 <- function(z, zc, p, q, phi) {
  w <- ad_smooth01((log(phi) - log(100)) / (0.5 * log(10)))
  a <- p * phi
  b <- q * phi
  w * dev2(z, zc, p, q, phi) +
    (1 - w) * ((a - 1) * log(z) + (b - 1) * log(zc) - lbeta_ad(a, b))
}
blend <- ns$log_dbeta_blend
prec <- 256
set.seed(20261205)
pair <- function(p) {
  # below 2^-54 the complement rounds to 1; the reference takes it exactly
  if (p >= 0.5) c(p, 1 - p) else { q <- 1 - p; if (q == 1) c(p, 1) else c(1 - q, q) }
}
ref_ld <- function(z, zc, p, q, phi) {
  Z <- mpfr(z, prec); ZC <- 1 - Z
  PHI <- mpfr(phi, prec); A <- mpfr(p, prec) * PHI; B <- (1 - mpfr(p, prec)) * PHI
  as.numeric(lgamma(A + B) - lgamma(A) - lgamma(B) + (A - 1) * log(Z) +
               (B - 1) * log(ZC))
}
ps <- c(1e-12, 1e-9, 1e-6, 1e-3, 0.1, 0.3, 0.5, 0.7, 0.9, 1 - 1e-3,
        1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
zgrid <- c(1e-300, 1e-100, 1e-20, 1e-8, 1e-3, 0.1, 0.5, 0.9, 1 - 1e-3,
           1 - 1e-9)
phis <- 10^seq(-8, 8, by = 0.25)
rows <- list()
for (phi in phis) for (p0 in ps) {
  pq <- pair(p0)
  p <- pq[1]; q <- pq[2]
  zd <- stats::rbeta(30, p * phi, q * phi)
  z0 <- c(zgrid, zd)
  z0 <- z0[is.finite(z0) & z0 > 0 & z0 < 1]
  zz <- t(vapply(z0, pair, numeric(2)))
  z <- zz[, 1]; zc <- zz[, 2]
  ref <- ref_ld(z, zc, p, q, phi)
  ok <- is.finite(ref)
  if (!any(ok)) next
  z <- z[ok]; zc <- zc[ok]; ref <- ref[ok]
  sc <- pmax(1, abs(ref))
  err <- function(v) max(abs(v - ref) / sc)
  F2 <- RTMB::MakeTape(function(th) blend2(z, zc, th[1], th[2], th[3]),
                       c(p, q, phi))
  e2 <- abs(dev2(z, zc, p, q, phi) - ref) / sc
  if (max(e2) > 1e-14) {
    j <- which.max(e2)
    cat(sprintf("dev2 %.2g at phi %.3g p %.3g z %.17g ref %.6g\n", e2[j],
                phi, p, z[j], ref[j]))
  }
  rows[[length(rows) + 1L]] <- data.frame(
    phi = phi, p = p0, cur = err(blend(z, zc, p, q, phi)),
    bd0_dbl = err(blend2(z, zc, p, q, phi)),
    bd0_tape = err(F2(c(p, q, phi))),
    dev2 = err(dev2(z, zc, p, q, phi)),
    wo = err((p * phi - 1) * log(z) + (q * phi - 1) * log(zc) -
               lbeta_ad(p * phi, q * phi)),
    rdbeta = err(stats::dbeta(z, p * phi, q * phi, log = TRUE)),
    gfin = all(is.finite(F2$jacfun()(c(p, q, phi)))))
}
res <- do.call(rbind, rows)
by_phi <- do.call(rbind, lapply(split(res, res$phi), function(d) {
  data.frame(phi = d$phi[1], cur = max(d$cur), bd0_dbl = max(d$bd0_dbl),
             bd0_tape = max(d$bd0_tape), rdbeta = max(d$rdbeta),
             dev2 = max(d$dev2), wo = max(d$wo),
             gfin = all(d$gfin))
}))
print(format(by_phi, digits = 2), row.names = FALSE)
cat("cells bd0_tape > rdbeta:", sum(res$bd0_tape > res$rdbeta), "of",
    nrow(res), "; worst ratio", max(res$bd0_tape / res$rdbeta), "\n")
w <- res[res$bd0_tape > 2 * res$rdbeta & res$bd0_tape > 1e-14, ]
print(format(w, digits = 2), row.names = FALSE)
cat("DONE\n")

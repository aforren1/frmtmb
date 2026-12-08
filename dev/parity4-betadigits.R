# Accuracy of the beta log density kernel, old (RTMB::dbeta(), TMB's
# written-out lgamma() form on the tape, R's dbeta() on doubles) against
# log_dbeta_blend(), against a 256-bit reference, on the tape and on
# doubles. Inputs are exact doubles with p + q = 1 and z + zc = 1 exactly,
# so the table measures the kernel and not the rounding of a complement.
# Usage: Rscript dev/parity4-betadigits.R <lib or "base">
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
cat("lib:", find.package("frmtmb"), "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "Rmpfr",
    format(packageVersion("Rmpfr")), "\n")
blend <- frmtmb:::log_dbeta_ad
prec <- 256
set.seed(20261205)

# a pair (p, q) of doubles with p + q = 1 exactly: the larger is formed
# first, the smaller as 1 minus it (exact by Sterbenz)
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
phis <- 10^seq(-8, 8, by = 0.5)
rows <- list()
for (phi in phis) for (p0 in ps) {
  pq <- pair(p0)
  p <- pq[1]; q <- pq[2]
  zd <- stats::rbeta(10, p * phi, q * phi)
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
  old_d <- RTMB::dbeta(z, p * phi, q * phi, log = TRUE)
  new_d <- blend(z, zc, p, q, phi)
  Fo <- RTMB::MakeTape(function(th) {
    RTMB::dbeta(z, th[1] * th[3], th[2] * th[3], log = TRUE)
  }, c(p, q, phi))
  Fn <- RTMB::MakeTape(function(th) {
    blend(z, zc, th[1], th[2], th[3])
  }, c(p, q, phi))
  Fo1 <- Fo$jacfun()
  Fn1 <- Fn$jacfun()
  rows[[length(rows) + 1L]] <- data.frame(
    phi = phi, p = p0, n = length(z), old_tape = err(Fo(c(p, q, phi))),
    old_dbl = err(old_d), new_tape = err(Fn(c(p, q, phi))),
    new_dbl = err(new_d),
    old_grad_finite = all(is.finite(Fo1(c(p, q, phi)))),
    new_grad_finite = all(is.finite(Fn1(c(p, q, phi)))))
}
res <- do.call(rbind, rows)
saveRDS(res, "dev/parity4-betadigits.rds")
by_phi <- do.call(rbind, lapply(split(res, res$phi), function(d) {
  data.frame(phi = d$phi[1], points = sum(d$n),
             old_tape = max(d$old_tape), old_dbl = max(d$old_dbl),
             new_tape = max(d$new_tape), new_dbl = max(d$new_dbl),
             new_over_old_tape = max(d$new_tape) / max(d$old_tape),
             grad_finite_old = all(d$old_grad_finite),
             grad_finite_new = all(d$new_grad_finite))
}))
cat("BEGIN TABLE (max over p and z of |err| / max(1, |ref|))\n")
print(format(by_phi, digits = 2), row.names = FALSE)
cat("END TABLE\n")
cat("cells where new_tape > old_tape:", sum(res$new_tape > res$old_tape),
    "of", nrow(res), "\n")
w <- res[res$new_tape > res$old_tape, ]
if (nrow(w)) print(format(w[order(-w$new_tape), ][seq_len(min(15, nrow(w))), ],
                          digits = 2), row.names = FALSE)
cat("cells where new_dbl > old_dbl:", sum(res$new_dbl > res$old_dbl), "\n")
w <- res[res$new_dbl > res$old_dbl, ]
if (nrow(w)) print(format(w[order(-w$new_dbl), ][seq_len(min(15, nrow(w))), ],
                          digits = 2), row.names = FALSE)
cat("worst new_tape:", max(res$new_tape), " worst new_dbl:", max(res$new_dbl),
    " worst old_tape:", max(res$old_tape), " worst old_dbl:", max(res$old_dbl),
    "\n")
cat("DONE\n")

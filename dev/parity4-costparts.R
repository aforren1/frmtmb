# Which part of log_dbeta_blend() costs on the tape? Gradient of a
# 1000-row Beta() objective (as dev/parity4-betacost.R), one arm per
# variant of the density, interleaved, minimum over 5 rounds.
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
for (f in c("ad_smooth01", "ad_max", "ad_min", "bd0_ad", "lgamma_binet_any",
            "lbeta_ad", "log_dbeta_dev", "log_dbeta_blend", "lgamma_binet"))
  assign(f, ns[[f]])
set.seed(20261205)
n <- 1000
x <- stats::rnorm(n)
mu <- stats::plogis(0.3 + 0.5 * x)
phi <- 50
y <- stats::rbeta(n, mu * phi, (1 - mu) * phi)
wo_plain <- function(z, zc, p, q, phi) {
  a <- p * phi; b <- q * phi
  (a - 1) * log(z) + (b - 1) * log(zc) - lgamma(a) - lgamma(b) + lgamma(phi)
}
wo_lbeta <- function(z, zc, p, q, phi) {
  a <- p * phi; b <- q * phi
  (a - 1) * log(z) + (b - 1) * log(zc) - lbeta_ad(a, b)
}
f_dev <- function(z, zc, p, q, phi) {
  r1 <- p / z; r2 <- q / zc
  -phi * (z * (r1 * log(r1) + (1 - r1)) + zc * (r2 * log(r2) + (1 - r2)))
}
bd0_only <- function(z, zc, p, q, phi) -phi * (bd0_ad(p, z) + bd0_ad(q, zc))
binet3 <- function(z, zc, p, q, phi) {
  lgamma_binet_any(p * phi) + lgamma_binet_any(q * phi) +
    lgamma_binet_any(phi)
}
arms <- list(
  rtmb = function(z, zc, p, q, phi) RTMB::dbeta(z, p * phi, q * phi, log = TRUE),
  wo_plain = wo_plain, wo_lbeta = wo_lbeta, f_dev = f_dev,
  bd0 = bd0_only, binet3 = binet3, dev = log_dbeta_dev,
  blend = log_dbeta_blend)
mk <- function(dens) {
  RTMB::MakeADFun(function(pp) {
    th <- pp$th
    e <- th[1] + th[2] * x
    mp <- ns$dpar_complement(list(mu = 1 / (1 + exp(-e)), .eta_mu = e), "mu",
                             "logit")
    ph <- exp(th[3]) + 0 * e
    -sum(dens(y, 1 - y, mp$p, mp$q, ph))
  }, list(th = c(0.3, 0.5, log(phi))), silent = TRUE)
}
O <- lapply(arms, mk)
th <- c(0.3, 0.5, log(phi))
run <- function(k, reps) for (i in seq_len(reps)) O[[k]]$gr(th + i * 1e-9)
reps <- 200L
tm <- matrix(NA, 5, length(O), dimnames = list(NULL, names(O)))
for (r in 1:5) for (k in sample(names(O))) {
  t0 <- proc.time()[["elapsed"]]
  run(k, reps)
  tm[r, k] <- proc.time()[["elapsed"]] - t0
}
mn <- apply(tm, 2, min)
print(round(1e6 * mn / reps))
cat("us per gradient; ratio to rtmb:\n")
print(round(mn / mn[["rtmb"]], 2))
cat("DONE\n")

# A leaner beta log density for the tape: the deviance form alone, with
# Binet's remainder from lgamma() below 8 and an 8-term series above 10
# (blended), and bd0_ad() with its overflow guard as two logs. Swapped
# into the namespace in place of log_dbeta_blend() to measure, in one
# process: accuracy against 256 bits (as dev/parity4-betadigits.R) and
# whole-fit cost against RTMB::dbeta() and the current blend.
#   Rscript dev/parity4-lean.R acc|cost
args <- commandArgs(TRUE)
mode <- if (length(args)) args[1] else "acc"
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
ad_max <- ns$ad_max; ad_min <- ns$ad_min; ad_min_far <- ns$ad_min_far
ad_smooth01 <- ns$ad_smooth01

bd0_lean <- function(x, m) {
  d <- x - m
  v <- d / (x + m)
  vc <- ad_max(ad_min(v, 0.1), -0.1)
  ser <- d * vc
  ej <- 2 * x * vc
  v2 <- vc * vc
  for (j in seq_len(9L)) {
    ej <- ej * v2
    ser <- ser + ej / (2 * j + 1)
  }
  mh <- ad_max(m, 1e-300)
  lr <- log(x / mh) + log(mh / m)
  w <- ad_smooth01((abs(v) - 0.05) / 0.05)
  ser + w * (x * lr + m - x - ser)
}
binet8 <- function(x) {
  ix2 <- 1 / (x * x)
  (1 / 12 - ix2 * (1 / 360 - ix2 * (1 / 1260 - ix2 * (1 / 1680 -
    ix2 * (1 / 1188 - ix2 * (691 / 360360 - ix2 * (1 / 156 -
    ix2 * (3617 / 122400)))))))) / x
}
m_lean <- function(x) {
  x <- ad_max(x, 2^-1074)
  w <- ad_smooth01((x - 8) / 2)
  xs <- ad_min_far(x, 10)
  small <- lgamma(xs) - (xs - 0.5) * log(xs) + xs - 0.5 * log(2 * pi)
  small + w * (binet8(ad_max(x, 8)) - small)
}
dbeta_lean <- function(z, zc, p, q, phi) {
  tiny <- 2^-1074
  a0 <- p * phi
  b0 <- q * phi
  pc <- ad_max(p, tiny)
  qc <- ad_max(q, tiny)
  -phi * (bd0_lean(pc, z) + bd0_lean(qc, zc)) - log(z) - log(zc) +
    0.5 * (log(pc) + log(qc) + log(phi) - log(2 * pi)) -
    m_lean(a0) - m_lean(b0) + m_lean(phi) + log((a0 / ad_max(a0, tiny)) *
                                                  (b0 / ad_max(b0, tiny)))
}
dbeta_rtmb <- function(z, zc, p, q, phi) {
  RTMB::dbeta(z, p * phi, q * phi, log = TRUE)
}
blend_cur <- ns$log_dbeta_blend
swap <- function(f) {
  unlockBinding("log_dbeta_blend", ns)
  assign("log_dbeta_blend", f, envir = ns)
  lockBinding("log_dbeta_blend", ns)
}

if (mode == "acc") {
  suppressMessages(library(Rmpfr))
  prec <- 256
  set.seed(20261205)
  pair <- function(p) {
    if (p >= 0.5) c(p, 1 - p) else { q <- 1 - p; if (q == 1) c(p, 1) else c(1 - q, q) }
  }
  ref_ld <- function(z, p, phi) {
    Z <- mpfr(z, prec); ZC <- 1 - Z
    PHI <- mpfr(phi, prec); A <- mpfr(p, prec) * PHI
    B <- (1 - mpfr(p, prec)) * PHI
    as.numeric(lgamma(A + B) - lgamma(A) - lgamma(B) + (A - 1) * log(Z) +
                 (B - 1) * log(ZC))
  }
  ps <- c(1e-12, 1e-9, 1e-6, 1e-3, 0.1, 0.3, 0.5, 0.7, 0.9, 1 - 1e-3,
          1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
  zgrid <- c(1e-300, 1e-100, 1e-20, 1e-8, 1e-3, 0.1, 0.5, 0.9, 1 - 1e-3,
             1 - 1e-9)
  rows <- list()
  for (phi in 10^seq(-8, 8, by = 0.5)) for (p0 in ps) {
    pq <- pair(p0)
    zz <- t(vapply(c(zgrid, stats::rbeta(10, pq[1] * phi, pq[2] * phi)),
                   pair, numeric(2)))
    zz <- zz[zz[, 1] > 0 & zz[, 2] > 0, , drop = FALSE]
    ref <- ref_ld(zz[, 1], pq[1], phi)
    sc <- pmax(1, abs(ref))
    F <- RTMB::MakeTape(function(t) dbeta_lean(zz[, 1], zz[, 2], t[1], t[2], t[3]),
                        c(pq, phi))
    rows[[length(rows) + 1L]] <- data.frame(
      phi = phi, p = p0,
      lean = max(abs(dbeta_lean(zz[, 1], zz[, 2], pq[1], pq[2], phi) - ref) / sc),
      lean_tape = max(abs(F(c(pq, phi)) - ref) / sc),
      cur = max(abs(blend_cur(zz[, 1], zz[, 2], pq[1], pq[2], phi) - ref) / sc),
      rtmb_tape = max(abs(RTMB::MakeTape(function(t) dbeta_rtmb(zz[, 1], zz[, 2],
        t[1], t[2], t[3]), c(pq, phi))(c(pq, phi)) - ref) / sc),
      gfin = all(is.finite(F$jacfun()(c(pq, phi)))))
  }
  res <- do.call(rbind, rows)
  print(format(aggregate(res[, 3:7], list(phi = res$phi), max), digits = 2),
        row.names = FALSE)
  cat("worst lean", max(res$lean), "lean_tape", max(res$lean_tape), "cur",
      max(res$cur), "rtmb_tape", max(res$rtmb_tape), "\n")
  cat("cells lean_tape > 2 * rtmb_tape and > 1e-14:",
      sum(res$lean_tape > 2 * res$rtmb_tape & res$lean_tape > 1e-14), "\n")
} else {
  ctl <- function() { s <- 0; for (i in 1:3e6) s <- s + sqrt(i); s }
  tm1 <- function(expr) {
    t0 <- proc.time()[["elapsed"]]
    force(expr)
    proc.time()[["elapsed"]] - t0
  }
  set.seed(20261205)
  n <- 1000
  x <- stats::rnorm(n)
  g <- factor(sample(20, n, TRUE))
  mu <- stats::plogis(0.3 + 0.5 * x + stats::rnorm(20, 0, 0.3)[g])
  d <- data.frame(y = stats::rbeta(n, mu * 50, (1 - mu) * 50), x = x, g = g)
  arms <- list(rtmb = dbeta_rtmb, lean = dbeta_lean, cur = blend_cur)
  res <- NULL
  for (r in 1:3) for (k in sample(names(arms))) {
    swap(arms[[k]])
    t_c <- tm1(ctl())
    t_f <- tm1(f <- frm(bf(y ~ x), family = Beta(), data = d))
    t_r <- tm1(fr <- frm(bf(y ~ x + (1 | g)), family = Beta(), data = d))
    res <- rbind(res, data.frame(round = r, arm = k, control = t_c,
                                 fixed = t_f, re = t_r,
                                 ll_re = as.numeric(logLik(fr))))
  }
  swap(blend_cur)
  print(res, digits = 10)
  print(aggregate(cbind(control, fixed, re) ~ arm, res, min))
}
cat("DONE\n")

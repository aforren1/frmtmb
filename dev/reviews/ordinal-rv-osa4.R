# Reviewer, short check round 3: ord_cumulative_osa() with cauchit's
# signed gap. Lane build only; the pre-change one-step code of the other
# links is reproduced below (round 2's ord_cumulative_osa(), q path) and
# compared bit for bit with the installed one.
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
osa <- methods::getClass("osa", where = asNamespace("RTMB"))
fmt <- function(v) paste(format(v, digits = 10), collapse = " ")
mk <- function(y) methods::new(osa, x = as.numeric(y),
                               keep = matrix(1, length(y), 1))
# --- 1. HIGH 1 cases under cauchit: 3 of 4 rows crossed (category 3) ---
raw <- c(-1, log(0.5), log(1))   # tau -1, -0.5, 0.5
cs <- matrix(c(0, 0, 0, 0, -2, 0, 0, -2, 0, 0, -2, 0), 4, 3, byrow = TRUE)
y <- c(2, 1, 4, 3)
for (lk in c("cauchit", "logit")) {
  fam <- cumulative(lk)
  dp <- list(mu = rep(0.3, 4), disc = rep(1, 4), .cs = cs)
  a <- suppressWarnings(fam$lpdf(y, dp, list(), list(tau_raw = raw)))
  b <- suppressWarnings(as.numeric(fam$lpdf(mk(y), dp, list(),
                                            list(tau_raw = raw))))
  tp <- RTMB::MakeTape(function(m) {
    sum(fam$lpdf(mk(y[1:3]), list(mu = m, disc = rep(1, 3), .cs = cs[1:3, ]),
                 list(), list(tau_raw = raw)))
  }, rep(0.3, 3))
  cat(sprintf("CROSS %-7s data %s | osa %s | osa tape rows 1-3 sum %.10g grad %s\n",
              lk, fmt(a), fmt(b), as.numeric(tp(rep(0.3, 3))),
              fmt(as.numeric(tp$jacobian(rep(0.3, 3))))))
}
# --- 2. touch: category 3 thresholds equal (cs_2 = -1) --------------
for (lk in c("cauchit", "logit", "probit")) {
  fam <- cumulative(lk)
  for (yy in 1:4) {
    for (eta in c(0.3, 1e8, 1e160)) {
      dp <- list(mu = eta, disc = 1, .cs = matrix(c(0, -1, 0), 1, 3))
      a <- suppressWarnings(fam$lpdf(yy, dp, list(), list(tau_raw = raw)))
      b <- suppressWarnings(as.numeric(fam$lpdf(mk(yy), dp, list(),
                                                list(tau_raw = raw))))
      tp <- RTMB::MakeTape(function(m) {
        fam$lpdf(mk(yy), list(mu = m, disc = 1,
                              .cs = matrix(c(0, -1, 0), 1, 3)), list(),
                 list(tau_raw = raw))
      }, eta)
      cat(sprintf("TOUCH %-7s y=%d eta=%-6.3g data %-14s osa %-14s tape %-14s grad %s\n",
                  lk, yy, eta, fmt(a), fmt(b), fmt(as.numeric(tp(eta))),
                  fmt(as.numeric(tp$jacobian(eta)))))
    }
  }
}
# --- 3. no cs(), far out, every category: osa vs data, cauchit -------
fam <- cumulative("cauchit")
rw <- c(-1, log(1.5), log(1.5))
for (eta in c(-1e300, -1e160, -1e154, -1e16, -1e8, 0, 1e8, 1e16, 1e154,
              1e160, 1e300)) {
  dp <- list(mu = rep(eta, 4), disc = rep(1, 4))
  a <- fam$lpdf(1:4, dp, list(), list(tau_raw = rw))
  b <- as.numeric(fam$lpdf(mk(1:4), dp, list(), list(tau_raw = rw)))
  cat(sprintf("FAR eta %-7.3g data %s | osa %s | max abs diff %.2e\n", eta,
              fmt(a), fmt(b), max(abs(a - b)[is.finite(a)])))
}
# the same far points on the tape, which residuals(type = "osa") reads
for (eta in c(-1e300, -1e160, 1e160, 1e300)) {
  tp <- RTMB::MakeTape(function(m) {
    fam$lpdf(mk(1:4), list(mu = m + numeric(4), disc = rep(1, 4)), list(),
             list(tau_raw = rw))
  }, eta)
  cat(sprintf("FARTAPE eta %-7.3g osa tape %s\n", eta,
              fmt(as.numeric(tp(eta)))))
}
# --- 4. other links: bit-identical to the round 2 one-step code -------
old_osa <- function(ov, eta, tau, q, disc, cs, K1) {
  n <- length(ov$y)
  if (length(eta) < n) eta <- eta + numeric(n)
  if (length(disc) < n) disc <- disc + numeric(n)
  K <- K1 + 1L
  sel <- ns$ord_cat_sel(ov$y, K)
  th <- function(j) if (is.null(cs)) tau[j] else tau[j] - cs[, j]
  qk <- lapply(seq_len(K1), function(j) q(disc * (th(j) - eta)))
  L <- vector("list", K)
  s <- vector("list", K)
  L[[1L]] <- ns$log_inv_logit(qk[[1L]])
  s[[1L]] <- 1
  L[[K]] <- ns$log1m_inv_logit(qk[[K1]])
  s[[K]] <- 1
  if (K1 >= 2L) {
    for (k in 2:K1) {
      d <- qk[[k - 1L]] - qk[[k]]
      L[[k]] <- ns$log_inv_logit(qk[[k]]) + ns$log1m_inv_logit(qk[[k - 1L]]) +
        log(abs(expm1(d)) + 1e-300)
      s[[k]] <- -sign(d)
    }
  }
  m <- 0
  for (k in seq_len(K)) m <- m + sel[[k]] * L[[k]]
  tot <- 0
  for (k in seq_len(K)) {
    r <- L[[k]] - m
    tot <- tot + sel[[k]] * s[[k]] * exp(r - 0.5 * (r + abs(r)))
  }
  (m + log(tot)) * ov$keep
}
set.seed(7)
nn <- 400
ee <- c(rnorm(nn - 40, 0, 2), rep(c(-1e8, -1e4, -1000, -60, -40, 40, 60,
                                    1000, 1e4, 1e8), 4))
yy <- sample(1:4, nn, TRUE)
csm <- matrix(rnorm(nn * 3, 0, 0.5), nn, 3)
tau <- c(-1, 0.5, 2)
ndiff <- 0
nall <- 0
for (lkn in c("logit", "probit", "probit_approx", "cloglog", "softit")) {
  lk <- ns$get_link(lkn)
  for (cc in list(NULL, csm)) {
    for (dd in list(1, exp(rnorm(nn, 0, 0.3)))) {
      new <- suppressWarnings(as.numeric(ns$ord_cumulative_osa(
        ns$osa_unwrap(mk(yy)), ee, tau, lk, dd, cc, 3L)))
      old <- suppressWarnings(as.numeric(old_osa(ns$osa_unwrap(mk(yy)), ee, tau, ns$ord_q(lk),
                                                 dd, cc, 3L)))
      # and on the tape, value and gradient in eta
      tn <- RTMB::MakeTape(function(e) sum(ns$ord_cumulative_osa(
        ns$osa_unwrap(mk(yy[1:20])), e, tau, lk, 1, NULL, 3L)), ee[1:20])
      to <- RTMB::MakeTape(function(e) sum(old_osa(
        ns$osa_unwrap(mk(yy[1:20])), e, tau, ns$ord_q(lk), 1, NULL, 3L)), ee[1:20])
      same <- identical(new, old) &&
        identical(as.numeric(tn(ee[1:20])), as.numeric(to(ee[1:20]))) &&
        identical(as.numeric(tn$jacobian(ee[1:20])),
                  as.numeric(to$jacobian(ee[1:20])))
      nall <- nall + 1
      ndiff <- ndiff + !same
      cat(sprintf("BITWISE %-13s cs %-5s disc %-6s identical %s (non-finite %d)\n",
                  lkn, !is.null(cc), length(dd) > 1, same, sum(!is.finite(new))))
    }
  }
}
cat("BITWISE total", nall, "differ", ndiff, "\n")
# --- 5. fits: residuals(type = "osa") under cauchit ------------------
set.seed(20261203)
n <- 300
d <- data.frame(x = c(rnorm(n - 6), c(-6, -5, -4, 4, 5, 6)))
u <- rcauchy(n) + 0.5 * d$x
d$y <- 1L + (u > -1 + 0.4 * d$x) + (u > 0.3) + (u > 1.5 - 0.4 * d$x)
show_osa <- function(fit, lab, cs_term) {
  ff <- family(fit)
  dp <- ns$eval_dpars(fit)[[1L]]
  if (cs_term) {
    lp <- Filter(function(l) identical(l$dpar, "mu"), fit$frame$linpreds)[[1L]]
    dp[[".cs"]] <- outer(d$x, fit$estimates[[lp$cs[[1L]]$par]])
  }
  ex <- list(tau_raw = fit$estimates$tau_raw)
  a <- ff$lpdf(d$y, dp, list(), ex)
  b <- as.numeric(ff$lpdf(mk(d$y), dp, list(), ex))
  ok <- is.finite(a)
  r <- withCallingHandlers(residuals(fit, type = "osa")[, "Estimate"],
                           warning = function(w) {
                             cat("  warning:", conditionMessage(w), "\n")
                             invokeRestart("muffleWarning")
                           })
  cat(sprintf("FIT %-22s logLik %.10f | osa vs data max rel %.2e on %d finite rows, osa non-finite where data finite %d | residuals non-finite %d of %d\n",
              lab, as.numeric(logLik(fit)),
              max(abs(a - b)[ok] / pmax(1, abs(a[ok]))), sum(ok),
              sum(ok & !is.finite(b)), sum(!is.finite(r)), length(r)))
  if (cs_term) {
    tau_f <- ns$ord_threshold_values(ff, fit$estimates$tau_raw)
    thr <- matrix(tau_f, n, 3, byrow = TRUE) - dp[[".cs"]]
    cat("  rows with crossed thresholds:",
        sum(apply(thr, 1, function(t) any(diff(t) <= 0))), "\n")
  }
}
fit1 <- suppressWarnings(frm(y ~ x, family = cumulative("cauchit"), data = d))
show_osa(fit1, "cauchit y ~ x", FALSE)
fit2 <- suppressWarnings(frm(y ~ cs(x), family = cumulative("cauchit"),
                             data = d))
show_osa(fit2, "cauchit y ~ cs(x)", TRUE)
cat("DONE osa4\n")

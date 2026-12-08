# Reviewer of lane parity4: xbeta() and zero_one_inflated_beta() cdf_log
# slots against an independent 512-bit reference (the positive-term
# hypergeometric series of each tail of the incomplete beta), on doubles
# and on the tape, with tape gradients against 512-bit central
# differences. Seed 20261206.
#   Rscript dev/reviews/parity4-rv-cdf.R
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(frmtmb); library(Rmpfr)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "Rmpfr", format(packageVersion("Rmpfr")), "\n")
PB <- 384
m <- function(x) mpfr(x, PB)

# log I_x(a, b) by x^a (1-x)^b / (a B(a, b)) * sum_n (a+b)_n / (a+1)_n x^n,
# all terms positive. NULL when the series would need too many terms.
ibeta_series <- function(x, a, b, nmax = 30000) {
  if (as.numeric(x) <= 0) return(m(-Inf))
  nstar <- as.numeric(((a + b) * x - a - 1) / (1 - x))
  if (is.finite(nstar) && nstar > nmax) return(NULL)
  S <- m(0)
  t <- m(1)
  n0 <- 0
  repeat {
    k <- n0:(n0 + 499)
    r <- x * (a + b + k) / (a + 1 + k)
    tt <- t * cumprod(c(m(1), r[-length(r)]))
    S <- S + sum(tt)
    t <- tt[length(tt)] * r[length(r)]
    n0 <- n0 + 500
    if (as.numeric(r[length(r)]) < 1 &&
        as.numeric(t / S) < 2^-220) break
    if (n0 > nmax) return(NULL)
  }
  lpre <- a * log(x) + b * log1p(-x) - log(a) -
    (lgamma(a) + lgamma(b) - lgamma(a + b))
  lpre + log(S)
}
# both log tails at x (lower) with y = 1 - x given exactly
ibeta_tails <- function(x, y, a, b) {
  # the larger tail is taken as the complement of the smaller: formed
  # directly its prefactor's lgamma() rounding leaves 1e-90 absolute
  lF <- ibeta_series(x, a, b)
  lS <- ibeta_series(y, b, a)
  if (is.null(lF) && is.null(lS)) stop("neither series settled")
  if (is.null(lS) || (!is.null(lF) && as.numeric(lF) < as.numeric(lS))) {
    lS <- log1p(-exp(lF))
  } else {
    lF <- log1p(-exp(lS))
  }
  list(lFm = lF, lSm = lS)
}
plogis_m <- function(e) 1 / (1 + exp(-m(e)))
qlogis_m1 <- function(e) 1 / (1 + exp(m(e)))   # 1 - plogis(e)

ref_xbeta_tails <- function(q, eta, lphi, lkap, mud = NULL) {
  if (q < 0) return(list(lF = m(-Inf), lS = m(0)))
  if (q >= 1) return(list(lF = m(0), lS = m(-Inf)))
  phi <- exp(m(lphi)); kap <- exp(m(lkap)); if (!is.null(mud)) { phi <- m(exp(lphi)); kap <- m(exp(lkap)) }
  a <- plogis_m(eta) * phi; b <- qlogis_m1(eta) * phi; if (!is.null(mud)) { a <- m(mud) * phi; b <- (1 - m(mud)) * phi }
  d <- 1 + 2 * kap
  r <- ibeta_tails((m(q) + kap) / d, (1 - m(q) + kap) / d, a, b)
  list(lF = r$lFm, lS = r$lSm)
}
ref_zoib_tails <- function(q, eta, lphi, ez, ec, dbl = FALSE) {
  if (q < 0) return(list(lF = m(-Inf), lS = m(0)))
  if (q >= 1) return(list(lF = m(0), lS = m(-Inf)))
  phi <- exp(m(lphi))
  a <- plogis_m(eta) * phi; b <- qlogis_m1(eta) * phi
  zoi <- plogis_m(ez); coi <- plogis_m(ec); if (dbl) { phi <- m(exp(lphi)); a <- m(plogis(eta)) * phi; b <- (1 - m(plogis(eta))) * phi; zoi <- m(plogis(ez)); coi <- m(plogis(ec)) }
  if (q == 0) {
    bF <- m(0); bS <- m(1)
  } else {
    r <- ibeta_tails(m(q), 1 - m(q), a, b)
    bF <- exp(r$lFm); bS <- exp(r$lSm)
  }
  list(lF = log(zoi * (1 - coi) + (1 - zoi) * bF),
       lS = log(zoi * coi + (1 - zoi) * bS))
}

relerr <- function(got, ref) {
  ref <- as.numeric(ref)
  ifelse(got == ref, 0, abs(got - ref) / pmax(abs(ref), 1e-300))
}

fx <- xbeta()
fz <- zero_one_inflated_beta()
qs <- c(-1e-300, 0, 1e-300, 1e-12, 1e-3, 0.1, NA, 0.5, 0.9, 1 - 1e-6,
        1 - 1e-12, 1 - 2^-52, 1 - 2^-53, 1)

cat("\n== xbeta values (doubles path and tape path) against 512 bits\n")
rows <- list()
for (mu in c(1e-4, 0.02, 0.35, 0.9, 0.9999)) for (phi in c(1e-3, 0.5, 5, 300, 1e4, 1e5))
  for (kap in c(1e-6, 0.01, 0.2, 2)) {
    eta <- qlogis(mu); lphi <- log(phi); lkap <- log(kap)
    q <- qs; q[is.na(q)] <- plogis(eta)
    n <- length(q)
    dp <- list(mu = rep(plogis(eta), n), phi = rep(exp(lphi), n),
               kappa = rep(exp(lkap), n))
    pd <- fx$cdf_log(q, dp, list())
    tp <- RTMB::MakeTape(function(th) {
      d2 <- list(mu = (1 / (1 + exp(-th[1]))) + numeric(n), phi = exp(th[2]) + numeric(n),
                 kappa = exp(th[3]) + numeric(n), .eta_mu = th[1] + numeric(n))
      r <- fx$cdf_log(q, d2, list())
      c(r$lF, r$lS)
    }, c(eta, lphi, lkap))
    pt <- tp(c(eta, lphi, lkap)); cat("block mu", mu, "phi", phi, "kap", kap, format(Sys.time()), "
")
    for (i in seq_len(n)) {
      rf <- ref_xbeta_tails(q[i], eta, lphi, lkap); rd <- ref_xbeta_tails(q[i], eta, lphi, lkap, mud = plogis(eta))
      rows[[length(rows) + 1L]] <- data.frame(
        mu = mu, phi = phi, kap = kap, q = q[i],
        refF = as.numeric(rf$lF), refS = as.numeric(rf$lS),
        dF = relerr(pd$lF[i], rd$lF), dS = relerr(pd$lS[i], rd$lS),
        tF = relerr(pt[i], rf$lF), tS = relerr(pt[n + i], rf$lS),
        nan = any(is.nan(c(pd$lF[i], pd$lS[i], pt[i], pt[n + i]))),
        rF = relerr(stats::pbeta((min(max(q[i], 0), 1) + kap) / (1 + 2 * kap),
                                 mu * phi, (1 - mu) * phi, log.p = TRUE), rf$lF))
    }
  }
X <- do.call(rbind, rows)
X$rF[X$q < 0 | X$q >= 1] <- 0
cat("points", nrow(X), " NaN", sum(X$nan), "\n")
for (col in c("dF", "dS", "tF", "tS", "rF")) {
  i <- which.max(X[[col]])
  cat(sprintf("max %s %.3g at mu %g phi %g kap %g q %.17g (ref lF %.6g lS %.6g)\n",
              col, X[[col]][i], X$mu[i], X$phi[i], X$kap[i], X$q[i],
              X$refF[i], X$refS[i]))
}
cat("per phi, max over doubles and tape, both tails:\n")
print(aggregate(cbind(worst = pmax(dF, dS, tF, tS), pbeta_R = rF) ~ phi, X, max))
cat("count rel err > 1.4e-11:", sum(pmax(X$dF, X$dS, X$tF, X$tS) > 1.4e-11), "\n")
saveRDS(X, "dev/reviews/parity4-rv-out/cdf-xbeta.rds")

cat("\n== zoib values against 512 bits\n")
rows <- list()
for (mu in c(1e-4, 0.35, 0.9999)) for (phi in c(1e-3, 0.5, 300, 1e5))
  for (zc in list(c(0.25, 0.6), c(1e-12, 0.5), c(0.999, 1e-10))) {
    eta <- qlogis(mu); lphi <- log(phi); ez <- qlogis(zc[1]); ec <- qlogis(zc[2])
    q <- qs; q[is.na(q)] <- plogis(eta)
    n <- length(q)
    dp <- list(mu = rep(plogis(eta), n), phi = rep(exp(lphi), n),
               zoi = rep(plogis(ez), n), coi = rep(plogis(ec), n))
    pd <- fz$cdf_log(q, dp, list())
    tp <- RTMB::MakeTape(function(th) {
      d2 <- list(mu = (1 / (1 + exp(-th[1]))) + numeric(n), phi = exp(th[2]) + numeric(n),
                 zoi = (1 / (1 + exp(-th[3]))) + numeric(n),
                 coi = (1 / (1 + exp(-th[4]))) + numeric(n),
                 .eta_mu = th[1] + numeric(n), .eta_zoi = th[3] + numeric(n),
                 .eta_coi = th[4] + numeric(n))
      r <- fz$cdf_log(q, d2, list())
      c(r$lF, r$lS)
    }, c(eta, lphi, ez, ec))
    pt <- tp(c(eta, lphi, ez, ec))
    for (i in seq_len(n)) {
      rf <- ref_zoib_tails(q[i], eta, lphi, ez, ec); rd <- ref_zoib_tails(q[i], eta, lphi, ez, ec, dbl = TRUE)
      rows[[length(rows) + 1L]] <- data.frame(
        mu = mu, phi = phi, zoi = zc[1], coi = zc[2], q = q[i],
        refF = as.numeric(rf$lF), refS = as.numeric(rf$lS),
        dF = relerr(pd$lF[i], rd$lF), dS = relerr(pd$lS[i], rd$lS),
        tF = relerr(pt[i], rf$lF), tS = relerr(pt[n + i], rf$lS),
        nan = any(is.nan(c(pd$lF[i], pd$lS[i], pt[i], pt[n + i]))))
    }
  }
Z <- do.call(rbind, rows)
cat("points", nrow(Z), " NaN", sum(Z$nan), "\n")
for (col in c("dF", "dS", "tF", "tS")) {
  i <- which.max(Z[[col]])
  cat(sprintf("max %s %.3g at mu %g phi %g zoi %g coi %g q %.17g (ref lF %.6g lS %.6g)\n",
              col, Z[[col]][i], Z$mu[i], Z$phi[i], Z$zoi[i], Z$coi[i], Z$q[i],
              Z$refF[i], Z$refS[i]))
}
cat("count rel err > 1.4e-11:", sum(pmax(Z$dF, Z$dS, Z$tF, Z$tS) > 1.4e-11), "\n")

cat("\n== xbeta tape gradients against 512-bit central differences\n")
grows <- list()
h <- 1e-30
for (mu in c(0.02, 0.35, 0.9)) for (phi in c(0.5, 300, 1e4, 1e5))
  for (kap in c(0.01, 0.2)) {
    eta <- qlogis(mu); lphi <- log(phi); lkap <- log(kap)
    q <- c(0, 1e-12, 0.1, plogis(eta), 0.9, 1 - 1e-12)
    n <- length(q)
    th0 <- c(eta, lphi, lkap)
    tp <- RTMB::MakeTape(function(th) {
      d2 <- list(mu = (1 / (1 + exp(-th[1]))) + numeric(n), phi = exp(th[2]) + numeric(n),
                 kappa = exp(th[3]) + numeric(n), .eta_mu = th[1] + numeric(n))
      r <- fx$cdf_log(q, d2, list())
      c(r$lF, r$lS)
    }, th0)
    J <- tp$jacobian(th0)
    for (i in seq_len(n)) for (j in 1:3) {
      e <- c(0, 0, 0); e[j] <- 1
      up <- ref_xbeta_tails(q[i], m(eta) + h * e[1], m(lphi) + h * e[2], m(lkap) + h * e[3])
      dn <- ref_xbeta_tails(q[i], m(eta) - h * e[1], m(lphi) - h * e[2], m(lkap) - h * e[3])
      gF <- as.numeric((up$lF - dn$lF) / (2 * h))
      gS <- as.numeric((up$lS - dn$lS) / (2 * h))
      grows[[length(grows) + 1L]] <- data.frame(
        mu = mu, phi = phi, kap = kap, q = q[i], par = j,
        gF = gF, gS = gS, tF = J[i, j], tS = J[n + i, j],
        eF = abs(J[i, j] - gF) / max(1, abs(gF)),
        eS = abs(J[n + i, j] - gS) / max(1, abs(gS)),
        fin = all(is.finite(c(J[i, j], J[n + i, j]))))
    }
  }
G <- do.call(rbind, grows)
cat("gradients", nrow(G), " non-finite", sum(!G$fin), "\n")
for (col in c("eF", "eS")) {
  i <- which.max(G[[col]])
  cat(sprintf("max %s %.3g at mu %g phi %g kap %g q %.17g par %d (ref %.8g tape %.8g)\n",
              col, G[[col]][i], G$mu[i], G$phi[i], G$kap[i], G$q[i], G$par[i],
              if (col == "eF") G$gF[i] else G$gS[i],
              if (col == "eF") G$tF[i] else G$tS[i]))
}
print(aggregate(cbind(eF, eS) ~ phi, G, max))
saveRDS(G, "dev/reviews/parity4-rv-out/cdf-xbeta-grad.rds")

cat("\n== continuity in q through log_ibeta_two's blend (z from 0.38 to 0.62)\n")
for (pr in list(c(0.5, 5, 0.01), c(0.5, 1e4, 0.01), c(0.1, 0.5, 0.2))) {
  kap <- pr[3]; d <- 1 + 2 * kap
  zz <- seq(0.38, 0.62, length.out = 241)
  q <- zz * d - kap
  dp <- list(mu = rep(pr[1], length(q)), phi = rep(pr[2], length(q)),
             kappa = rep(kap, length(q)))
  r <- fx$cdf_log(q, dp, list())
  ref <- stats::pbeta(zz, pr[1] * pr[2], (1 - pr[1]) * pr[2], log.p = TRUE)
  refS <- stats::pbeta(zz, pr[1] * pr[2], (1 - pr[1]) * pr[2], log.p = TRUE,
                       lower.tail = FALSE)
  cat(sprintf("mu %g phi %g kap %g: max rel F %.3g S %.3g\n", pr[1], pr[2], kap,
              max(relerr(r$lF, ref)), max(relerr(r$lS, refS))))
}

cat("\n== kappa at or near 0, q at 0 and 1\n")
for (kap in c(0, 1e-320, 1e-300)) {
  dp <- list(mu = rep(0.4, 3), phi = rep(3, 3), kappa = rep(kap, 3))
  r <- fx$cdf_log(c(0, 0.5, 1 - 2^-53), dp, list())
  cat("kappa", kap, "lF", format(r$lF), "lS", format(r$lS), "\n")
}
cat("DONE\n")

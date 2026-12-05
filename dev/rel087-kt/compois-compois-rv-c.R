# Reviewer probe C (lane compois): the new survivor blend. Consistency of
# lF and lS, monotonicity in q, smoothness in mu across the blend and the
# TMB switch, tape gradient against finite differences of the reference.
# RV_ARM=before runs the base build (0.86.0) for the compois() survivor.
arm <- Sys.getenv("RV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r26" else "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
cat("arm", arm, "lib:", dirname(find.package("frmtmb")), "frmtmb", format(packageVersion("frmtmb")), "\n")
lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }
mref_lS <- function(mu, s, q) {
  K <- ceiling(mu + 80 * sqrt(mu / s + 1) + 300); y <- 0:K
  lw <- s * (y * log(mu) - lgamma(y + 1)); lz <- lse(lw)
  vapply(q, function(k) lse(lw[y > k]) - lz, 0)
}
mref_lF <- function(mu, s, q) {
  K <- ceiling(mu + 80 * sqrt(mu / s + 1) + 300); y <- 0:K
  lw <- s * (y * log(mu) - lgamma(y + 1)); lz <- lse(lw)
  vapply(q, function(k) lse(lw[y <= k]) - lz, 0)
}
if (arm == "after") {
  cat("\n== full-support scan: consistency and monotonicity (mode form)\n")
  for (p in list(c(3, 2), c(100.5, 3), c(150, 0.3), c(700, 0.3), c(2000, 0.1), c(120, 50), c(0.5, 0.05))) {
    sd <- sqrt(p[1] / p[2] + 1)
    q <- 0:ceiling(p[1] + 12 * sd + 50)
    cd <- frmtmb:::com_poisson_cdf_log(q, p[1], p[2])
    rS <- mref_lS(p[1], p[2], q)
    ok <- is.finite(rS) & rS > -600
    cat(sprintf("mu %g s %g: max|F+S-1| %.2e, lF incr violations %d, lS decr violations %d, max|lS err|/max(1,|lS|) %.2e at q=%d (ref lS %.3g)\n",
      p[1], p[2], max(abs(exp(cd$lF) + exp(cd$lS) - 1)), sum(diff(cd$lF) < -1e-15),
      sum(diff(cd$lS) > 1e-15),
      max((abs(cd$lS - rS) / pmax(1, abs(rS)))[ok]),
      q[ok][which.max((abs(cd$lS - rS) / pmax(1, abs(rS)))[ok])],
      rS[ok][which.max((abs(cd$lS - rS) / pmax(1, abs(rS)))[ok])]))
  }
  cat("\n== worst log S error where the window does not cover (broad, Laplace region)\n")
  worst <- NULL
  for (mu in c(101, 150, 300, 700, 1500, 3000)) for (s in c(0.1, 0.2, 0.3, 0.5, 1, 2)) {
    if (!(mu * s > 200 && s < 2 * mu)) next
    sd <- sqrt(mu / s)
    q <- round(mu + seq(0.5, 5, by = 0.25) * sd)
    cd <- frmtmb:::com_poisson_cdf_log(q, mu, s)
    rS <- mref_lS(mu, s, q)
    e <- abs(cd$lS - rS)
    worst <- rbind(worst, data.frame(mu, s, sd = sd, q = q[which.max(e)], S = exp(rS[which.max(e)]), abs_err_lS = max(e)))
  }
  print(head(worst[order(-worst$abs_err_lS), ], 8), digits = 3)
  cat("\n== smoothness in mu at fixed q across the blends (mu 95..110, s 3, q 117)\n")
  mus <- seq(95, 110, by = 0.05)
  lS <- vapply(mus, function(m) frmtmb:::com_poisson_cdf_log(117, m, 3)$lS, 0)
  rS <- vapply(mus, function(m) mref_lS(m, 3, 117), 0)
  d1 <- diff(lS - rS)
  cat(sprintf("max |lS - ref| %.2e; max step of the error between grid points %.2e at mu %.2f\n",
    max(abs(lS - rS)), max(abs(d1)), mus[which.max(abs(d1))]))
  cat("near mu = 100: error at 99.95, 100, 100.05:", format(lS[mus %in% c(99.95, 100, 100.05)] - rS[mus %in% c(99.95, 100, 100.05)], digits = 3), "\n")
  cat("\n== broad case: lS(mu) across the v/w blend, mu 600..800, s 0.3, q 845\n")
  mus <- seq(600, 800, by = 1)
  lS <- vapply(mus, function(m) frmtmb:::com_poisson_cdf_log(845, m, 0.3)$lS, 0)
  rS <- vapply(mus, function(m) mref_lS(m, 0.3, 845), 0)
  e <- lS - rS
  cat(sprintf("max |err| %.2e at mu %g; max |second diff of err| %.2e; max |second diff of ref| %.2e\n",
    max(abs(e)), mus[which.max(abs(e))], max(abs(diff(e, differences = 2))), max(abs(diff(rS, differences = 2)))))
  cat("\n== tape gradient of lS in (log mu, log shape) vs reference finite differences\n")
  for (p in list(c(100.5, 3, 117), c(700, 0.3, 845), c(20, 3, 26), c(3, 0.3, 12), c(150, 10, 151))) {
    g <- RTMB::MakeTape(function(th) frmtmb:::com_poisson_cdf_log(p[3], exp(th[1]), exp(th[2]))$lS,
                        c(log(p[1]), log(p[2])))
    th <- c(log(p[1]), log(p[2]))
    J <- g$jacobian(th)
    h <- 1e-5
    fd <- c((mref_lS(exp(th[1] + h), p[2], p[3]) - mref_lS(exp(th[1] - h), p[2], p[3])) / (2 * h),
            (mref_lS(p[1], exp(th[2] + h), p[3]) - mref_lS(p[1], exp(th[2] - h), p[3])) / (2 * h))
    cat(sprintf("mu %g s %g q %g: tape %s ref fd %s rel %s\n", p[1], p[2], p[3],
      paste(format(J, digits = 8), collapse = " "), paste(format(fd, digits = 8), collapse = " "),
      paste(format(abs(J / fd - 1), digits = 2), collapse = " ")))
  }
}
cat("\n== compois() (mean form) survivor at mean 100, nu 3 and mean 700, nu 0.3 (this arm)\n")
cref_lp <- function(mu, nu) {
  K <- ceiling(mu + 80 * sqrt(mu / nu + 1) + 300); y <- 0:K; lg <- nu * lgamma(y + 1)
  mean_at <- function(ll) { lw <- y * ll - lg; sum(y * exp(lw - lse(lw))) }
  ll <- uniroot(function(l) mean_at(l) - mu, nu * log(mu) + c(-40, 40), tol = 1e-15)$root
  lw <- y * ll - lg; list(y = y, lp = lw - lse(lw))
}
for (p in list(c(100, 3), c(700, 0.3), c(150, 3))) {
  r <- cref_lp(p[1], p[2])
  sd <- sqrt(p[1] / p[2])
  q <- round(p[1] + c(1, 2, 2.5, 3, 3.5, 4, 6) * sd)
  cd <- frmtmb:::compois_cdf_log(q, p[1], p[2])
  rS <- vapply(q, function(k) lse(r$lp[r$y > k]), 0)
  rF <- vapply(q, function(k) lse(r$lp[r$y <= k]), 0)
  cat(sprintf("mean %g nu %g: q %s\n  lS err %s\n  lF err %s\n", p[1], p[2], paste(q, collapse = " "),
    paste(format(cd$lS - rS, digits = 3), collapse = " "), paste(format(cd$lF - rF, digits = 3), collapse = " ")))
}
cat("DONE\n")

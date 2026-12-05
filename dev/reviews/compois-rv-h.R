# Reviewer probe H (lane compois, fix round 1): the median blend u, the
# compois remainder, window dependence on other rows, and cost.
arm <- Sys.getenv("RV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-compois-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "lib:", dirname(find.package("frmtmb")), "\n")
lse <- function(v) { v <- v[is.finite(v)]; m <- max(v); m + log(sum(exp(v - m))) }
mtab <- function(mu, s) {
  K <- ceiling(mu + 80 * sqrt(mu / s + 1) + 300); y <- 0:K
  lw <- s * (y * log(mu) - lgamma(y + 1)); lp <- lw - lse(lw)
  list(y = y, lp = lp)
}
rF <- function(mu, s, q) { r <- mtab(mu, s); lse(r$lp[r$y <= q]) }
rS <- function(mu, s, q) { r <- mtab(mu, s); lse(r$lp[r$y > q]) }
if (arm == "after") {
  cat("\n== tape gradient of lF and lS in log mu across the median blend (q fixed, mu swept)\n")
  for (p in list(c(20, 3, 20), c(150, 3, 150), c(3000, 0.05, 3000), c(20000, 0.012, 20000))) {
    s <- p[2]; q <- p[3]
    sd <- sqrt(p[1] / s)
    mus <- p[1] + seq(-0.6, 0.6, length.out = 25) * sd
    tp <- function(which) RTMB::MakeTape(function(th) frmtmb:::com_poisson_cdf_log(q, exp(th[1]), s)[[which]], log(p[1]))
    gF <- tp("lF"); gS <- tp("lS")
    out <- t(vapply(mus, function(m) {
      th <- log(m); h <- 1e-5
      c(F = exp(rF(m, s, q)),
        dF = gF$jacobian(th), dS = gS$jacobian(th),
        rdF = (rF(exp(th + h), s, q) - rF(exp(th - h), s, q)) / (2 * h),
        rdS = (rS(exp(th + h), s, q) - rS(exp(th - h), s, q)) / (2 * h),
        eF = gF(th) - rF(m, s, q), eS = gS(th) - rS(m, s, q))
    }, numeric(7)))
    relF <- abs(out[, "dF"] / out[, "rdF"] - 1); relS <- abs(out[, "dS"] / out[, "rdS"] - 1)
    cat(sprintf("mu %g s %g q %g: F from %.3f to %.3f; max rel grad err lF %.2e lS %.2e; max |value err| lF %.2e lS %.2e\n",
      p[1], s, q, min(out[, "F"]), max(out[, "F"]), max(relF), max(relS),
      max(abs(out[, "eF"])), max(abs(out[, "eS"]))))
    inb <- out[, "F"] > 0.35 & out[, "F"] < 0.65
    cat(sprintf("   inside the blend (%d pts): max rel grad err lF %.2e lS %.2e\n", sum(inb),
      if (any(inb)) max(relF[inb]) else NA, if (any(inb)) max(relS[inb]) else NA))
  }
  cat("\n== a row's value with and without a large q elsewhere in the call (window from max(q))\n")
  for (p in list(c(150, 0.3), c(20000, 0.012), c(3000, 0.05))) {
    sd <- sqrt(p[1] / p[2]); q0 <- round(p[1] + c(-1, 0, 1, 2.5) * sd)
    a <- frmtmb:::com_poisson_cdf_log(q0, p[1], p[2])
    b <- frmtmb:::com_poisson_cdf_log(c(q0, round(p[1] + 8 * sd)), p[1], p[2])
    cat(sprintf("mu %g s %g: max |dlF| %.2e max |dlS| %.2e\n", p[1], p[2],
      max(abs(a$lF - b$lF[1:4])), max(abs(a$lS - b$lS[1:4]))))
  }
}
cat("\n== compois remainder: against the exact sums of frmtmb's OWN mass function (TMB's rate)\n")
for (p in list(c(100, 3), c(150, 3), c(150, 10), c(700, 0.3))) {
  mu <- p[1]; nu <- p[2]
  llam <- RTMB::dcompois2(1, mu, nu, log = TRUE) - RTMB::dcompois2(0, mu, nu, log = TRUE)
  K <- ceiling(mu + 80 * sqrt(mu / nu + 1) + 300); y <- 0:K
  lw <- y * llam - nu * lgamma(y + 1); lp <- lw - lse(lw)
  # mean-exact reference (uniroot)
  mean_at <- function(ll) { l <- y * ll - nu * lgamma(y + 1); sum(y * exp(l - lse(l))) }
  ll2 <- uniroot(function(l) mean_at(l) - mu, nu * log(mu) + c(-40, 40), tol = 1e-15)$root
  lw2 <- y * ll2 - nu * lgamma(y + 1); lp2 <- lw2 - lse(lw2)
  sd <- sqrt(mu / nu); q <- round(mu + c(-3, -1, 0, 1, 2, 3, 4, 6) * sd)
  cd <- frmtmb:::compois_cdf_log(q, mu, nu)
  oS <- vapply(q, function(k) lse(lp[y > k]), 0); oF <- vapply(q, function(k) lse(lp[y <= k]), 0)
  eS <- vapply(q, function(k) lse(lp2[y > k]), 0)
  cat(sprintf("mean %g nu %g: vs own-rate sums: max |lS| %.2e |lF| %.2e | vs mean-exact: max |lS| %.2e | rate gap llam - exact %.2e, mean at TMB rate - mu %.2e\n",
    mu, nu, max(abs(cd$lS - oS)), max(abs(cd$lF - oF)), max(abs(cd$lS - eS)), llam - ll2, mean_at(llam) - mu))
}
cat("\n== cost: compois fit, counts near 3000, 10 percent right-censored\n")
for (n in c(500, 1500)) {
  set.seed(9)
  x <- rnorm(n); y <- rpois(n, exp(log(3000) + 0.05 * x)); cc <- rep(0L, n); cc[seq(1, n, 10)] <- 1L
  d <- data.frame(y, x, cc)
  gc(reset = TRUE)
  t0 <- proc.time()[["elapsed"]]
  f <- frm(y | cens(cc) ~ x, family = compois(), data = d)
  t1 <- proc.time()[["elapsed"]]
  g <- gc()
  cat(sprintf("n %d: %.1f s, R heap max %.0f MB, ll %.4f\n", n, t1 - t0, sum(g[, ncol(g) - 1]), as.numeric(logLik(f))))
}
cat("DONE\n")

# Review of lane compoisk: truncation adequacy of the derivative orders,
# the cmp_lw() switch at mode 1, non-integer q, and the cap.
# Lane build only (wt-compoisk-lib first).
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "\n")
cs <- frmtmb:::cmp_sums

# --- A. tighten tol: what the 2^-60 rule (with its fourth-moment factor)
# leaves out of each derivative order. Noise floor: 2^-100 vs 2^-120.
relerr <- function(a, b) {
  # a, b: cmp_sums() results at two tolerances, same rows
  sd1 <- sqrt(abs(b$der[[2]][, 1]))
  sd2 <- sqrt(abs(b$der[[2]][, 3]))
  out <- matrix(NA_real_, length(b$val), 5)
  out[, 1] <- abs(a$val - b$val) / pmax(abs(b$val), 1)
  for (k in 1:4) {
    e <- 0
    for (c in 0:k) {
      sc <- sd1^(k - c) * sd2^c
      if (k == 1) sc <- pmax(sc, abs(b$der[[1]][, c + 1]))
      e <- pmax(e, abs(a$der[[k]][, c + 1] - b$der[[k]][, c + 1]) / sc)
    }
    out[, k + 1] <- e
  }
  colnames(out) <- c("val", "o1", "o2", "o3", "o4")
  out
}
set.seed(4242)
nr <- 300
mu <- exp(runif(nr, log(1e-3), log(1e5)))
nu <- exp(runif(nr, log(1e-4), log(1e3)))
# targeted points: between the lane's grid, mean near whole numbers at
# large nu, mu 1e4 nu 1e-4, tiny mean, huge mean small nu
tg <- rbind(c(1e4, 1e-4), c(1e4, 3e-4), c(3e4, 1e-4), c(7 + 1e-12, 1000),
            c(7 - 1e-12, 1000), c(7.5, 1000), c(2, 500), c(1e-3, 1e-4),
            c(0.37, 7.3e-4), c(1e5, 2e-3), c(1, 1e-4), c(1 + 1e-9, 1e-4),
            c(1 - 1e-9, 1e-4), c(0.999, 3), c(1e6, 0.05), c(50, 0.02),
            c(2.5e3, 1e-3), c(1e8, 1), c(1e9 * 0.99, 1), c(120, 1e3))
mu <- c(mu, tg[, 1]); nu <- c(nu, tg[, 2])
# keep the runs bounded: sd = sqrt(mode / nu) under 1e5
sdv <- sqrt(pmax(mu, 1) / nu)
keep <- sdv < 5e4
mu <- mu[keep]; nu <- nu[keep]
n <- length(mu)
cat("A: points", n, "\n")
llam <- nu * log(mu)
z <- numeric(n)
runA <- function(lo, hi, kind, lab) {
  t0 <- proc.time()[[3]]
  r60 <- cs(llam, nu, lo, hi, kind, 4L, tol = 2^-60)
  r100 <- cs(llam, nu, lo, hi, kind, 4L, tol = 2^-100)
  r120 <- cs(llam, nu, lo, hi, kind, 4L, tol = 2^-120)
  e60 <- relerr(r60, r120)
  e100 <- relerr(r100, r120)
  fin <- is.finite(rowSums(e60))
  cat(sprintf("%-22s n %d finite %d  (%.0f s)\n", lab, n, sum(fin),
              proc.time()[[3]] - t0))
  cat("  max rel diff 2^-60 vs 2^-120: ",
      paste(sprintf("%s %.2e", colnames(e60), apply(e60[fin, ], 2, max)),
            collapse = ", "), "\n")
  cat("  noise 2^-100 vs 2^-120:       ",
      paste(sprintf("%s %.2e", colnames(e100), apply(e100[fin, ], 2, max)),
            collapse = ", "), "\n")
  for (k in 2:5) {
    w <- which.max(ifelse(fin, e60[, k], -1))
    cat(sprintf("  worst %s: mu %.6g nu %.6g lo %g hi %g err %.2e (noise %.2e)\n",
                colnames(e60)[k], mu[w], nu[w], lo[w], hi[w], e60[w, k],
                e100[w, k]))
  }
  invisible(list(e60 = e60, e100 = e100))
}
md <- floor(mu)
sd <- sqrt(pmax(mu, 1) / nu)
resA <- list()
resA$logz <- runA(z, z - 1, z + 1, "log Z (kind 1)")
for (k in c(0, 3, 8, 30)) {
  yy <- round(md + k * sd)
  resA[[paste0("lpmf", k)]] <- runA(yy, yy, z, sprintf("lpmf y=mode+%dsd", k))
}
for (k in c(-3, 3, 8)) {
  qq <- pmax(round(md + k * sd), 0)
  resA[[paste0("lS", k)]] <- runA(qq + 1, z - 1, z, sprintf("lS q=mode%+dsd", k))
  resA[[paste0("lF", k)]] <- runA(z, qq, z, sprintf("lF q=mode%+dsd", k))
}
saveRDS(list(mu = mu, nu = nu, resA = resA),
        "C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews/compoisk-rv-out/rv1-A.rds")

# --- B. cmp_lw() switch at mode 1: value and derivatives either side.
cat("\nB: the switch at mode 1 (mode form, llam = nu log(mu))\n")
for (nv in c(1e-4, 1e-2, 0.3, 1, 30, 1000)) {
  d <- c(-64, -8, -2, -1, 1, 2, 8, 64) * .Machine$double.eps
  m <- 1 + d
  r <- cs(nv * log(m), rep(nv, length(m)), numeric(length(m)),
          rep(-1, length(m)), rep(1, length(m)), 4L)
  # one-sided slopes on each side and the jump across, per quantity;
  # jump in ulps of the value
  f <- cbind(val = r$val, d1 = r$der[[1]][, 1], d2 = r$der[[2]][, 1],
             d2c = r$der[[2]][, 2], d3 = r$der[[3]][, 1], d4 = r$der[[4]][, 1])
  jump <- f[5, ] - f[4, ]          # across, step 2 eps
  left <- f[4, ] - f[3, ]          # step 1 eps below
  right <- f[6, ] - f[5, ]         # step 1 eps above
  sc <- pmax(abs(f[4, ]), 1e-300)
  cat(sprintf("nu %-7g", nv), paste(sprintf("%s jump %.1e (L %.1e R %.1e) rel",
      colnames(f), jump / sc, left / sc, right / sc), collapse = "; "), "\n")
  # y at 0 and 3: lpmf either side
  r0 <- cs(nv * log(m), rep(nv, length(m)), rep(3, length(m)),
           rep(3, length(m)), numeric(length(m)), 2L)
  cat(sprintf("   lpmf(3) at 1-eps %.17g 1+eps %.17g diff %.2e; grad1 %.3e vs %.3e\n",
              r0$val[4], r0$val[5], r0$val[5] - r0$val[4], r0$der[[1]][4, 1],
              r0$der[[1]][5, 1]))
}
# the mean form: where the solved mode crosses 1, the lpmf of compois
cat("\nB2: compois lpmf and its tape gradient across solved mode 1\n")
fam <- compois()
for (nv in c(1e-4, 0.05, 2, 50)) {
  # find mean with solved mode 1: mode = exp(llam / nu) = 1 at llam = 0
  mean1 <- exp(frmtmb:::cmp_sums(0, nv, 0, -1, 1, 1L)$der[[1]][1, 1])
  ms <- mean1 * (1 + c(-1e-9, -1e-12, 1e-12, 1e-9))
  ll <- frmtmb:::cmp_solve(log(ms), rep(nv, 4))
  lp <- vapply(ms, function(m) fam$lpdf(2, list(mu = m, nu = nv), list()), 0)
  tp <- function(m) {
    f <- function(v) fam$lpdf(c(0, 2, 5), list(mu = exp(v[1]), nu = exp(v[2])),
                              list())
    t <- RTMB::MakeTape(function(v) sum(f(v)), c(log(m), log(nv)))
    c(t$jacobian(c(log(m), log(nv))))
  }
  g <- t(vapply(ms, tp, numeric(2)))
  cat(sprintf("nu %g mean at mode 1 %.10g llam %s\n  lpmf(2) %s\n  grad %s\n",
              nv, mean1, paste(sprintf("%.3e", ll), collapse = " "),
              paste(sprintf("%.15g", lp), collapse = " "),
              paste(apply(g, 1, function(v) sprintf("(%.12g, %.12g)", v[1], v[2])),
                    collapse = " ")))
}

# --- C. non-integer q in the CDF (base vs lane), and negative y.
cat("\nC: fractional q and negative y\n")
print(frmtmb:::com_poisson_cdf_log(c(2, 2.5, 3), 3, 2))
print(frmtmb:::compois_cdf_log(c(2, 2.5, 3), 3, 2))
cat("lpdf at y = 2.5:", brmsfamily("com_poisson")$lpdf(2.5, list(mu = 3, shape = 2), list()), "\n")
cat("lpdf at y = -1:", tryCatch(brmsfamily("com_poisson")$lpdf(-1, list(mu = 3, shape = 2), list()), error = function(e) conditionMessage(e)), "\n")

# --- D. the cap and mode limit: where NaN starts, and the time just under.
cat("\nD: cap\n")
for (p in list(c(1e4, 1e-6), c(1e3, 1e-7), c(1e3, 2e-8), c(1e6, 1e-6),
               c(1e9, 1), c(1.01e9, 1), c(1, 1e-7), c(1, 1e-9))) {
  t0 <- proc.time()[[3]]
  r <- cs(p[2] * log(p[1]), p[2], 5, 5, 0, 1L)
  cat(sprintf("mu %g nu %g: lpmf %s grad %s  (%.1f s)\n", p[1], p[2],
              format(r$val), format(r$der[[1]][1, 1]),
              proc.time()[[3]] - t0))
}
cat("RV1 DONE\n")

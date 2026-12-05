# Review of lane ordbeta, probe A: R-side density, CDF, mean, variance,
# draws at boundaries, against brms 2.24.0's dordbeta()/pordbeta()/
# rordbeta() and a 200-bit Rmpfr reference.
# Output: dev/reviews/ordbeta-rv-out/a.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(Rmpfr)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), find.package("brms"), "\n")
P <- 200
pl <- function(x) 1 / (1 + exp(-x))
ref <- function(y, mu, phi, xi, kap, lq = NULL, lp = NULL) {
  # exact log density from mu (or from log mu / log(1 - mu) when given)
  if (is.null(lp)) {
    mu <- mpfr(mu, P); q <- 1 - mu
  } else {
    mu <- exp(mpfr(lp, P)); q <- exp(mpfr(lq, P))
  }
  m <- log(mu) - log(q)
  a <- mpfr(xi, P) - m
  b <- a + mpfr(kap, P)
  if (y == 0) return(asNumeric(log(pl(a))))
  if (y == 1) return(asNumeric(log(pl(-b))))
  ph <- mpfr(phi, P); yy <- mpfr(y, P)
  A <- mu * ph; B <- q * ph
  lb <- lgamma(ph) - lgamma(A) - lgamma(B) + (A - 1) * log(yy) +
    (B - 1) * log(1 - yy)
  asNumeric(log(pl(b) * pl(-a) * (-expm1(-mpfr(kap, P)))) + lb)
}
relerr <- function(x, r) ifelse(is.finite(x) & is.finite(r),
                               abs(x - r) / pmax(abs(r), 1),
                               ifelse(x == r, 0, Inf))
ulp1 <- 1 - .Machine$double.eps / 2
cases <- expand.grid(
  y = c(0, 1, ulp1, .Machine$double.xmin, 5e-324, 1e-300, 0.5),
  mu = c(1e-300, 1e-12, 0.3, 1 - 1e-12, ulp1),
  phi = c(1e-8, 5, 1e8),
  xi = c(-800, -40, -1, 40),
  kap = c(1e-300, 1e-10, 2, 60),
  stringsAsFactors = FALSE)
fam <- ordbeta()
dp <- list(mu = cases$mu, phi = cases$phi, xi = cases$xi, kappa = cases$kap)
ours <- fam$lpdf(cases$y, dp, list())
br <- brms::dordbeta(cases$y, cases$mu, cases$phi, cases$xi, cases$kap,
                     log = TRUE)
ex <- mapply(ref, cases$y, cases$mu, cases$phi, cases$xi, cases$kap)
eo <- relerr(ours, ex); eb <- relerr(br, ex)
cat("R-side grid:", nrow(cases), "cases\n")
cat("  frmtmb NaN:", sum(is.nan(ours)), " brms NaN:", sum(is.nan(br)),
    " ref NaN:", sum(is.nan(ex)), "\n")
cat("  frmtmb err > 1e-12:", sum(eo > 1e-12, na.rm = TRUE),
    " brms err > 1e-12:", sum(eb > 1e-12, na.rm = TRUE), "\n")
cat("  frmtmb worse than brms by > 1e-12:", sum(eo > eb + 1e-12, na.rm = TRUE), "\n")
w <- which(eo > 1e-12 | is.nan(eo))
if (length(w)) {
  print(head(cbind(cases[w, ], ours = ours[w], brms = br[w], exact = ex[w],
                   err = eo[w]), 40), digits = 6)
}
# pattern of frmtmb's large errors
if (length(w)) print(table(y = cases$y[w], mu = signif(cases$mu[w], 3)))

cat("\n-- tape path: lpdf with .eta_mu (probit, cloglog) --\n")
for (lk in c("probit", "cloglog", "logit", "probit_approx")) {
  f <- ordbeta(lk)
  eta <- c(-40, -10, -3, 0, 3, 5, 8.5, 10, 20, 37, 38.5)
  if (lk == "cloglog") eta <- c(-700, -40, -10, -1, 0, 1, 3, 3.7, 5, 6.5)
  g <- expand.grid(eta = eta, y = c(0, 1, 0.5, ulp1, 1e-300),
                   xi = c(-2, 30))
  d2 <- list(mu = f$linkinv(g$eta), .eta_mu = g$eta, phi = 4, xi = g$xi,
             kappa = 3)
  o <- tryCatch(f$lpdf(g$y, d2, list()), error = function(e) {
    cat("  ", lk, "error:", conditionMessage(e), "\n"); NULL })
  if (is.null(o)) next
  lpq <- switch(lk,
    probit = list(lp = pnorm(g$eta, log.p = TRUE),
                  lq = pnorm(-g$eta, log.p = TRUE)),
    cloglog = list(lp = log(-expm1(-exp(g$eta))), lq = -exp(g$eta)),
    logit = list(lp = plogis(g$eta, log.p = TRUE),
                 lq = plogis(-g$eta, log.p = TRUE)),
    probit_approx = NULL)
  if (is.null(lpq)) {
    cat("  ", lk, ": finite", sum(is.finite(o)), "of", length(o),
        "; NaN", sum(is.nan(o)), "\n")
    next
  }
  ex2 <- mapply(function(y, xi, lp, lq) ref(y, NA, 4, xi, 3, lq = lq, lp = lp),
                g$y, g$xi, lpq$lp, lpq$lq)
  e2 <- relerr(o, ex2)
  cat(sprintf("  %-8s n=%d  max err (both finite) %.3g; frmtmb nonfinite where exact finite: %d; NaN %d\n",
              lk, length(o), max(e2[is.finite(o) & is.finite(ex2)]),
              sum(!is.finite(o) & is.finite(ex2)), sum(is.nan(o))))
  bad <- which(e2 > 1e-12)
  if (length(bad)) print(cbind(g[bad, ], ours = o[bad], exact = ex2[bad]),
                         digits = 8)
}

cat("\n-- CDF limits --\n")
d1 <- list(mu = 0.4, phi = 3, xi = -1, kappa = 2)
m <- qlogis(0.4); p0 <- plogis(-1 - m); p1 <- 1 - plogis(1 - m)
qs <- c(-1e-300, 0, 5e-324, 1e-300, 0.5, ulp1, 1, 1 + 1e-15)
cf <- fam$cdf(qs, lapply(d1, rep, length(qs)), list())
cb <- brms::pordbeta(qs, 0.4, 3, -1, 2)
print(data.frame(q = qs, frmtmb = cf, brms = cb, diff = cf - cb), digits = 17)
cat("P0 =", format(p0, digits = 17), " 1 - P1 =", format(1 - p1, digits = 17), "\n")
cat("F(0) - F(0-) =", cf[2] - cf[1], " vs P0; F(1) - F(1-ulp) =", cf[7] - cf[6],
    " vs P1", p1, "\n")
# CDF on extremes
g <- expand.grid(q = c(-0.1, 0, 0.2, 0.8, 1), mu = c(1e-300, 0.3, ulp1, 1),
                 phi = c(1e-8, 1e8), xi = c(-40, 0, 40), kap = c(1e-300, 3))
cf <- fam$cdf(g$q, list(mu = g$mu, phi = g$phi, xi = g$xi, kappa = g$kap),
              list())
cb <- brms::pordbeta(g$q, g$mu, g$phi, g$xi, g$kap)
cat("CDF grid", nrow(g), ": NaN frmtmb", sum(is.nan(cf)), " NaN brms", sum(is.nan(cb)),
    "; outside [0,1]:", sum(cf < 0 | cf > 1, na.rm = TRUE),
    "; max |diff| where both finite", max(abs(cf - cb), na.rm = TRUE), "\n")
w <- which(is.nan(cf) | abs(cf - cb) > 1e-12)
if (length(w)) print(cbind(g[w, ], frmtmb = cf[w], brms = cb[w]), digits = 8)
# monotone in q
qq <- c(-1, 0, seq(1e-6, 1 - 1e-6, length.out = 200), 1)
for (mu in c(0.01, 0.5, 0.99)) {
  cq <- fam$cdf(qq, list(mu = rep(mu, length(qq)), phi = rep(2, length(qq)),
                          xi = rep(-1, length(qq)), kappa = rep(2, length(qq))),
                list())
  cat("monotone at mu", mu, ":", all(diff(cq) >= 0), "\n")
}

cat("\n-- mean and variance vs Rmpfr --\n")
g <- expand.grid(mu = c(1e-300, 1e-12, 0.3, 1 - 1e-12, ulp1, 1),
                 phi = c(1e-8, 5, 1e8), xi = c(-800, -40, -1, 40),
                 kap = c(1e-300, 1e-10, 2, 60))
dd <- list(mu = g$mu, phi = g$phi, xi = g$xi, kappa = g$kap)
mf <- fam$post$mean_fn(dd, list())
vf <- fam$post$var_fn(dd, list())
mr <- vr <- numeric(nrow(g))
for (i in seq_len(nrow(g))) {
  mu <- mpfr(g$mu[i], P); q <- 1 - mu
  mm <- if (g$mu[i] == 1) mpfr(Inf, P) else log(mu) - log(q)
  a <- mpfr(g$xi[i], P) - mm; b <- a + mpfr(g$kap[i], P)
  p1 <- pl(-b); pc <- pl(b) * pl(-a) * (-expm1(-mpfr(g$kap[i], P)))
  mr[i] <- asNumeric(pc * mu + p1)
  ey2 <- p1 + pc * (mu * q / (1 + mpfr(g$phi[i], P)) + mu^2)
  vr[i] <- asNumeric(ey2 - (pc * mu + p1)^2)
}
em <- abs(mf - mr) / pmax(abs(mr), 1e-300)
ev <- abs(vf - vr) / pmax(abs(vr), 1e-300)
cat("mean: NaN", sum(is.nan(mf)), " rel err > 1e-12:", sum(em > 1e-12, na.rm = TRUE),
    " max", max(em, na.rm = TRUE), "\n")
cat("var: NaN", sum(is.nan(vf)), " negative", sum(vf < 0, na.rm = TRUE),
    " rel err > 1e-6:", sum(ev > 1e-6, na.rm = TRUE), " max", max(ev, na.rm = TRUE), "\n")
w <- which(ev > 1e-6 | is.nan(vf) | vf < 0)
if (length(w)) print(head(cbind(g[w, ], var = vf[w], exact = vr[w], rel = ev[w]), 20),
                     digits = 6)
w <- which(em > 1e-12 | is.nan(mf))
if (length(w)) print(head(cbind(g[w, ], mean = mf[w], exact = mr[w]), 20), digits = 8)

cat("\n-- draws vs rordbeta, extremes --\n")
for (s in 1:5) {
  n <- 2000
  set.seed(1000 + s)
  mu <- plogis(rnorm(n, 0, 6)); phi <- exp(rnorm(n, 0, 3))
  xi <- rnorm(n, -1, 3); kap <- exp(rnorm(n, 0, 2))
  set.seed(s); a1 <- fam$sim(list(mu = mu, phi = phi, xi = xi, kappa = kap), list(), n)
  set.seed(s); a2 <- brms::rordbeta(n, mu, phi, xi, kap)
  cat("seed", s, ": identical", identical(a1, a2), " n differ",
      sum(a1 != a2 | is.na(a1) != is.na(a2), na.rm = TRUE), " NA", sum(is.na(a1)), "\n")
}
# draw shares vs probabilities
set.seed(77)
n <- 2e5
d1n <- list(mu = rep(0.4, n), phi = rep(3, n), xi = rep(-1, n), kappa = rep(2, n))
s1 <- fam$sim(d1n, list(), n)
cat("share 0", mean(s1 == 0), "P0", p0, " share 1", mean(s1 == 1), "P1", 1 - plogis(1 - m),
    " mean", mean(s1), "mean_fn", fam$post$mean_fn(d1, list()), "\n")
cat("DONE\n")

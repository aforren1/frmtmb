# Review of lane ordbeta's fix round, probe J: the variance by the law of
# total variance against 2400 bits (200 lose the difference E[Y^2] - m^2 below 1e-60) on the review's extreme grid and on an
# ordinary-range sample; the old E[Y^2] - m^2 form beside it; Pearson
# residuals and predict users.
# Output: dev/reviews/ordbeta-rv-out/j.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(Rmpfr)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
P <- 2400
pl <- function(x) 1 / (1 + exp(-x))
exact_var <- function(mu, phi, xi, kap) {
  mu <- mpfr(mu, P); q <- 1 - mu
  mm <- if (asNumeric(q) == 0) mpfr(Inf, P) else log(mu) - log(q)
  a <- mpfr(xi, P) - mm; b <- a + mpfr(kap, P)
  p1 <- pl(-b); pc <- pl(b) * pl(-a) * (-expm1(-mpfr(kap, P)))
  m1 <- pc * mu + p1
  ey2 <- p1 + pc * (mu * q / (1 + mpfr(phi, P)) + mu^2)
  asNumeric(ey2 - m1^2)
}
old_var <- function(dp) {
  m <- qlogis(dp$mu)
  p1 <- 1 - plogis(dp$xi + dp$kappa - m)
  pc <- plogis(dp$xi + dp$kappa - m) - plogis(dp$xi - m)
  m1 <- pc * dp$mu + p1
  p1 + pc * (dp$mu * (1 - dp$mu) / (1 + dp$phi) + dp$mu^2) - m1^2
}
fam <- ordbeta()
ulp1 <- 1 - .Machine$double.eps / 2
g <- expand.grid(mu = c(1e-300, 1e-12, 0.3, 1 - 1e-12, ulp1, 1),
                 phi = c(1e-8, 5, 1e8), xi = c(-800, -40, -1, 40),
                 kap = c(1e-300, 1e-10, 2, 60))
dd <- list(mu = g$mu, phi = g$phi, xi = g$xi, kappa = g$kap)
vf <- fam$post$var_fn(dd, list())
vr <- mapply(exact_var, g$mu, g$phi, g$xi, g$kap)
rel <- ifelse(vr == 0, ifelse(vf == 0, 0, Inf), abs(vf - vr) / abs(vr))
# where the exact variance is below the smallest normal, an absolute
# error of a subnormal ulp is all doubles can give
sub <- vr != 0 & abs(vr) < 2.2250738585072014e-308
cat("extreme grid:", nrow(g), "cases; NaN", sum(is.nan(vf)), "; negative", sum(vf < 0),
    "; exact 0:", sum(vr == 0), "; subnormal exact:", sum(sub), "\n")
cat("  rel err > 1e-12 (normal range):", sum(rel > 1e-12 & !sub, na.rm = TRUE),
    "; max (normal range):", signif(max(rel[!sub], na.rm = TRUE), 3), "\n")
w <- which(rel > 1e-12 & !sub)
if (length(w)) print(cbind(g[w, ], var = vf[w], exact = vr[w], rel = rel[w])[1:min(20, length(w)), ],
                     digits = 6)
ws <- which(sub)
if (length(ws)) cat("  subnormal-exact rows: max abs err", max(abs(vf[ws] - vr[ws])), "\n")

cat("\nordinary range, 5000 random cases (mu logit N(0, 2), phi exp N(1.5, 1), xi N(-1.5, 1.5), kappa exp N(1, 0.7)):\n")
set.seed(9)
n <- 5000
d2 <- list(mu = plogis(rnorm(n, 0, 2)), phi = exp(rnorm(n, 1.5, 1)),
           xi = rnorm(n, -1.5, 1.5), kappa = exp(rnorm(n, 1, 0.7)))
vn <- fam$post$var_fn(d2, list())
vo <- old_var(d2)
ve <- mapply(exact_var, d2$mu, d2$phi, d2$xi, d2$kappa)
en <- abs(vn - ve) / ve; eo <- abs(vo - ve) / ve
cat(sprintf("  new: max rel %.3g, median %.3g; old: max rel %.3g, median %.3g; new worse than old by >1e-15 on %d\n",
            max(en), median(en), max(eo), median(eo), sum(en > eo + 1e-15)))
for (lk in c("probit", "cloglog", "cauchit")) {
  f <- ordbeta(lk)
  eta <- rnorm(n, 0, 2)
  d3 <- list(mu = f$linkinv(eta), phi = d2$phi, xi = d2$xi, kappa = d2$kappa)
  v3 <- f$post$var_fn(d3, list())
  e3 <- mapply(exact_var, d3$mu, d3$phi, d3$xi, d3$kappa)
  r3 <- abs(v3 - e3) / e3
  cat(sprintf("  link %s: max rel %.3g\n", lk, max(r3[e3 > 0])))
}

cat("\nPearson residuals of a fit, against (y - mean) / sqrt(exact var):\n")
set.seed(4)
nn <- 400
x <- rnorm(nn); mu <- plogis(0.2 + 0.6 * x); m <- qlogis(mu); v <- runif(nn)
y <- ifelse(v < plogis(-1.5 - m), 0, ifelse(v >= plogis(1.5 - m), 1,
            rbeta(nn, mu * 6, (1 - mu) * 6)))
fit <- frm(bf(y ~ x, phi ~ x), family = ordbeta(), data = data.frame(y, x))
dp <- eval_dpars(fit)[[1L]]
mf <- fitted(fit)[, "Estimate"]
ve <- mapply(exact_var, dp$mu, dp$phi, dp$xi, dp$kappa)
rp <- residuals(fit, type = "pearson")
rp <- if (is.matrix(rp)) rp[, 1] else as.numeric(rp)
re <- (y - mf) / sqrt(ve)
cat("  max |pearson - exact| / max(|exact|, 1):", max(abs(rp - re) / pmax(abs(re), 1)), "\n")
pv <- tryCatch(predict(fit, summary = TRUE), error = function(e) NULL)
if (!is.null(pv)) cat("  predict() Est.Error^2 / exact var at the estimate (simulation-based, ~1 expected): median",
                      round(median(pv[, "Est.Error"]^2 / ve), 3), "\n")
cat("DONE\n")

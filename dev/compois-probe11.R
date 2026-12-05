# Lane compois: compois2(), the mean parameterization, against glmmTMB
# 1.1.15.2's compois() and a long-series reference: density, mean,
# variance, CDF and survivor over a grid, draws, and a fit with
# dispersion predictors.
#   Rscript dev/compois-probe11.R > dev/compois-out/probe11.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages(library(frmtmb))
cat("glmmTMB", format(packageVersion("glmmTMB")), "\n")
lse <- function(v) { mx <- max(v); mx + log(sum(exp(v - mx))) }
# the long-series reference: the log rate solved by uniroot() so that
# the mean of the weights lambda^y / (y!)^nu over 0..K is mu
ref2 <- function(mu, nu, K = 6000L) {
  y <- 0:K
  lg <- nu * lgamma(y + 1)
  mean_at <- function(ll) {
    lw <- y * ll - lg
    p <- exp(lw - lse(lw))
    sum(y * p)
  }
  ll <- uniroot(function(l) mean_at(l) - mu, nu * log(mu) + c(-30, 30),
                tol = 1e-14)$root
  lw <- y * ll - lg
  lp <- lw - lse(lw)
  list(lp = lp, mean = sum(y * exp(lp)),
       var = sum((y - mu)^2 * exp(lp)))
}
fam <- compois2()
grid <- expand.grid(mu = c(0.5, 2, 5, 20, 50, 150, 700), nu = c(0.3, 1, 3))
res <- list()
for (i in seq_len(nrow(grid))) {
  mu <- grid$mu[i]; nu <- grid$nu[i]
  r <- ref2(mu, nu)
  sd0 <- sqrt(r$var)
  q <- unique(pmax(0, round(c(0, 1, mu - 3 * sd0, mu, mu + 3 * sd0,
                              mu + 8 * sd0 + 5))))
  lp <- fam$lpdf(q, list(mu = mu, nu = nu), list())
  cd <- frmtmb:::compois2_cdf_log(q, mu, nu)
  rF <- vapply(q, function(k) lse(r$lp[seq_len(k + 1)]), 0)
  rS <- vapply(q, function(k) lse(r$lp[-seq_len(k + 1)]), 0)
  res[[i]] <- data.frame(
    nu = nu, mu = mu,
    lpdf = max(abs(lp - r$lp[q + 1])),
    mean_rel = r$mean / mu - 1,
    var_rel = fam$post$var_fn(list(mu = mu, nu = nu), list()) / r$var - 1,
    lF = max(abs(cd$lF - rF) / pmax(1, abs(rF))),
    lS = max(abs(cd$lS - rS) / pmax(1, abs(rS))))
}
tab <- do.call(rbind, res)
print(format(tab, digits = 3), row.names = FALSE)
cat(sprintf(paste0("max |lpdf - ref| %.3e; max |ref mean / mu - 1| %.3e; ",
                   "max |var / ref - 1| %.3e; lF %.3e; lS %.3e\n"),
            max(tab$lpdf), max(abs(tab$mean_rel)), max(abs(tab$var_rel)),
            max(tab$lF), max(tab$lS)))

cat("\n## draws: 1e5 each, seed 20261204\n")
set.seed(20261204)
for (p in list(c(3, 2), c(3, 0.3), c(20, 3), c(0.5, 0.3))) {
  r <- ref2(p[1], p[2])
  y <- fam$sim(list(mu = p[1], nu = p[2]), list(), 1e5)
  cat(sprintf("mu %g nu %g: draw mean %.4f (z %.2f) var %.4f ref %.4f\n",
              p[1], p[2], mean(y), (mean(y) - p[1]) / sqrt(r$var / 1e5),
              var(y), r$var))
}

cat("\n## a fit against glmmTMB: mu ~ x, nu ~ z (glmmTMB: dispformula ~ z)\n")
set.seed(11)
n <- 600
x <- rnorm(n); z <- rnorm(n)
mu <- exp(1 + 0.4 * x)
nu <- exp(0.5 - 0.6 * z)
y <- vapply(seq_len(n), function(i) {
  k <- 0:400
  sample(k, 1, prob = exp(RTMB::dcompois2(k, mu[i], nu[i], log = TRUE)))
}, 0)
d <- data.frame(x, z, y)
g <- glmmTMB::glmmTMB(y ~ x, dispformula = ~ z,
                      family = glmmTMB::compois(), data = d)
f <- frm(bf(y ~ x, nu ~ z), family = compois2(), data = d)
gc <- c(glmmTMB::fixef(g)$cond, -glmmTMB::fixef(g)$disp)
gs <- sqrt(c(diag(vcov(g)$cond), diag(vcov(g)$disp)))
fe <- fixef(f)
fe <- fe[c("Intercept", "x", "nu_Intercept", "nu_z"), ]
print(cbind(glmmTMB = gc, frmtmb = fe[, "Estimate"],
            z = (fe[, "Estimate"] - gc) / gs,
            se_ratio = fe[, "Est.Error"] / gs))
cat(sprintf("logLik: glmmTMB %.8f frmtmb %.8f, difference %.2e\n",
            as.numeric(logLik(g)), as.numeric(logLik(f)),
            as.numeric(logLik(f)) - as.numeric(logLik(g))))
cat("fitted() equals mu:",
    isTRUE(all.equal(as.numeric(fitted(f)[, 1]),
                     as.numeric(exp(fe[1, 1] + fe[2, 1] * x)))), "\n")
cat("\n## right-censored and truncated rows against the reference\n")
r <- ref2(3, 2)
av <- list(cens = 1, cens_y2 = 3)
cat(sprintf("cens right at 4: frmtmb %.12f ref %.12f\n",
            frmtmb::row_lpdf(fam, 4, 4, list(mu = 3, nu = 2), av, NULL,
                             exact = TRUE),
            lse(r$lp[-(1:5)])))
cat(sprintf("trunc [2, 6] at y 3: frmtmb %.12f ref %.12f\n",
            frmtmb::row_lpdf(fam, 3, 3, list(mu = 3, nu = 2),
                             list(trunc_lb = 2, trunc_ub = 6), NULL,
                             exact = TRUE),
            r$lp[4] - lse(r$lp[3:7])))
cat("\nDONE probe11\n")

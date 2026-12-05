# Lane compois: brms 2.24.0's new tests.com_poisson.R and the
# tests.log_lik.R line 302 block, answered by frmtmb through the bin-2P
# adapter (dev/brmsport-bin2-adapters.R, which frmtmb's row_lpdf() backs),
# against brms 2.24.0 and brms's own independent reference.
#
#   COMPOIS_ARM=after Rscript dev/compois-probe6.R > dev/compois-out/probe6-after.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages({library(brms); library(frmtmb)})
`%||%` <- function(a, b) if (is.null(a)) b else a
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/brmsport-bin2-adapters.R")
fam <- frmtmb::compois()
dn <- fam$dpars[2]

# brms 2.24.0's tests.com_poisson.R reference, verbatim
cmp_reference <- function(mu, shape, K = 2000L) {
  y <- 0:K
  lw <- shape * (y * log(mu) - lgamma(y + 1))
  w <- exp(lw - max(lw))
  p <- w / sum(w)
  logZ <- max(lw) + log(sum(w))
  mean <- sum(y * p)
  list(y = y, p = p, cdf = cumsum(p), mean = mean, logZ = logZ, lw = lw)
}

cat("\n## block 'log_lik applies censoring, truncation, and weights'\n")
ref <- cmp_reference(0.8, 2)
worst_f <- worst_b <- 0
for (bounds in list(c(-Inf, Inf), c(0, Inf), c(-Inf, 5), c(0, 5),
                    c(0.2, 5))) {
  for (cens in c(0, -1, 1, 2)) {
    prep <- structure(list(
      family = brms::brmsfamily("com_poisson"),
      dpars = setNames(list(c(0.8, 0.8), 2), c("mu", "shape")),
      data = list(Y = 1, cens = cens, rcens = 3, weights = 2.5)),
      class = "brmsprep")
    if (is.finite(bounds[1])) prep$data$lb <- bounds[1]
    if (is.finite(bounds[2])) prep$data$ub <- bounds[2]
    mass <- switch(as.character(cens),
      "0" = ref$p[2], "-1" = sum(ref$p[ref$y <= 1]),
      "1" = sum(ref$p[ref$y > 1]),
      "2" = sum(ref$p[ref$y > 1 & ref$y <= 3]))
    norm <- sum(ref$p[ref$y >= ceiling(bounds[1]) & ref$y <= bounds[2]])
    want <- 2.5 * (log(mass) - log(norm))
    got <- tryCatch(brms_adapt_log_lik("com_poisson", 1, prep),
                    error = function(e) conditionMessage(e))
    bl <- brms:::log_lik_com_poisson(1, prep)
    if (is.character(got)) {
      cat("bounds", bounds, "cens", cens, ": frmtmb ERROR", got, "\n")
      next
    }
    worst_f <- max(worst_f, abs(got / want - 1))
    worst_b <- max(worst_b, abs(bl / want - 1))
    if (abs(got[1] / want - 1) > 1e-10) {
      cat(sprintf("bounds %s cens %d: frmtmb %.12f want %.12f\n",
                  paste(bounds, collapse = ","), cens, got[1], want))
    }
  }
}
cat(sprintf("max relative error: frmtmb %.3e, brms 2.24.0 %.3e\n",
            worst_f, worst_b))

cat("\n## the far tail and trunc(lb = 6, ub = 8) at mu 2, shape 30\n")
y <- 6:100
lw <- 30 * (y * log(2) - lgamma(y + 1))
tail_ref <- max(lw) + log(sum(exp(lw - max(lw)))) - cmp_reference(2, 30)$logZ
cat(sprintf("log S(5): ref %.10f frmtmb %.10f brms %.10f\n", tail_ref,
            frmtmb:::compois_cdf_log(5, 2, 30)$lS,
            brms:::pcom_poisson(5, 2, 30, FALSE, TRUE)))
prep <- structure(list(family = brms::brmsfamily("com_poisson"),
  dpars = list(mu = 2, shape = 30), data = list(Y = 6, lb = 6, ub = 8)),
  class = "brmsprep")
lp <- 30 * ((6:8) * log(2) - lgamma(7:9))
expected <- lp[1] - (max(lp) + log(sum(exp(lp - max(lp)))))
cat(sprintf("trunc log_lik: ref %.10f frmtmb %.10f brms %.10f\n", expected,
            brms_adapt_log_lik("com_poisson", 1, prep),
            brms:::log_lik_com_poisson(1, prep)))

cat("\n## normalization, mean and CDF at brms's cases\n")
cases <- rbind(
  data.frame(mu = c(0.05, 0.5, 1.5, 2, 2.5, 10, 1000, 1000),
             nu = c(0.05, 0.2, 1, 30, 100, 0.6, 0.6, 5)),
  data.frame(mu = c(100, 500, 500) * rep(c(1 - 1e-8, 1, 1 + 1e-8),
                                         each = 3),
             nu = rep(c(2, 0.4, 10), 3)),
  data.frame(mu = 1, nu = 1e-4))
for (i in seq_len(nrow(cases))) {
  mu <- cases$mu[i]; nu <- cases$nu[i]
  r <- cmp_reference(mu, nu, K = if (nu < 0.001) 100000 else 20000)
  lz <- -fam$lpdf(0, setNames(list(mu, nu), c("mu", dn)), list())
  m <- fam$post$mean_fn(setNames(list(mu, nu), c("mu", dn)), list())
  x <- seq.int(max(0, floor(mu) - 2), floor(mu) + 5)
  cd <- frmtmb:::compois_cdf_log(x, mu, nu)
  pr <- log(r$cdf[x + 1])
  sr <- vapply(x, function(q) {
    v <- r$lw[r$y > q]; max(v) + log(sum(exp(v - max(v)))) - r$logZ
  }, 0)
  cat(sprintf(paste0("mu %-12.8g nu %-6g: dlogZ %9.2e  mean rel %9.2e  ",
                     "max dlogF %9.2e  max dlogS %9.2e\n"),
              mu, nu, lz - r$logZ, m / r$mean - 1, max(abs(cd$lF - pr)),
              max(abs(cd$lS - sr))))
}

cat("\n## tests.log_lik.R:302 (count block), 200 seeds\n")
worst <- 0
for (seed in 1:200) {
  set.seed(seed)
  ns <- 25; nobs <- 10
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(eta = matrix(rnorm(ns * nobs), ncol = nobs),
                     shape = rgamma(ns, 4))
  prep$data <- list(Y = rbinom(nobs, size = 20, prob = rbeta(nobs, 1, 1)))
  i <- sample(nobs, 1)
  prep$dpars$mu <- exp(prep$dpars$eta)
  prep$family <- brms::brmsfamily("com_poisson")
  want <- brms:::dcom_poisson(x = prep$data$Y[i], mu = prep$dpars$mu[, i],
                              shape = prep$dpars$shape, log = TRUE)
  got <- brms_adapt_log_lik("com_poisson", i, prep)
  worst <- max(worst, max(abs(got - want) / pmax(1, abs(want))))
}
cat(sprintf("max |frmtmb - brms:::dcom_poisson| / max(1, |.|): %.3e\n",
            worst))
cat("\nDONE probe6\n")

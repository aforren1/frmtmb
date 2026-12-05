# Reviewer of lane trunc: brms #1903 on a hand-built prep, no Stan.
# brms's log_lik_<family>() for one row y = 3 under trunc(lb = 2) and
# trunc(lb = 2, ub = 8), against the inclusive normalizer
# F(ub) - F(lb - 1) and the exclusive one F(ub) - F(lb); and frmtmb's
# row_lpdf() on the same row.
#   TRUNC_ARM=<b223|base|lane> Rscript dev/reviews/trunc-rv-1903.R
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
bns <- asNamespace("brms")
fam_of <- function(f) frmtmb:::as_frmtmb_family(f)
dw_cdf <- function(q, mu, k) ifelse(q < 0, 0, 1 - mu^((q + 1)^k))
bb_pmf <- function(j, n, mu, phi) {
  a <- mu * phi
  b <- (1 - mu) * phi
  exp(lchoose(n, j) + lbeta(j + a, n - j + b) - lbeta(a, b))
}
bb_cdf <- function(q, n, mu, phi) {
  vapply(q, function(qq) if (qq < 0) 0 else sum(bb_pmf(0:qq, n, mu, phi)), 0)
}
cs <- list(
  list("poisson", poisson(), list(mu = 2.5), NULL,
       function(y) stats::dpois(y, 2.5, log = TRUE),
       function(q) stats::ppois(q, 2.5)),
  list("negbinomial", negbinomial(), list(mu = 2.5, shape = 3), NULL,
       function(y) stats::dnbinom(y, size = 3, mu = 2.5, log = TRUE),
       function(q) stats::pnbinom(q, size = 3, mu = 2.5)),
  list("geometric", geometric(), list(mu = 2.5), NULL,
       function(y) stats::dnbinom(y, size = 1, mu = 2.5, log = TRUE),
       function(q) stats::pnbinom(q, size = 1, mu = 2.5)),
  list("binomial", binomial(), list(mu = 0.3), 10,
       function(y) stats::dbinom(y, 10, 0.3, log = TRUE),
       function(q) stats::pbinom(q, 10, 0.3)),
  list("beta_binomial", beta_binomial(), list(mu = 0.3, phi = 4), 10,
       function(y) log(bb_pmf(y, 10, 0.3, 4)),
       function(q) bb_cdf(q, 10, 0.3, 4)),
  list("discrete_weibull", discrete_weibull(), list(mu = 0.6, shape = 1.2),
       NULL,
       function(y) log(dw_cdf(y, 0.6, 1.2) - dw_cdf(y - 1, 0.6, 1.2)),
       function(q) dw_cdf(q, 0.6, 1.2))
)
y <- 3
for (k in cs) {
  for (ub in list(NULL, 8)) {
    Fub <- if (is.null(ub)) 1 else k[[6]](ub)
    inc <- k[[5]](y) - log(Fub - k[[6]](1))
    exc <- k[[5]](y) - log(Fub - k[[6]](2))
    dp <- lapply(k[[3]], function(v) matrix(v, 1, 1))
    dat <- list(Y = y, lb = 2, ub = ub, trials = k[[4]])
    dat <- dat[!vapply(dat, is.null, NA)]
    prep <- structure(list(dpars = dp, data = dat, ndraws = 1, nobs = 1,
                           family = brms::brmsfamily(k[[1]])),
                      class = "brmsprep")
    bl <- tryCatch(as.numeric(get(paste0("log_lik_", k[[1]]), bns)(1, prep)),
                   error = function(e) NA_real_)
    av <- c(list(trunc_lb = 2), if (!is.null(ub)) list(trunc_ub = ub),
            if (!is.null(k[[4]])) list(trials = k[[4]]))
    fv <- as.numeric(frmtmb:::row_lpdf(fam_of(k[[2]]), y, y, k[[3]], av, NULL))
    cat(sprintf(
      "%-17s ub %-4s | brms - inclusive %+.3e | brms - exclusive %+.3e | frmtmb - inclusive %+.3e\n",
      k[[1]], if (is.null(ub)) "none" else ub, bl - inc, bl - exc, fv - inc))
  }
}
cat("DONE trunc-rv-1903\n")

# Lane ppout (copy of ppout-parity.R that prints first values under
# PPOUT_SHOW=1): posterior_predict(output = ) of frmtmb draws against brms
# 2.24.0's posterior_predict.brmsprep() at the SAME parameters. Each
# case fits frmtmb, draws a short chain, and hands brms a prep built
# from frmtmb's own per-draw distributional parameters, so a difference
# is a difference in the output pipeline (CDF, density, quantile,
# truncation, tails), never in the estimates.
#
# Usage: Rscript dev/ppout-parity.R [arm] [case ...]
#   arm: after (lane library first, default) or before (base build).
# Seed: 20261203 for every case's data, 7 for the chain, 11 for the PIT.
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a)) a[1] else "after"
only <- if (length(a) > 1L) a[-1] else NULL
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.sample)
})
cat("lib: frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| frmtmb.sample",
    as.character(packageVersion("frmtmb.sample")),
    dirname(find.package("frmtmb.sample")), "| brms",
    as.character(packageVersion("brms")), dirname(find.package("brms")),
    "\n")
S <- frmtmb.sample:::`%||%`

n <- 40
mk <- function(f) {
  set.seed(20261203)
  d <- data.frame(x = runif(n, -1, 1))
  d$tr <- sample(5:12, n, TRUE)
  f(d)
}
cases <- list(
  gaussian = list(f = gaussian(), b = "gaussian", d = mk(function(d) {
    d$y <- rnorm(n, 1 + d$x, 1); d })),
  student = list(f = student(), b = "student", d = mk(function(d) {
    d$y <- 1 + d$x + rt(n, 5); d })),
  lognormal = list(f = lognormal(), b = "lognormal", d = mk(function(d) {
    d$y <- rlnorm(n, 0.5 + d$x, 0.6); d })),
  shifted_lognormal = list(f = shifted_lognormal(), b = "shifted_lognormal",
    d = mk(function(d) { d$y <- 0.3 + rlnorm(n, 0.5 + d$x, 0.6); d })),
  skew_normal = list(f = skew_normal(), b = "skew_normal", d = mk(function(d) {
    d$y <- 1 + d$x + abs(rnorm(n)) - rnorm(n, 0, 0.5); d })),
  exponential = list(f = exponential(), b = "exponential", d = mk(function(d) {
    d$y <- rexp(n, 1 / exp(0.5 + d$x)); d })),
  gamma = list(f = Gamma(link = "log"), b = "gamma", d = mk(function(d) {
    d$y <- rgamma(n, 3, 3 / exp(0.5 + d$x)); d })),
  weibull = list(f = weibull(), b = "weibull", d = mk(function(d) {
    d$y <- rweibull(n, 2, exp(0.5 + d$x)); d })),
  frechet = list(f = frechet(), b = "frechet", d = mk(function(d) {
    d$y <- exp(0.5 + d$x) / (-log(runif(n)))^(1 / 4); d })),
  gen_extreme_value = list(f = gen_extreme_value(), b = "gen_extreme_value",
    d = mk(function(d) { d$y <- 1 + d$x - log(-log(runif(n))); d })),
  inverse.gaussian = list(f = inverse.gaussian(), b = "inverse.gaussian",
    d = mk(function(d) { d$y <- rgamma(n, 4, 4 / exp(0.3 + 0.5 * d$x)); d })),
  exgaussian = list(f = exgaussian(), b = "exgaussian", d = mk(function(d) {
    d$y <- rnorm(n, 1 + d$x, 0.5) + rexp(n, 1); d })),
  beta = list(f = Beta(), b = "beta", d = mk(function(d) {
    d$y <- rbeta(n, 2 * plogis(d$x) * 5, 2 * (1 - plogis(d$x)) * 5); d })),
  von_mises = list(f = von_mises(), b = "von_mises", d = mk(function(d) {
    d$y <- (2 * atan(0.5 * d$x) + rnorm(n, 0, 0.4) + pi) %% (2 * pi) - pi
    d })),
  asym_laplace = list(f = asym_laplace(), b = "asym_laplace",
    d = mk(function(d) { d$y <- 1 + d$x + rnorm(n) * 0.7; d })),
  hurdle_gamma = list(f = hurdle_gamma(), b = "hurdle_gamma",
    d = mk(function(d) { d$y <- ifelse(runif(n) < 0.3, 0,
                                       rgamma(n, 3, 3 / exp(0.5 + d$x))); d })),
  hurdle_lognormal = list(f = hurdle_lognormal(), b = "hurdle_lognormal",
    d = mk(function(d) { d$y <- ifelse(runif(n) < 0.3, 0,
                                       rlnorm(n, 0.5 + d$x, 0.5)); d })),
  zero_inflated_beta = list(f = zero_inflated_beta(),
    b = "zero_inflated_beta", d = mk(function(d) {
      d$y <- ifelse(runif(n) < 0.25, 0, rbeta(n, 3, 4)); d })),
  zero_inflated_asym_laplace = list(f = zero_inflated_asym_laplace(),
    b = "zero_inflated_asym_laplace", d = mk(function(d) {
      d$y <- ifelse(runif(n) < 0.25, 0, 1 + d$x + rnorm(n)); d })),
  poisson = list(f = poisson(), b = "poisson", d = mk(function(d) {
    d$y <- rpois(n, exp(1 + d$x)); d })),
  negbinomial = list(f = negbinomial(), b = "negbinomial", d = mk(function(d) {
    d$y <- rnbinom(n, mu = exp(1 + d$x), size = 3); d })),
  negbinomial2 = list(f = brmsfamily("negbinomial2"), b = "negbinomial2",
    d = mk(function(d) { d$y <- rnbinom(n, mu = exp(1 + d$x), size = 3); d })),
  geometric = list(f = geometric(), b = "geometric", d = mk(function(d) {
    d$y <- rnbinom(n, mu = exp(1 + d$x), size = 1); d })),
  bernoulli = list(f = bernoulli(), b = "bernoulli", d = mk(function(d) {
    d$y <- rbinom(n, 1, plogis(d$x)); d })),
  binomial = list(f = binomial(), b = "binomial", tr = TRUE,
    d = mk(function(d) { d$y <- rbinom(n, d$tr, plogis(d$x)); d })),
  beta_binomial = list(f = beta_binomial(), b = "beta_binomial", tr = TRUE,
    d = mk(function(d) { d$y <- rbinom(n, d$tr, rbeta(n, 3, 3)); d })),
  discrete_weibull = list(f = discrete_weibull(), b = "discrete_weibull",
    d = mk(function(d) { d$y <- floor(rweibull(n, 1.5, exp(1 + 0.5 * d$x)))
      d })),
  hurdle_poisson = list(f = hurdle_poisson(), b = "hurdle_poisson",
    d = mk(function(d) { y <- rpois(n, exp(1 + d$x)) + 1
      d$y <- ifelse(runif(n) < 0.3, 0, y); d })),
  hurdle_negbinomial = list(f = hurdle_negbinomial(),
    b = "hurdle_negbinomial", d = mk(function(d) {
      y <- rnbinom(n, mu = exp(1 + d$x), size = 3) + 1
      d$y <- ifelse(runif(n) < 0.3, 0, y); d })),
  zero_inflated_poisson = list(f = zero_inflated_poisson(),
    b = "zero_inflated_poisson", d = mk(function(d) {
      d$y <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(1 + d$x))); d })),
  zero_inflated_negbinomial = list(f = zero_inflated_negbinomial(),
    b = "zero_inflated_negbinomial", d = mk(function(d) {
      d$y <- ifelse(runif(n) < 0.3, 0,
                    rnbinom(n, mu = exp(1 + d$x), size = 3)); d })),
  zero_inflated_binomial = list(f = zero_inflated_binomial(),
    b = "zero_inflated_binomial", tr = TRUE, d = mk(function(d) {
      d$y <- ifelse(runif(n) < 0.3, 0, rbinom(n, d$tr, plogis(d$x))); d })),
  zero_inflated_beta_binomial = list(f = zero_inflated_beta_binomial(),
    b = "zero_inflated_beta_binomial", tr = TRUE, d = mk(function(d) {
      d$y <- ifelse(runif(n) < 0.3, 0, rbinom(n, d$tr, rbeta(n, 3, 3))); d })),
  com_poisson = list(f = brmsfamily("com_poisson"), b = "com_poisson",
    d = mk(function(d) { d$y <- rpois(n, exp(1 + d$x)); d })),
  # truncation: the window and its inclusive lower bound on a count
  poisson_t = list(f = poisson(), b = "poisson", lb = 2, ub = 8,
    d = mk(function(d) { y <- rpois(4 * n, exp(1.3)); y <- y[y >= 2 & y <= 8]
      d$y <- y[seq_len(n)]; d })),
  negbinomial_t = list(f = negbinomial(), b = "negbinomial", lb = 1, ub = 12,
    d = mk(function(d) { y <- rnbinom(4 * n, mu = 3, size = 3)
      y <- y[y >= 1 & y <= 12]; d$y <- y[seq_len(n)]; d })),
  geometric_t = list(f = geometric(), b = "geometric", lb = 1, ub = 15,
    d = mk(function(d) { y <- rnbinom(4 * n, mu = 3, size = 1)
      y <- y[y >= 1 & y <= 15]; d$y <- y[seq_len(n)]; d })),
  binomial_t = list(f = binomial(), b = "binomial", tr = TRUE, lb = 1, ub = 5,
    d = mk(function(d) { y <- pmin(pmax(rbinom(n, d$tr, 0.3), 1), 5)
      d$y <- y; d })),
  gaussian_t = list(f = gaussian(), b = "gaussian", lb = 0, ub = 3,
    d = mk(function(d) { y <- rnorm(4 * n, 1, 1); y <- y[y > 0 & y < 3]
      d$y <- y[seq_len(n)]; d })),
  gamma_t = list(f = Gamma(link = "log"), b = "gamma", lb = 0.5, ub = Inf,
    d = mk(function(d) { y <- rgamma(4 * n, 3, 1); y <- y[y > 0.5]
      d$y <- y[seq_len(n)]; d }))
)
if (!is.null(only)) cases <- cases[only]

# frmtmb dpar names that brms spells otherwise, by family
rename <- list()

rel <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  fa <- is.finite(a)
  fb <- is.finite(b)
  same_nf <- all((fa == fb) & (fa | (is.na(a) == is.na(b) &
                                       (is.na(a) | a == b))))
  ok <- fa & fb
  r <- if (any(ok)) {
    max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300))
  } else NA
  list(rel = r, abs = if (any(ok)) max(abs(a[ok] - b[ok])) else NA,
       nf = same_nf, nfin = sum(ok))
}

pp_b <- function(.obj, ...) brms:::posterior_predict.brmsprep(.obj, ...)

for (nm in names(cases)) {
  cs <- cases[[nm]]
  d <- cs$d
  lhs <- if (isTRUE(cs$tr)) "y | trials(tr)" else "y"
  if (!is.null(cs$lb)) {
    lhs <- paste0(lhs, if (isTRUE(cs$tr)) " + " else " | ",
                  "trunc(lb = ", cs$lb, ", ub = ", cs$ub, ")")
  }
  form <- stats::as.formula(paste(lhs, "~ x"))
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch({
    fit <- suppressWarnings(suppressMessages(
      frm(bf(form), family = cs$f, data = d)))
    ds <- suppressWarnings(suppressMessages(
      frm_sample(fit, chains = 1, iter = 46, warmup = 40, refresh = 0,
                 seed = 7)))
    S_ <- nrow(ds$draws)
    idx <- frmtmb.sample:::draws_index(ds)
    dps <- lapply(seq_len(S_), function(k) {
      sh <- frmtmb.sample:::draws_fit_at(ds, k, idx)
      eval_dpars(sh)[[1L]]
    })
    dnames <- names(dps[[1L]])
    prep <- structure(list(ndraws = S_, nobs = n), class = "brmsprep")
    prep$dpars <- lapply(stats::setNames(dnames, dnames), function(dn) {
      t(vapply(dps, function(dp) rep_len(as.numeric(dp[[dn]]), n),
               numeric(n)))
    })
    names(prep$dpars) <- S(rename[[cs$b]], names(prep$dpars))
    prep$family <- brms::brmsfamily(cs$b)
    prep$family$fun <- prep$family$family
    prep$data <- list(Y = d$y, trials = d$tr,
                      lb = if (!is.null(cs$lb)) rep(cs$lb, n),
                      ub = if (!is.null(cs$lb)) rep(cs$ub, n))
    list(fit = fit, ds = ds, prep = prep)
  }, error = function(e) e)
  if (inherits(res, "error")) {
    cat(sprintf("PARITY %-28s SETUP-ERROR %s\n", nm, conditionMessage(res)))
    next
  }
  ds <- res$ds
  prep <- res$prep
  qs <- stats::quantile(d$y, 0.6, type = 1, names = FALSE)
  variants <- list(
    prob_y = list(output = "probability"),
    prob_q = list(output = "probability", q = qs),
    prob_up_log = list(output = "probability", lower.tail = FALSE,
                       log.p = TRUE),
    dens_y = list(output = "density"),
    dens_log = list(output = "density", log = TRUE, q = qs),
    quant_03 = list(output = "quantile", p = 0.3),
    quant_up = list(output = "quantile", p = 0.2, lower.tail = FALSE),
    quant_logp = list(output = "quantile", p = log(0.75), log.p = TRUE),
    pit = list(output = "pit"),
    # the edges: q outside the support, p at 0 and 1 (brms's q<dist>(0)
    # and q<dist>(1) are the support's ends)
    prob_lo = list(output = "probability", q = -5),
    prob_hi = list(output = "probability", q = 1e4),
    dens_lo = list(output = "density", q = -5),
    quant_0 = list(output = "quantile", p = 0),
    quant_1 = list(output = "quantile", p = 1),
    quant_tiny = list(output = "quantile", p = 1e-12),
    quant_up_tiny = list(output = "quantile", p = 1e-12, lower.tail = FALSE)
  )
  for (vn in names(variants)) {
    v <- variants[[vn]]
    set.seed(11)
    a_ <- tryCatch(suppressWarnings(do.call(posterior_predict,
                                            c(list(ds), v))),
                   error = function(e) e)
    set.seed(11)
    b_ <- tryCatch(suppressWarnings(do.call(pp_b, c(list(prep), v))),
                   error = function(e) e)
    if (inherits(a_, "error") || inherits(b_, "error")) {
      cat(sprintf("PARITY %-28s %-12s frmtmb=%s | brms=%s\n", nm, vn,
                  if (inherits(a_, "error")) paste("ERROR:",
                    substr(conditionMessage(a_), 1, 90)) else "ok",
                  if (inherits(b_, "error")) paste("ERROR:",
                    substr(conditionMessage(b_), 1, 90)) else "ok"))
      next
    }
    r <- rel(a_, b_)
    if (isTRUE(Sys.getenv("PPOUT_SHOW") == "1")) cat(sprintf("  first: frmtmb=%.10g brms=%.10g | frmtmb range [%.4g, %.4g] brms range [%.4g, %.4g]
", a_[1, 1], b_[1, 1], min(a_), max(a_), min(b_), max(b_)))
    cat(sprintf("PARITY %-28s %-12s rel=%.3e abs=%.3e nonfinite_same=%s nfin=%d/%d\n",
                nm, vn, r$rel, r$abs, r$nf, r$nfin, length(a_)))
  }
  cat(sprintf("TIME %-28s %.1f s\n", nm, proc.time()[["elapsed"]] - t0))
}
cat("PARITY DONE\n")

# Royston-Parmar with a shared log-normal frailty on mu, REML (Laplace).
case <- list(
  id = "c-ext-surv-rp-frailty-reml",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.survival/tests/testthat/test-frailty.R fr_sim(20260910)",
    "and 'the frailty is the model rstpm2 fits': n 800, 20 centres, sd 0.5,",
    "bf(time | cens(censored) ~ trt + (1 | centre)), df = 2 (the test pins",
    "the same flexsurv-rule knots)"),
  mechanism = "none",
  family_group = "survival",
  extension = "frmtmb.survival",
  re = "intercept",
  method = "REML",
  packages = "frmtmb.survival",
  seed = 20260910L,
  data = function(seed) {
    n <- 800L; n_centre <- 20L; sd_b <- 0.5; beta <- 0.6
    shape <- 1.3; scale <- 5; p_cens <- 0.4
    set.seed(seed)
    centre <- rep(seq_len(n_centre), length.out = n)
    b <- stats::rnorm(n_centre, 0, sd_b)
    trt <- stats::rbinom(n, 1L, 0.5)
    eta <- beta * trt + b[centre]
    tt <- scale * (-log(stats::runif(n)) * exp(-eta))^(1 / shape)
    tau <- unname(stats::quantile(tt, 1 - p_cens))
    ev <- as.integer(tt <= tau)
    data.frame(time = pmin(tt, tau), event = ev, censored = 1L - ev,
               trt = trt, centre = factor(centre))
  },
  fit = function(d, ...) frm(bf(time | cens(censored) ~ trt + (1 | centre)),
                             family = royston_parmar(df = 2), data = d,
                             REML = TRUE, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "time")
  # no independent route: rstpm2 integrates the frailty by adaptive
  # Gauss-Hermite, not Laplace, so its maximum differs by the rule
  # (3.4e-2 at this seed, test-frailty.R); route B is a second multi-start
)

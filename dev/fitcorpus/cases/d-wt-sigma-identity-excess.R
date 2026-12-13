# sigma ~ 1 + fac on the identity link beside an observation-level random
# effect, weights 1.2 on cell b (an excess of 8), a normal(0, 1) prior on
# sigma's Intercept.
case <- list(
  id = "d-wt-sigma-identity-excess",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.83.0 release', 'From lane",
    "wcheck2' (review): LOW. An identity-link sigma ~ 1 + fac under a",
    "normal Intercept prior stops at sigma = 0. Construction:",
    "dev/reviews/wcheck2-review-links.R (c5198119), seed 20261111, link",
    "identity, w_b 1.2."),
  mechanism = "priors and bounds",
  family_group = "gaussian",
  extension = "core",
  re = "observation-level intercept",
  method = "MAP",
  packages = character(0),
  seed = 20261111L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(obs = factor(seq_len(80)), x = rnorm(80),
                    fac = factor(rep(c("a", "b"), 40)))
    d$y <- 0.5 + 0.4 * d$x + rnorm(80)
    d$w <- ifelse(d$fac == "b", 1.2, 1)
    d
  },
  fit = function(d, ...) frm(bf(y | weights(w) ~ x + (1 | obs),
                                sigma ~ 1 + fac),
                             data = d,
                             prior = set_prior("normal(0, 1)",
                                               class = "Intercept",
                                               dpar = "sigma"),
                             family = asNamespace("frmtmb")$fam_gaussian(
                               link_sigma = "identity"), ...),
  ref = list(
    # No maximum exists. Integrating a row's random effect u ~ N(0, s^2)
    # out of its weighted density phi(y - m - u; sigma)^w gives a factor
    # of order sigma^(1 - w) as sigma goes to 0 with s fixed, so the
    # 40 rows of cell b, at w 1.2, raise the log-likelihood by 8 log(1 /
    # sigma_b) without bound. On the identity link sigma_b = Intercept +
    # facb reaches 0 at finite coefficients, where the normal(0, 1) prior
    # on the Intercept is finite, so the prior does not bound it.
    no_max = TRUE
  )
)

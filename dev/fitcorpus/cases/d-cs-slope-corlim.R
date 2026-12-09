# cs(1 + x | g) with the correlation at its limit: warns (gradient) where
# (1 + x | g) on the same data gets the boundary message, at the same
# log-likelihood.
case <- list(
  id = "d-cs-slope-corlim",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.84.0 release (2026-11-16)',",
    "LOW (pre-existing) '`cs(1 + x | g)` with the correlation at its limit",
    "warns where `(1 + x | g)` gets the boundary message' (gaussian: Large",
    "maximum absolute gradient 0.0789 at theta_1, logLik -601.6429).",
    "Construction: dev/reviews/squant-short-compat2.R (c5198119) part (a),",
    "seed 20261117, gaussian()."),
  mechanism = "correlation at a limit",
  family_group = "gaussian",
  extension = "core",
  re = "cs(intercept+slope)",
  method = "ML",
  packages = character(0),
  seed = 20261117L,
  data = function(seed) {
    set.seed(seed)
    n <- 400
    d <- data.frame(x = runif(n), x2 = runif(n),
                    g = factor(sample(sprintf("g%02d", 1:25), n, TRUE)))
    re0 <- rnorm(25, 0, 0.6)
    re1 <- rnorm(25, 0, 0.5)
    gi <- as.integer(d$g)
    d$y <- 1 + 2 * d$x + re0[gi] + re1[gi] * d$x + (0.5 + d$x) * rnorm(n)
    d
  },
  fit = function(d, ...) frm(y ~ x + cs(1 + x | g), family = gaussian(),
                             data = d, ...),
  ref = list(
    # glmmTMB's cs(): for a 2 x 2 block, two sds and one correlation in
    # (-1, 1), the same covariance family as frm's cs() and us(), so the
    # same likelihood; the coefficients' SEs come from the joint Hessian
    indep = function(d) fc_indep_glmmTMB(y ~ x + cs(1 + x | g), gaussian(), d)
  )
)

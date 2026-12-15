# gaussian body b0 + b1 * w with w = x + 1e6 and a group intercept in b0:
# the body's Jacobian is the far-from-zero design, which the first
# descent's basis does not cover; nl_basis_descent() descends again in
# coordinates that whiten it.
case <- list(
  id = "c-po-nlbasis-w1e6",
  kind = "CONTROL",
  source = paste(
    "path nl_basis_descent (round R2, lane r2cases part 2):",
    "nl_basis_descent()'s roxygen ('b0 + b1 * w with w = x + 1e6 and b0 ~",
    "1 + (1 | g) stopped 7.6 and 9.9 standard errors off, 24 and 37",
    "log-likelihood units short, the first with no warning'); the data",
    "are not in the commit, constructed here: n 200, 20 groups, group sd",
    "0.7, slope 0.5"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept in a nonlinear parameter",
  method = "ML",
  packages = character(0),
  seed = 9302L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:20, length.out = n)))
    d$y <- 1 + 0.5 * d$x + stats::rnorm(20, 0, 0.7)[d$g] + stats::rnorm(n)
    d$w <- d$x + 1e6
    d
  },
  fit = function(d, ...) frm(bf(y ~ b0 + b1 * w, b0 ~ 1 + (1 | g), b1 ~ 1,
                                nl = TRUE), data = d, ...),
  ref = list(
    # the same model is linear, y ~ x + (1 | g) with the intercept
    # b0 + 1e6 b1: its ML maximum by glmmTMB on the centered column
    indep = function(d) {
      m <- glmmTMB::glmmTMB(y ~ x + (1 | g), data = d, REML = FALSE)
      list(nll = -as.numeric(stats::logLik(m)),
           how = "glmmTMB on the linear model y ~ x + (1 | g)")
    },
    # Scored on value only. The reference SEs cannot be read here: the
    # flat test of the reference's pseudo-inverse cuts at 1e-10 of the
    # largest raw Hessian diagonal, and b1's diagonal (about 2e14, from
    # w near 1e6) puts b0, sigma and the group sd below that cut (SE Inf),
    # with b1's SE then conditional on them (1.3e-7). 0.89.1's SEs agree
    # with the linear model's (b1 0.077, b0 / b1 = 1e6).
    se_scored = FALSE
  )
)

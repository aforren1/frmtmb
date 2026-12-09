# The linear body a + b * x on a response near 1e6.
case <- list(
  id = "n-nl-linbody-y1e6",
  kind = "NOREPRO",
  # does not reproduce on 0.88.0: kept to show the run, not counted as a
  # DEFECT
  repro_note = "the fit reaches lm's maximum (helper a check)",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.79.0 release', 'From the lanes'",
    "records', nlfix: `a + b * x` at y about 1e6 is -3045.62 against",
    "-1658.76 linear, at code 0. Construction: dev/review-nlfix-a10.R",
    "(c5198119), seed 9901."),
  mechanism = "nonlinear body",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9901L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    d <- data.frame(x = rnorm(n), z = rnorm(n),
                    g = factor(rep(1:10, each = 20)))
    # the script's draws, in its order, so that y is its ybig
    d$yo <- cut(0.8 * d$x + rlogis(n), c(-Inf, -1, 0, 1, Inf), labels = 1:4,
                ordered_result = TRUE)
    d$y1 <- 1 + 0.5 * d$x + rnorm(n)
    d$y <- 1e6 + 5e4 * d$x + rnorm(n, 0, 1e3)
    d[, c("x", "y")]
  },
  fit = function(d, ...) frm(bf(y ~ a + b * x, a + b ~ 1, nl = TRUE),
                             data = d, ...),
  ref = list(
    # The body is linear, so the model is lm(y ~ x) with sigma at its ML
    # value: the same gaussian likelihood, no constant (logLik.lm is the
    # ML log-likelihood). lm's SEs use the unbiased sigma, so they are
    # scaled by sqrt((n - 2) / n) to the ML ones.
    indep = function(d) {
      m <- lm(y ~ x, data = d)
      n <- nrow(d)
      se <- sqrt(diag(vcov(m))) * sqrt((n - 2) / n)
      names(se) <- c("beta:a_(Intercept)", "beta:b_(Intercept)")
      list(nll = -as.numeric(logLik(m)), se = se, how = "lm, ML sigma")
    }
  )
)

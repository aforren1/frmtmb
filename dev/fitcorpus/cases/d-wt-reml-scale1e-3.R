# Gaussian REML with (1 | g) and continuous weights scaled by 1e-3.
case <- list(
  id = "d-wt-reml-scale1e-3",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.86.0 release': LOW. Gaussian",
    "REML with constant weights times 1e-3 stops with 'NA/NaN gradient",
    "evaluation'. Construction: dev/reviews/ordmix-rv-w.R (c5198119) part",
    "W, case reml, seed 1, pattern cont, scale 1e-3."),
  mechanism = "weights",
  family_group = "gaussian",
  extension = "core",
  re = "intercept",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    # mkd(seed) of the review, the columns this model reads
    n <- 600
    G <- 30
    set.seed(seed)
    d <- data.frame(x = rnorm(n), g = factor(rep_len(seq_len(G), n)))
    u <- rnorm(G, 0, 0.6)[d$g]
    d$y <- 1 + 0.5 * d$x + u + rnorm(n)
    # pat(d, "cont", seed), then the scale
    set.seed(seed + 1000)
    d$w <- runif(n, 0.2, 3) * 1e-3
    d
  },
  fit = function(d, ...) frm(bf(y | weights(w) ~ x + (1 | g)), data = d,
                             REML = TRUE, ...),
  ref = list(
    # No maximum exists. The weighted REML log-likelihood is -(W / 2) log
    # sigma^2 - (weighted residual sum) / (2 sigma^2) + (p / 2) log sigma^2
    # + terms bounded in sigma, with W the sum of the weights (about 0.96
    # here: 600 rows of U(0.2, 3) times 1e-3) and p = 2 coefficients
    # integrated out. With W < p it rises without bound as sigma grows:
    # the multi-start's best start ran to log sigma 369.6, objective
    # -394.3, still falling (dev/dcorpus-a-ref-d-wt-reml-scale1e-3.log).
    # At weights times 1 (W about 960) the model fits. So the refusal is
    # right; its text ("the optimizer failed") is another matter.
    no_max = TRUE
  )
)

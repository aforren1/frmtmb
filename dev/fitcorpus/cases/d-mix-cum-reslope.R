# mixture(cumulative(), cumulative()) with (1 + x | g) in each component.
case <- list(
  id = "d-mix-cum-reslope",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.86.0 release': LOW. A mixture",
    "with component-wise random slopes stops where its Laplace gradient is",
    "not the objective's (what is left of 5604). Construction:",
    "dev/ordmix-r86-fc.R base 300 20 1:3 (c5198119; mkg() of",
    "dev/ordmix-r86-defer.R, mk() of dev/optima-csmix.R), seed 1."),
  mechanism = "mixture",
  family_group = "mixture",
  extension = "core",
  re = "intercept+slope, correlated, per component",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    nobs <- 300
    G <- 20
    # mk(seed, n = 300, mix = TRUE) of dev/optima-csmix.R
    set.seed(seed)
    d <- data.frame(x = rnorm(nobs), z = rnorm(nobs))
    cls <- rbinom(nobs, 1, 0.4)
    lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + rlogis(nobs)
    # mkg() redraws the same x, z and class, then adds the group terms
    set.seed(seed)
    x <- rnorm(nobs)
    z <- rnorm(nobs)
    cls <- rbinom(nobs, 1, 0.4)
    lat <- ifelse(cls == 1, 1.5 * x + 1, -0.8 * x - 1) + rlogis(nobs)
    g <- rep_len(seq_len(G), nobs)
    u0 <- rnorm(G, 0, 0.5)
    lat <- lat + u0[g]
    u1 <- rnorm(G, 0, 0.3)
    lat <- lat + u1[g] * x
    d$y <- 1L + (lat > -1 + 0.1 * z) + (lat > 0) + (lat > 1 - 0.1 * z)
    d$g <- factor(g)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + z + (1 + x | g)),
                             family = mixture(cumulative(), cumulative()),
                             data = d, ...),
  ulp = fc_ulp_col("z")
)
# Reference: route A (52 starts on a 17-parameter Laplace objective whose
# inner problem is nearly singular at the stop, 9 s a fit) did not finish
# in 590 s (dev/dcorpus-a-ref-d-mix-cum-reslope.log); it needs a run of
# its own, outside the case authoring's 10 minute budget.

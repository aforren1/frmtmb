# 1000 groups of 100, (1 + x + z | g) with the sd of z's slope 0: a
# gradient warning (0.00372 at theta_6) on 0.82.0, not settled as short
# or false.
case <- list(
  id = "d-gau1e5-sdzero",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.83.0 release (2026-11-13)', LOW",
    "'A gradient warning on a large fit with an sd near zero, pre-existing,",
    "not checked' (Large maximum absolute gradient 0.00372 at theta_6, the",
    "sd of z at log -6.51). Construction: dev/slopescale-gau1e5.R",
    "(c5198119), seed 2."),
  mechanism = "random-effect sd near 0",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+2 slopes, correlated 3 x 3",
  method = "ML",
  packages = character(0),
  seed = 2L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:1000, each = 100))
    x <- rnorm(1e5)
    z <- rnorm(1e5)
    y <- 1 + rnorm(1000, 0, .5)[g] + rnorm(1000, 0, .3)[g] * x + 0.2 * z +
      rnorm(1e5)
    data.frame(y = y, g = g, x = x, z = z)
  },
  fit = function(d, ...) frm(y ~ x + z + (1 + x + z | g), data = d, ...),
  # 100000 rows: one fit takes about a minute here, so 5 draws
  draws = 5L,
  ref = list(
    # 10 dispersed starts instead of 50: the 100000-row tape makes each
    # start's polish cost about 30 s (241 s for 6 starts with the
    # Hessians), and 50 would exceed the 10-minute budget of one
    # reference run. glmmTMB fits the same model and
    # likelihood, so it is an independent check of the value and of the
    # coefficients' SEs (same joint Hessian).
    nstart = 10L,
    indep = function(d) fc_indep_glmmTMB(y ~ x + z + (1 + x + z | g),
                                         gaussian(), d)
  )
)

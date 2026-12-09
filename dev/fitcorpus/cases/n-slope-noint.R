# A random slope in a block with no intercept, on a dose far from 0 with
# three outlying rows.
case <- list(
  id = "n-slope-noint",
  kind = "NOREPRO",
  # does not reproduce on 0.88.0: kept to show the run, not counted as a
  # DEFECT
  repro_note = "default equals lme4 ML on seeds 1 to 20 (helper b; the review's dev/dcorpus-rev-probe-noint.log); the item compared another model",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane slopes2': MEDIUM 'A random slope in a block with no",
    "intercept stops at a lower maximum with no warning' (16 of 20 silent",
    "short, up to 24.5, against the best of four fits). Construction:",
    "dev/reviews/slopes2-rv-bulk.R design noint, seed 1. NOT REPRODUCED on",
    "0.88.0: the default equals lme4's ML on the same model on seeds 1 to 20",
    "(dev/dcorpus-b-probe1.R noint 1:20) and lme4's profiled deviance is",
    "unimodal in the slope's sd (dev/dcorpus-b-probe2.R, seeds 1 and 2);",
    "the item's best of four fits likely held a centered twin, which is",
    "another model where the block has no intercept."),
  mechanism = "random slope far from 0",
  family_group = "gaussian",
  extension = "core",
  re = "slope only",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- rnorm(300)
    z2 <- rnorm(300)
    b0 <- rnorm(20, 0, 0.5)
    b1 <- rnorm(20, 0, 0.5)
    b2 <- rnorm(20, 0, 0.5)
    e <- rnorm(300)
    x <- 5 + 0.1 * z
    x[c(7, 150, 290)] <- 50
    data.frame(g = g, x = x, y = 0.5 + (0.3 + b1[g]) * z + e)
  },
  fit = function(d, ...) frm(y ~ x + (0 + x | g), data = d, ...),
  ref = list(
    # glmmTMB fits the same model on the same column: same likelihood,
    # same joint Hessian for the coefficients' SEs
    indep = function(d) fc_indep_glmmTMB(y ~ x + (0 + x | g), gaussian(), d)
  )
)

# gaussian random slope on a year column with a block of zeros.
case <- list(
  id = "c-slope-zeroblock-year",
  kind = "CONTROL",
  source = paste(
    "path autoscale_starts (pruning round): bulk() of dev/prune-slope-sweep.R,",
    "kind year, form y ~ x + (1 + x | g). A block of zeros in a",
    "column near 2000"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "slope 1+x, 20 groups of 15",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    b0 <- stats::rnorm(20, 0, 0.5)
    b1 <- stats::rnorm(20, 0, 0.5)
    y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + stats::rnorm(300)
    x <- 2000 + 3 * z
    x[seq_len(300) %% 10 < 3] <- 0
    data.frame(g = g, x = x, y = y)
  },
  fit = function(d, ...) frm(y ~ x + (1 + x | g), data = d, ...),
  ref = list(
    # value only: the block of zeros beside values near 2000: the AD Hessian
    # of the user's tape has a negative eigenvalue (ratio -0.36) at the maximum
    se_scored = FALSE
  )
)

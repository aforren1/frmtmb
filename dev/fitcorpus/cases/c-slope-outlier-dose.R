# gaussian random slope on a column with three far rows (x near 5, three at
# 50): in its own units the fit stops 35.2 short with no warning.
case <- list(
  id = "c-slope-outlier-dose",
  kind = "CONTROL",
  source = paste(
    "path autoscale_starts (pruning round): bulk() of dev/prune-slope-sweep.R,",
    "kind dose, form y ~ x + (1 + x | g). Without the path the fit",
    "stops 35.2 below this maximum, code 0, no warning"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "slope 1+x, 20 groups of 15",
  method = "ML",
  packages = character(0),
  seed = 13L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    b0 <- stats::rnorm(20, 0, 0.5)
    b1 <- stats::rnorm(20, 0, 0.5)
    y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + stats::rnorm(300)
    x <- 5 + 0.1 * z
    x[c(7, 150, 290)] <- 50
    data.frame(g = g, x = x, y = y)
  },
  fit = function(d, ...) frm(y ~ x + (1 + x | g), data = d, ...),
  ref = list(
    # value only: three rows ten times farther out than the rest: the two
    # Hessians of the user's tape differ by 0.95, relative
    se_scored = FALSE
  )
)

# Short check of lane parity3, fix round 1, (2b): how far the sparse
# route's coef() Est.Error goes from the dense (factor) route on a REML
# fit on a whitened design as the design worsens, and which of the two
# the prediction path agrees with (fitted(scale = "linear") at x = 0 and
# x = x_max, re_formula default). Seed 77 data as parity3-short-scan.R.
src <- readLines(
  "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews/parity3-short-route.R")
eval(parse(text = src[1:(grep("^data\\(\"sleepstudy", src) - 1)]))
for (cfg in list(c(8, 30), c(9, 30), c(8, 100), c(10, 10), c(9, 100))) {
  deg <- cfg[1]
  rng <- cfg[2]
  set.seed(77)
  n <- 200
  g <- factor(rep(1:20, each = 10))
  x <- runif(n, 0, rng)
  y <- 1 + 0.3 * x / rng - 0.2 * (x / rng)^2 + rnorm(20, 0, 0.5)[g] +
    rnorm(n, 0, 0.4)
  d <- data.frame(x, y, g)
  fit <- fitq(bf(stats::as.formula(sprintf(
    "y ~ poly(x, %d, raw = TRUE) + (1 | g)", deg))), family = gaussian(),
    data = d, REML = TRUE)
  label <- sprintf("REML deg %d x in [0,%d]", deg, rng)
  if (inherits(fit, "error")) {
    cat(label, "FIT ERROR", conditionMessage(fit), "\n")
    next
  }
  compare(label, fit)
  set_ctx(orig_ctx)
  cs <- cap(coef(fit))$v$g
  set_ctx(dense_ctx)
  cd <- cap(coef(fit))$v$g
  set_ctx(orig_ctx)
  nd <- data.frame(x = 0, g = factor(levels(g), levels(g)))
  fv <- cap(fitted(fit, newdata = nd, scale = "linear"))$v
  cat(sprintf(paste0("    Intercept column: sparse/fitted - 1 max %.2e; ",
                     "dense/fitted - 1 max %.2e; code %d\n"),
              max(abs(cs[, "Est.Error", "Intercept"] /
                        fv[, "Est.Error"] - 1)),
              max(abs(cd[, "Est.Error", "Intercept"] /
                        fv[, "Est.Error"] - 1)), fit$opt$convergence))
}
cat("done\n")

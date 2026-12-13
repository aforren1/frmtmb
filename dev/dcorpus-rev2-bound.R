# Reviewer re-check 1: keyword hit 1356 ("the covariance machinery is not
# bound-aware"): gaussian y ~ x, true slope 2, ub = 0.1 on b (the
# construction of dev/gradcheck-01-construct.R at c5198119, seed 101).
# Does 0.88.0 still lose every SE at a fit that is right?
#   Rscript dev/dcorpus-rev2-bound.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
for (ub in c(0.1, 0.5, 1)) {
  set.seed(101)
  n <- 300
  dd <- data.frame(x = rnorm(n))
  dd$y <- rnorm(n, 1 + 2 * dd$x, 1)
  cap <- fc_capture(frm(bf(y ~ x), family = gaussian(), data = dd,
                        prior = set_prior("", class = "b", ub = ub)))
  f <- cap$value
  cap2 <- fc_capture(fc_pkg_se(f))
  se <- cap2$value
  # the free-set SEs: intercept and log sigma with x held at ub
  r <- stats::resid(stats::lm(I(y - ub * x) ~ 1, data = dd))
  s <- sqrt(mean(r^2))
  cat(sprintf("ub %.1f  est x %.6f  SE %s  | free-set exact SE: intercept %.6f, log sigma %.6f | warnings %s\n",
              ub, f$estimates$beta[2],
              paste(sprintf("%s=%.5g", names(se), se), collapse = " "),
              s / sqrt(n), 1 / sqrt(2 * n),
              paste(unique(c(cap$wcls, cap2$wcls)), collapse = ";")))
}
cat("BOUND DONE\n")

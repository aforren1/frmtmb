# predict()'s draw of an exact gp() field where beta is inner (REML = TRUE,
# profile = TRUE): the field's mode at each replicate's own beta, and its
# deviation given beta (R/predict-brms.R gp_field_draw_plan()). Data of
# test-gp-predict-draw.R; numbers in dev/gp-findings.md, 6403.

gpdi_data <- function() {
  set.seed(9200)
  n <- 30
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
  d
}

test_that("a field is pinned at its positions where beta is inner", {
  # 0.84.0 drew z to first order there: at a fitted position the spread
  # was 1.36 (profile) and 1.72 (REML) where the noise is 0.2, against
  # 0.246 on the ML route and 0.242 in brms
  skip_on_cran()
  d <- gpdi_data()
  nd <- data.frame(x = c(d$x[5L], 60))
  for (a in list(list(REML = TRUE),
                 list(control = frmtmb_control(profile = TRUE)))) {
    fit <- do.call(frm, c(list(bf(y ~ gp(x)), data = d,
                               family = gaussian()), a))
    sdgp <- exp(fit$estimates$theta[1L])
    sigma <- exp(fit$estimates$betad[1L])
    set.seed(3)
    p <- predict(fit, newdata = nd, summary = FALSE, ndraws = 2000)
    expect_lt(stats::sd(p[, 1L]), 3 * sigma)
    # far out the field is its prior, as on the ML route
    expect_gt(stats::sd(p[, 2L]), 0.8 * sqrt(sdgp^2 + sigma^2))
  }
})

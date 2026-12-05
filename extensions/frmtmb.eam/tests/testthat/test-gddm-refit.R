# refit() replaces the response of a fit. gddm() builds each row's place
# on the time grid from the response (its aterm_data(), `.gddm`), and
# through frmtmb 0.86.0 refit() kept the old times' rows: the refit
# returned the ORIGINAL fit's log likelihood, -19.03 on this design,
# where the new times give -24.21, with no warning. frmtmb's refit()
# now builds the family's response data again from the new response.

test_that("refit() of a gddm() fit is a fit to the new response", {
  set.seed(5)
  d <- gddm_simulate(120L, mu = 2, bs = 2.5, ndt = 0.25,
                     control = gddm_control(t_max = 2))
  d$cond <- rep(1:2, length.out = 120L)
  ctl <- gddm_control(t_max = 2, dt = 0.05, ny = 51L)
  fo <- bf(rt | vint(upper, cond) ~ 1, bs ~ 1, ndt ~ 1, bias = 0.5)
  fit <- frm(fo, family = gddm(control = ctl), data = d)
  # later times, inside the window, and above the fit's ndt bound
  y_new <- pmin(d$rt * 1.05, 1.95)
  rf <- refit(fit, y_new)
  d2 <- d
  d2$rt <- y_new
  ref <- frm(fo, family = gddm(control = ctl), data = d2)
  ll <- as.numeric(logLik(ref))
  expect_lt(abs(as.numeric(logLik(rf)) - ll), 1e-10 * abs(ll))
  expect_identical(rf$frame$aterm_values$rt$.gddm,
                   ref$frame$aterm_values$rt$.gddm)
  # the guard's condition: the new times are another likelihood, so the
  # comparison above can tell a refit of the old times apart
  ll0 <- as.numeric(logLik(fit))
  expect_gt(abs(ll - ll0), 1e3 * 1e-10 * abs(ll))
  # the absent case: the fit's own times refit to the fit
  same <- refit(fit, d$rt)
  expect_lt(abs(as.numeric(logLik(same)) - ll0), 1e-10 * abs(ll0))
})

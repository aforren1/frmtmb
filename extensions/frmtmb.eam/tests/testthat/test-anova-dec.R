# anova() and dec(): the density of a response time is a density of the
# time and the boundary it ended at together, so two fits of the same
# times under other boundaries are fits of other data. Through frmtmb
# 0.87.1 anova() compared them: 30 flipped boundaries of 300 gave a
# likelihood-ratio statistic of -77.5.

test_that("anova() refuses wiener fits of other dec() values", {
  set.seed(7)
  d <- ddm_simulate(300, mu = 0.8, bs = 1.4, ndt = 0.3, bias = 0.3)
  d$x <- stats::rnorm(300)
  d$flip <- d$upper
  d$flip[1:30] <- 1 - d$flip[1:30]
  # dec() codes a factor's first level 0, the lower boundary
  d$side <- factor(ifelse(d$upper == 1, "up", "down"),
                   levels = c("down", "up"))
  w1 <- frm(bf(rt | dec(upper) ~ 1, bias = 0.3), family = wiener(), data = d)
  wf <- frm(bf(rt | dec(flip) ~ x, bias = 0.3), family = wiener(), data = d)
  expect_error(anova(w1, wf), "reads other dec() values", fixed = TRUE)
  # a density of the times alone reads no boundary
  expect_error(anova(w1, frm(rt ~ x, family = lognormal(), data = d)),
               "reads no dec() values where model 1's reads them",
               fixed = TRUE)
  # the guard's condition absent: the same boundaries as a factor, and in
  # another row order
  ws <- frm(bf(rt | dec(side) ~ x, bias = 0.3), family = wiener(), data = d)
  expect_no_error(anova(w1, ws))
  wr <- frm(bf(rt | dec(upper) ~ x, bias = 0.3), family = wiener(),
            data = d[rev(seq_len(nrow(d))), ])
  expect_no_error(anova(w1, wr))
})

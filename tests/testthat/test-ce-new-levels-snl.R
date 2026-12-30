# A new group level in a conditional-effects grid is drawn by brms's
# sample_new_levels rule: "uncertainty" (brms's default) lends an
# observed level's effects per draw or bootstrap replicate, "old_levels"
# lends one level for the whole call, "gaussian" draws from the
# estimated covariance.

snl_fit <- function() {
  set.seed(11)
  dg <- data.frame(x = stats::rnorm(48), g = factor(rep(1:6, each = 8)))
  dg$y <- 1 + 0.5 * dg$x + stats::rnorm(6, sd = 0.8)[dg$g] +
    stats::rnorm(48, sd = 0.5)
  frm(bf(y ~ x + (1 | g)), family = gaussian(), data = dg)
}

snl_draws <- function(fit, plan, k = 20L) {
  vapply(seq_len(k), function(i) {
    cache <- new.env(parent = emptyenv())
    ce_plan_eval(fit, plan, 1L, cache, FALSE, "y", "mu", NULL, TRUE)
    unlist(as.list(cache), use.names = FALSE)
  }, 1)
}

test_that("a new level lends an observed level's effects by default", {
  fit <- snl_fit()
  lp <- find_linpred(fit, "y", "mu")
  gb <- ce_grids_build(fit, fit$spec$responses[[1L]], lp, "x", "y", "mu", 3,
                       list(), NULL, na_vars = ce_group_vars(fit))
  modes <- fit$estimates$b[fit$frame$re_blocks[[1L]]$b_idx]
  set.seed(3)
  plan <- ce_level_plan(fit, gb$grids, gb$base, NULL)
  expect_identical(plan$snl, "uncertainty")
  u <- snl_draws(fit, plan)
  # every draw is one of the six fitted modes, and more than one of them
  # is lent over 20 draws (the chance of one mode 20 times is 6^-19)
  expect_true(all(u %in% modes))
  expect_gt(length(unique(u)), 1L)
  plan_o <- ce_level_plan(fit, gb$grids, gb$base, NULL, "old_levels")
  o <- snl_draws(fit, plan_o)
  expect_true(all(o %in% modes))
  expect_length(unique(o), 1L)
  plan_g <- ce_level_plan(fit, gb$grids, gb$base, NULL, "gaussian")
  gs <- snl_draws(fit, plan_g)
  expect_false(any(gs %in% modes))
})

test_that("a fit's display draws a new level by the gaussian law", {
  # the default is "gaussian", as predict() and fitted() have it, and a
  # band refuses the rules it would ignore
  fit <- snl_fit()
  ic <- list(x = c(-1, 0, 1))
  ce_d <- suppressMessages(conditional_effects(
    fit, "x", re_formula = NULL, band = "boot", boot = 4, seed = 2,
    int_conditions = ic))
  ce_g <- suppressMessages(conditional_effects(
    fit, "x", re_formula = NULL, band = "boot", boot = 4, seed = 2,
    int_conditions = ic, sample_new_levels = "gaussian"))
  expect_identical(ce_d$x, ce_g$x)
  expect_error(conditional_effects(fit, "x", re_formula = NULL,
                                   int_conditions = ic,
                                   sample_new_levels = "uncertainty"),
               "this band draws no new level", fixed = TRUE)
  expect_error(conditional_effects(fit, "x", band = "profile",
                                   int_conditions = ic,
                                   sample_new_levels = "old_levels"),
               "this band draws no new level", fixed = TRUE)
  # the guard's absent case: the Wald band takes its own law, named
  ce_w <- conditional_effects(fit, "x", re_formula = NULL,
                              int_conditions = ic)
  expect_identical(conditional_effects(fit, "x", re_formula = NULL,
                                       int_conditions = ic,
                                       sample_new_levels = "gaussian"),
                   ce_w)
  expect_error(conditional_effects(fit, "x", re_formula = NULL,
                                   sample_new_levels = "nearest"),
               "sample_new_levels")
})

test_that("a fit's boot band at a new level is as wide as the Wald band", {
  # strong shrinkage, where a lent mode is much narrower than a level's
  # effect: 30 groups of 2 rows, sd_g 1, sigma 2, data seed 100 (ML sd_g
  # 0.941, the 30 modes' sd 0.603). At 400 refits brms 2.23.0's default
  # band was 4.096 3.963 3.922 wide, frmtmb's Wald band 3.967 3.840
  # 3.940, its gaussian boot band 4.036 4.344 4.560, and a boot band that
  # lent the replicate's modes 2.903 2.815 2.787 (ratio to Wald 0.71 to
  # 0.73). Over 30 boot seeds on
  # these data the minimum ratio over the three x values has mean 0.985
  # and sd 0.086, so 0.8 is about 2.1 sd below its mean (0 of 30 seeds
  # at or below it), and above
  # the lent band's 0.73. The fixed boot seed (2, ratio 0.961) carries
  # it, and 20 ulp perturbations of y keep 0.961 on both BLAS.
  skip_on_cran()
  set.seed(100)
  d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:30, each = 2)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30)[d$g] + stats::rnorm(60, sd = 2)
  fit <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d)
  ic <- list(x = c(-1, 0, 1))
  wid <- function(ce) ce$x$upper__ - ce$x$lower__
  wb <- wid(suppressMessages(conditional_effects(
    fit, "x", re_formula = NULL, band = "boot", boot = 200, seed = 2,
    int_conditions = ic)))
  ww <- wid(conditional_effects(fit, "x", re_formula = NULL,
                                int_conditions = ic))
  expect_gt(min(wb / ww), 0.8)
})

test_that("terms of one grouping factor lend one level per draw", {
  # brms picks once per grouping factor, so an intercept and a slope that
  # sit in two blocks come from the same seen group
  set.seed(12)
  dg <- data.frame(x = stats::rnorm(80), g = factor(rep(1:8, each = 10)))
  dg$y <- 1 + stats::rnorm(8)[dg$g] + stats::rnorm(8, 0.5)[dg$g] * dg$x +
    stats::rnorm(80, sd = 0.5)
  fit <- frm(bf(y ~ x + (1 | g) + (0 + x | g)), data = dg)
  expect_length(fit$frame$re_blocks, 2L)
  lp <- find_linpred(fit, "y", "mu")
  gb <- ce_grids_build(fit, fit$spec$responses[[1L]], lp, "x", "y", "mu", 3,
                       list(), NULL, na_vars = ce_group_vars(fit))
  modes <- lapply(fit$frame$re_blocks, function(bk) {
    fit$estimates$b[bk$b_idx]
  })
  set.seed(4)
  for (snl in c("uncertainty", "old_levels")) {
    plan <- ce_level_plan(fit, gb$grids, gb$base, NULL, snl)
    lv <- vapply(1:15, function(i) {
      cache <- new.env(parent = emptyenv())
      ce_plan_eval(fit, plan, 1L, cache, FALSE, "y", "mu", NULL, TRUE)
      v <- unlist(as.list(cache), use.names = FALSE)
      c(which(modes[[1L]] %in% v), which(modes[[2L]] %in% v))
    }, c(1L, 1L))
    expect_identical(lv[1L, ], lv[2L, ], info = snl)
    expect_identical(length(unique(lv[1L, ])) == 1L, snl == "old_levels")
  }
})

test_that("\"old_levels\" is the display of one seen level", {
  cols <- c("estimate__", "se__", "lower__", "upper__")
  ic <- list(x = c(-1, 0, 1))
  same <- function(fit, levels, ...) {
    got <- suppressMessages(conditional_effects(
      fit, "x", re_formula = NULL, int_conditions = ic, seed = 5,
      sample_new_levels = "old_levels", ...))$x
    # an unset group stays unset in the frame, as on every other rule
    expect_true(all(is.na(got$g)))
    d <- vapply(levels, function(l) {
      at <- suppressMessages(conditional_effects(
        fit, "x", re_formula = NULL, int_conditions = ic, seed = 5,
        conditions = data.frame(g = l), ...))$x
      max(abs(as.matrix(got[cols]) - as.matrix(at[cols])))
    }, 1)
    expect_identical(sum(d == 0), 1L)
  }
  fit <- snl_fit()
  same(fit, as.character(1:6))
  same(fit, as.character(1:6), band = "boot", boot = 4)
  # two blocks of one factor, one of them in another dpar
  set.seed(13)
  d <- data.frame(x = stats::rnorm(120), g = factor(rep(1:6, each = 20)))
  d$y <- stats::rnorm(120, d$x + stats::rnorm(6)[d$g],
                      exp(stats::rnorm(6, sd = 0.5)[d$g]))
  f2 <- frm(bf(y ~ x + (1 | g), sigma ~ (1 | g)), data = d)
  same(f2, as.character(1:6))
  same(f2, as.character(1:6), dpar = "sigma")
})

test_that("a reused bootstrap reads the level its own call picked", {
  fit <- snl_fit()
  ic <- list(x = c(-1, 0, 1))
  a <- suppressMessages(conditional_effects(
    fit, "x", re_formula = NULL, band = "boot", boot = 4, seed = 2,
    int_conditions = ic, sample_new_levels = "old_levels"))
  set.seed(99)
  b <- conditional_effects(
    fit, "x", re_formula = NULL, band = "boot", boot = attr(a, "boot"),
    int_conditions = ic, sample_new_levels = "old_levels")
  expect_identical(a$x, b$x)
  for (snl in c("uncertainty", "gaussian")) {
    expect_error(conditional_effects(
      fit, "x", re_formula = NULL, band = "boot", boot = attr(a, "boot"),
      int_conditions = ic, sample_new_levels = snl), "was not produced by")
  }
})

test_that("an observed level's boot band does not read the other rows", {
  # the estimate's own draws of a new level once came off the stream of
  # the simulations, so the band at x = 1 moved with the rows beside it
  fit <- snl_fit()
  band <- function(g) {
    ce <- suppressMessages(conditional_effects(
      fit, "x", re_formula = NULL, band = "boot", boot = 4, seed = 6,
      int_conditions = list(x = 1), conditions = data.frame(g = g)))$x
    unlist(ce[1L, c("lower__", "upper__")])
  }
  ref <- band("1")
  expect_identical(band(c("1", "99")), ref)
  expect_identical(band(c("1", NA, "98")), ref)
})

test_that("a lent level brings its conditional variance to the boot band", {
  # the data of the test above. The refits' modes alone gave 0.71 to 0.73
  # of the Wald width; brms's "uncertainty" is 0.92 of its "gaussian"
  skip_on_cran()
  set.seed(100)
  d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:30, each = 2)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30)[d$g] + stats::rnorm(60, sd = 2)
  fit <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d)
  ic <- list(x = c(-1, 0, 1))
  wid <- function(ce) ce$x$upper__ - ce$x$lower__
  wb <- wid(suppressMessages(conditional_effects(
    fit, "x", re_formula = NULL, band = "boot", boot = 200, seed = 2,
    int_conditions = ic, sample_new_levels = "uncertainty")))
  ww <- wid(conditional_effects(fit, "x", re_formula = NULL,
                                int_conditions = ic))
  expect_gt(min(wb / ww), 0.8)
})

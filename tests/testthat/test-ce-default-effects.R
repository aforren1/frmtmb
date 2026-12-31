# conditional_effects()'s default displays are brms's get_all_effects():
# one display per term of every parameter's predictor, of the variables
# that term reads. The expected names are brms 2.23.0's, recorded on the
# same formulas.

ce_shape_data <- function() {
  set.seed(1)
  n <- 150
  d <- data.frame(x = stats::runif(n, 0.1, 2), z = stats::rnorm(n),
                  k = sample(1:4, n, TRUE), w = stats::rnorm(n),
                  g = factor(sample(letters[1:8], n, TRUE)))
  d$y <- 1 + d$x * d$z + 0.3 * d$k + stats::rnorm(n)
  d$yo <- cut(d$y, stats::quantile(d$y, c(0, 0.3, 0.6, 1)),
              include.lowest = TRUE, labels = FALSE)
  d$y2 <- 0.5 * d$x + stats::rnorm(n)
  d$x2 <- d$x + stats::rnorm(n, sd = 0.3)
  d$x2[seq(3, n, 10)] <- NA
  d
}

ce_default_names <- function(f, family = gaussian(), data,
                             allowed = character()) {
  fit <- suppressMessages(allow_warnings(
    frm(f, family = family, data = data), allowed))
  names(suppressMessages(conditional_effects(fit, resolution = 5)))
}

test_that("default effects follow brms's get_all_effects() term by term", {
  d <- ce_shape_data()
  # brms 2.23.0: x:z, then x z x:z, k z k:z, x z, x w
  expect_identical(ce_default_names(bf(y ~ exp(x):z), data = d), "x:z")
  expect_identical(ce_default_names(bf(y ~ t2(x, z)), data = d),
                   c("x", "z", "x:z"))
  expect_identical(ce_default_names(bf(y ~ mo(k):z), data = d),
                   c("k", "z", "k:z"))
  # every distributional parameter's predictor, whichever is drawn
  expect_identical(ce_default_names(bf(y ~ x, sigma ~ exp(z)), data = d),
                   c("x", "z"))
  # a variable only a group-level term reads is not a display. Under
  # OpenBLAS (0.3.26 and 0.3.32 with LAPACK) this fit stops at nlminb's
  # code 8 at a measured maximum, which frmtmb reports; the names are the
  # point here
  expect_identical(ce_default_names(bf(y ~ x + (1 + z | g), sigma ~ w),
                                    data = d,
                                    allowed = "A Newton step from the stop"),
                   c("x", "w"))
  # a term of three variables is left out; its pairs come from x * z * w
  expect_identical(ce_default_names(bf(y ~ x * z * w), data = d),
                   c("x", "z", "w", "x:z", "x:w", "z:w"))
  expect_identical(ce_default_names(bf(y ~ poly(x, 2) + z + x:w), data = d),
                   c("x", "z", "x:w"))
  expect_identical(ce_default_names(bf(y ~ a * exp(b * x), a ~ 1 + w,
                                       b ~ z, nl = TRUE), data = d),
                   c("x", "w", "z"))
  # a pair puts its numeric variable first, as brms's
  # prepare_cond_data(reorder = TRUE) does: brms 2.23.0 gives f x x:f
  d$f <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  expect_identical(ce_default_names(bf(y ~ f * x), data = d),
                   c("f", "x", "x:f"))
  # effects the caller names keep their order, as in brms
  fit <- frm(bf(y ~ f * x), family = gaussian(), data = d)
  expect_identical(names(conditional_effects(fit, effects = "f:x",
                                             resolution = 5)), "f:x")
  # a numeric grouping variable counts as a factor only where re_formula
  # keeps its term, as brms reads its group variables off
  # update_re_terms(formula, re_formula): brms 2.23.0 gives kk x kk:x at
  # re_formula = NA and kk x x:kk at re_formula = NULL
  set.seed(21)
  dk <- data.frame(x = stats::rnorm(200), kk = sample(1:6, 200, TRUE))
  dk$y <- 1 + 0.5 * dk$x + 0.2 * dk$kk + stats::rnorm(6)[dk$kk] +
    stats::rnorm(200)
  fk <- frm(bf(y ~ kk * x + (1 | kk)), family = gaussian(), data = dk)
  expect_identical(names(conditional_effects(fk, resolution = 5)),
                   c("kk", "x", "kk:x"))
  expect_identical(names(conditional_effects(fk, resolution = 5,
                                             re_formula = NULL)),
                   c("kk", "x", "x:kk"))
})

test_that("default effects of a cs() term and of a multivariate model", {
  d <- ce_shape_data()
  # brms 2.23.0: z x (the fixed effect, then the cs() term); the display
  # here is per category, so each name carries brms's cats__ key
  fit <- suppressMessages(frm(bf(yo ~ cs(x) + z), family = sratio(),
                              data = d))
  ce <- suppressMessages(conditional_effects(fit, resolution = 5))
  expect_identical(names(ce), c("z:cats__", "x:cats__"))
  # brms 2.23.0: y.y_x y2.y2_x y.y_z y2.y2_z
  expect_identical(ce_default_names(bf(y ~ x) + bf(y2 ~ z) +
                                      set_rescor(FALSE), data = d),
                   c("y.y_x", "y2.y2_x", "y.y_z", "y2.y2_z"))
  # every response's displays are drawn for one response too, as brms
  # reads them off the whole model
  fit2 <- suppressMessages(frm(bf(y ~ x) + bf(y2 ~ z) + set_rescor(FALSE),
                               family = gaussian(), data = d))
  ce2 <- suppressMessages(conditional_effects(fit2, resp = "y2",
                                              resolution = 5))
  expect_identical(names(ce2), c("y2.y2_x", "y2.y2_z"))
})

test_that("a factor-smooth lists its factor, and each level reads its curve", {
  # brms 2.24.0 lists x, g and x:g for s(x, g, bs = "fs"), where this
  # listed x alone. Its x:g curve is each level's own curve, which the
  # maximum likelihood fit reads to within the posterior's spread
  set.seed(20261205)
  n <- 240
  g <- factor(rep(c("a", "b", "c"), each = n / 3))
  x <- stats::runif(n)
  off <- c(a = -0.6, b = 0, c = 0.8)[as.character(g)]
  amp <- c(a = 1, b = 0.4, c = -0.7)[as.character(g)]
  d <- data.frame(x = x, g = g, y = sin(2 * pi * x) + off + amp * x +
                    stats::rnorm(n, 0, 0.3))
  fit <- frm(bf(y ~ s(x, g, bs = "fs", k = 5)), family = gaussian(),
             data = d)
  ce <- conditional_effects(fit, resolution = 5)
  expect_identical(names(ce), c("x", "g", "x:g"))
  # every level of each display is that level's own prediction
  for (nm in c("g", "x:g")) {
    df <- ce[[nm]]
    nd <- data.frame(x = df$x, g = factor(df$g, levels = levels(g)))
    expect_equal(df$estimate__,
                 as.vector(frm_linpred(fit, newdata = nd,
                                       type = "response")),
                 label = nm)
  }
  expect_identical(levels(droplevels(ce[["g"]]$g)), levels(g))
  expect_gt(diff(range(ce[["g"]]$estimate__)), 0)
})

test_that("a numeric variable under factor() is drawn at its values", {
  # the grid took kk as a number: "factor factor(kk) has new levels"
  set.seed(21)
  n <- 120
  d <- data.frame(x = rnorm(n), kk = sample(1:6, n, TRUE))
  d$y <- d$x + d$kk * 0.3 + rnorm(n)
  d$fk <- factor(d$kk)
  a <- frm(y ~ factor(kk) * x, data = d)
  b <- frm(y ~ fk * x, data = d)
  cols <- c("estimate__", "lower__", "upper__")
  ca <- conditional_effects(a)
  cb <- conditional_effects(b)
  expect_identical(names(ca), c("kk", "x", "x:kk"))
  for (i in 1:3) expect_equal(ca[[i]][cols], cb[[i]][cols])
  expect_identical(as.character(ca$kk$effect1__), as.character(1:6))
  expect_equal(
    conditional_effects(a, "x", conditions = list(kk = 3))[[1]][cols],
    conditional_effects(b, "x", conditions = list(fk = "3"))[[1]][cols])
  # a variable the model also reads as a number stays one
  e <- frm(y ~ kk + x, data = d)
  expect_true(is.numeric(conditional_effects(e, "kk")[[1]]$effect1__))
})

test_that("mo(), me() and mi() terms are listed as written", {
  # brms 2.24.0's get_all_effects() on the same formulas
  set.seed(1)
  n <- 60
  d <- data.frame(y = rnorm(n), k = sample(0:3, n, TRUE), w = rnorm(n),
                  s = 0.1, z = rnorm(n), x = rnorm(n))
  eff <- function(f) {
    frmtmb:::ce_default_effects(suppressWarnings(frm(f, data = d)))
  }
  expect_identical(eff(y ~ me(w, s) + mo(k) + z), c("z", "w", "k"))
  expect_identical(eff(y ~ mo(k) * z + me(w, s)), c("z", "k", "w", "k:z"))
  expect_identical(eff(y ~ me(w, s) * z + mo(k) * x),
                   c("z", "x", "w", "k", "w:z", "k:x"))
})

test_that("a variable read as factor(v) and as a number has its values", {
  # the grid of a number between the values of v has no level of
  # factor(v): "factor factor(v) has new levels"
  set.seed(1)
  d <- data.frame(v = rep(c(1, 2, 4), 20), x = stats::rnorm(60))
  d$y <- d$v + stats::rnorm(60)
  fit <- frm(bf(y ~ x + factor(v), sigma ~ v), data = d)
  ce <- conditional_effects(fit)
  expect_identical(as.numeric(ce$v$v), c(1, 2, 4))
  nd <- data.frame(v = c(1, 2, 4), x = mean(d$x))
  expect_equal(ce$v$estimate__, unname(fitted(fit, newdata = nd)[, 1L]))
  # held at a value of the data, where the mean is no level
  expect_identical(unique(as.numeric(ce$x$v)), 2)
  ce <- conditional_effects(fit, "x:v")[[1L]]
  expect_setequal(as.numeric(ce$v), c(1, 2, 4))
  ce <- conditional_effects(fit, "v", dpar = "sigma")[[1L]]
  expect_identical(as.numeric(ce$v), c(1, 2, 4))
})

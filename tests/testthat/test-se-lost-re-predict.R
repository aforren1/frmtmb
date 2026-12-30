# A prediction along a lost direction on a fit WITH random effects.
#
# 0.68.0 made a prediction that moves along a direction the fit
# does not determine report NaN and one warning, but only on fits
# without random effects: with them, predictions read the joint
# precision, which carried no lost directions. On this fixture (the
# OLRE fit of test-se-check.R: one observation per id, so the id sd and
# sigma are confounded and both lose their standard errors) 0.68.0
# reported sigma's standard error as 0 0 0 with no warning, under ML and
# under REML. Since 0.68.1 get_joint_cov() carries the lost directions
# with random effects too (joint_cov_repair()).

olre_fit <- function(reml) {
  set.seed(5)
  d <- data.frame(id = factor(1:80), x = rnorm(80))
  d$y <- 1 + 0.5 * d$x + rnorm(80)
  fit <- allow_warnings(
    frm(bf(y ~ x + (1 | id)), family = gaussian(), data = d, REML = reml,
        control = frmtmb_control(check_olre = "ignore")),
    "Standard errors are not available")
  list(fit = fit, nd = d[1:3, ])
}

lost_warnings <- function(expr) {
  n <- 0L
  val <- withCallingHandlers(expr, frmtmb_se_lost_prediction = function(w) {
    n <<- n + 1L
    invokeRestart("muffleWarning")
  })
  list(value = val, n = n)
}

test_that("sigma along a lost direction is NaN with one warning, ML and REML", {
  for (reml in c(FALSE, TRUE)) {
    o <- olre_fit(reml)
    lab <- paste("REML =", reml)
    lost <- names(sdr_of(o$fit)$se_lost)
    # the premise: sigma's coefficient is among the lost parameters
    expect_true("sigma_(Intercept)" %in% lost, info = lab)
    s <- lost_warnings(frm_linpred(o$fit, newdata = o$nd, dpar = "sigma",
                                   se.fit = TRUE, re_formula = NA))
    expect_true(all(is.nan(s$value$se.fit)), info = lab)
    expect_identical(s$n, 1L, info = lab)
    f <- lost_warnings(fitted(o$fit, newdata = o$nd, dpar = "sigma",
                              re_formula = NA))
    expect_true(all(is.nan(f$value[, "Est.Error"])), info = lab)
    expect_identical(f$n, 1L, info = lab)
    # mu does not load sigma's coefficient and keeps its standard error,
    # without a warning
    m <- lost_warnings(frm_linpred(o$fit, newdata = o$nd, dpar = "mu",
                                   se.fit = TRUE, re_formula = NA))
    expect_true(all(is.finite(m$value$se.fit) & m$value$se.fit > 0),
                info = lab)
    expect_identical(m$n, 0L, info = lab)
  }
})

test_that("frm_joint_cov() shows the lost parameters as NaN", {
  # Moved here from test-se-check.R, whose smooth fit loses its sds
  # with some BLAS builds and not others;
  # this fit loses two by construction, on every platform
  o <- olre_fit(FALSE)
  lost <- sdr_of(o$fit)$se_lost
  expect_length(lost, 2L)
  jc <- frm_joint_cov(o$fit)
  bad <- jc$lost_pos
  expect_length(bad, length(lost))
  # one a fixed coefficient (sigma's) and one an outer parameter (the
  # id sd), so the positions are read from the joint layout, not
  # matched by name
  expect_setequal(jc$names[bad], c("betad", "theta"))
  expect_true(all(is.nan(jc$V[bad, ])))
  expect_true(all(is.nan(jc$V[, bad])))
  expect_true(all(is.finite(jc$V[-bad, -bad])))
})

alias_data <- function(seed, g2 = "alias") {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
  gi <- as.integer(d$g)
  # near aliases: g2 differs from a relabeled g on a row or two levels
  if (g2 == "one_row") gi[1] <- 2L
  if (g2 == "merge2") gi[gi == 30L] <- 29L
  if (g2 == "five_rows") {
    gi[c(1, 50, 100, 150, 200)] <- gi[c(2, 51, 101, 151, 201)]
  }
  d$g2 <- if (g2 == "other") factor(sample(30L, n, TRUE)) else {
    factor(paste0("h", gi))
  }
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30L, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}

test_that("a prediction through one of two aliased group terms has no SE", {
  # g2 is a relabeled g, so only sd_g^2 + sd_g2^2 and b_g + b_g2 are
  # identified, on every fit. Through 0.87.1 a prediction through (1 | g)
  # alone read a finite standard error: 0.29 to 0.40 where the SE check
  # lost the split (seeds 1, 3, 5, 6, 8), and 0.57 to 1231, with no
  # warning, where its first tier passed it (seeds 2, 4 and 7, and REML
  # seed 1). The alias is read from the design, so every seed is NaN. A
  # prediction through both terms is identified. Where the SE check's
  # first tier passes the split, the certificate's flat-direction test
  # says the two sds are not determined
  for (reml in c(FALSE, TRUE)) {
    for (seed in if (reml) c(1, 2) else 1:8) {
      d <- alias_data(seed)
      fit <- allow_warnings(frm(y ~ x + (1 | g) + (1 | g2), data = d,
                                REML = reml),
                            c("Standard errors are not available",
                              "the data do not determine a combination"))
      nd <- d[1:4, ]
      one <- lost_warnings(fitted(fit, newdata = nd, re_formula = ~ (1 | g)))
      both <- lost_warnings(fitted(fit, newdata = nd))
      lab <- paste("seed", seed, "REML", reml)
      expect_true(all(is.finite(both$value[, "Est.Error"])), info = lab)
      expect_identical(both$n, 0L, info = lab)
      expect_true(all(is.nan(one$value[, "Est.Error"])), info = lab)
      expect_identical(one$n, 1L, info = lab)
    }
  }
})

test_that("an alias of two centered random-slope blocks has no one-term SE", {
  skip_on_cran()
  # A slope column far from zero is centered, and its joint covariance is
  # held sparse in the centered coordinates, a route that returns before
  # the dense one. Without the alias null there, a prediction through
  # (1 + x | g) alone read a finite SE (0.26 to 0.28) with no warning.
  # At the maximum, where the correlation is within 1e-6 of -1 in the
  # units of x, the null read from the raw covariances mixed the alias
  # with directions that move the fit, and that prediction read 0 to 101.
  # There the check of the Hessian in the units of x took a direction the
  # data determine with the alias, on 14 of 20 rounding draws, and the
  # standard errors through both terms were up to 2.7 percent too small.
  # On draws where that check lost nothing, or lost the split for another
  # reason, they were up to 0.5 percent off. A fit that stops 1e-8 below
  # its maximum can move a parameter by 1e-4 of its standard error, so
  # the comparison allows 5e-4
  quiet <- c("Standard errors are not available",
             "the data do not determine a combination",
             "did not report convergence", "maximum absolute gradient")
  for (seed in 1:2) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
      stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
    d <- data.frame(g = g, g2 = factor(paste0("h", as.integer(g))),
                    x = 2000 + 3 * z, y = eta + stats::rnorm(300))
    nd <- d[c(1, 16, 31, 46), ]
    # at the maximum, and at a stop 15.7 (seed 1) and 41.1 (seed 2) below
    for (at in c("maximum", "stop")) {
      ctl <- if (at == "maximum") frmtmb_control() else {
        frmtmb_control(autoscale = FALSE, starts = 0)
      }
      fit <- allow_warnings(
        frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = d, control = ctl),
        quiet)
      lab <- paste("seed", seed, at)
      expect_s3_class(get_joint_cov(fit)$V, "frm_joint_sparse")
      one <- lost_warnings(fitted(fit, newdata = nd,
                                  re_formula = ~ (1 + x | g)))
      both <- lost_warnings(fitted(fit, newdata = nd))
      expect_true(all(is.finite(both$value[, "Est.Error"])), info = lab)
      expect_identical(both$n, 0L, info = lab)
      expect_true(all(is.nan(one$value[, "Est.Error"])), info = lab)
      expect_identical(one$n, 1L, info = lab)
      if (at == "maximum") {
        # the two terms are one block with twice the variance
        f1 <- frm(y ~ 1 + (1 + z | g),
                  data = transform(d, z = (x - 2000) / 3))
        nz <- transform(nd, z = (x - 2000) / 3)
        ref <- fitted(f1, newdata = nz)[, "Est.Error"]
        expect_equal(both$value[, "Est.Error"], ref, tolerance = 5e-4,
                     info = lab)
        for (k in 1:6) {
          du <- transform(d, y = y * (1 + 2e-15 * k))
          fu <- allow_warnings(
            frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = du), quiet)
          expect_equal(lost_warnings(fitted(fu, newdata = nd))$value[
            , "Est.Error"], ref, tolerance = 5e-4, info = paste(lab, k))
        }
      }
    }
  }
})

test_that("group terms that do not alias keep their prediction SEs", {
  # the guard's condition absent: near aliases, whose columns differ on a
  # row or two levels; g2 another partition; and a group sd at its
  # boundary, whose lost direction moves the fitted predictor
  for (g2 in c("one_row", "merge2", "five_rows")) {
    for (seed in c(1, 3, 5)) {
      d <- alias_data(seed, g2)
      fit <- allow_warnings(frm(y ~ x + (1 | g) + (1 | g2), data = d),
                            "Standard errors are not available")
      one <- lost_warnings(fitted(fit, newdata = d[1:4, ],
                                  re_formula = ~ (1 | g)))
      lab <- paste(g2, "seed", seed)
      expect_true(all(is.finite(one$value[, "Est.Error"])), info = lab)
      expect_identical(one$n, 0L, info = lab)
    }
  }
  d <- alias_data(3, "other")
  fit <- frm(y ~ x + (1 | g) + (1 | g2), data = d)
  one <- lost_warnings(fitted(fit, newdata = d[1:4, ],
                              re_formula = ~ (1 | g)))
  expect_true(all(is.finite(one$value[, "Est.Error"])))
  expect_identical(one$n, 0L)
  set.seed(4)
  d0 <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, 10)))
  d0$y <- 1 + 0.5 * d0$x + stats::rnorm(200)
  f0 <- allow_warnings(frm(y ~ x + (1 | g), data = d0), "boundary")
  b0 <- lost_warnings(fitted(f0, newdata = d0[1:4, ]))
  expect_true(all(is.finite(b0$value[, "Est.Error"])))
  expect_identical(b0$n, 0L)
})

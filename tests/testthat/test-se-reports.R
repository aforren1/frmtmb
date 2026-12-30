# What the fit says about standard errors it cannot give: exact aliases of
# two group terms, the lines of diagnose(), and NaN against NA.

sr_ns <- asNamespace("frmtmb")
sr_sum <- "the data determine the sum of their covariances"
sr_nopred <- "move along a direction the fit does not determine"

sr_loss <- function(fit) {
  l <- sr_ns$sdr_of(fit)$se_lost
  stats::setNames(as.character(l), names(l))
}

# One grouping factor under two labels, with a random intercept and slope.
sr_data <- function(seed, shift, k = 0, G = 20L, n = 400L) {
  set.seed(seed)
  g <- rep(seq_len(G), length.out = n)
  z <- stats::rnorm(n)
  u <- stats::rnorm(G, 0, 0.7)
  v <- stats::rnorm(G, 0, 0.4)
  e <- stats::rnorm(n, 0, 0.5)
  data.frame(y = (1 + 0.5 * z + u[g] + v[g] * z + e) * (1 + 2e-15 * k),
             x = shift + 3 * z, g = factor(g), g2 = factor(sample(G)[g]))
}

test_that("an alias of one column of a larger group term is found", {
  skip_on_cran()
  # (1 | g2) repeats the intercept of (1 + x | g): the data determine the
  # two intercept terms' sum only. The standard errors of either term
  # alone were finite, and through both terms some were NaN
  for (shift in c(0, 2000)) for (reml in c(FALSE, TRUE)) for (seed in 1:2) {
    ref <- NULL
    for (k in 0:2) {
      lab <- paste(shift, reml, seed, k)
      d <- sr_data(seed, shift, k)
      fit <- allow_warnings(
        frm(y ~ x + (1 | g2) + (1 + x | g), data = d, REML = reml),
        c(sr_sum, "did not report convergence", "maximum absolute gradient",
          "may not be at its maximum"), require = sr_sum)
      one <- allow_warnings(
        fitted(fit, newdata = d[1:5, ], re_formula = ~ (1 | g2)),
        sr_nopred, require = sr_nopred)
      expect_true(all(is.nan(one[, "Est.Error"])), info = lab)
      both <- fitted(fit, newdata = d[1:5, ])[, "Est.Error"]
      if (is.null(ref)) {
        f1 <- allow_warnings(frm(y ~ x + (1 + x | g), data = d, REML = reml),
                             c("did not report convergence",
                               "maximum absolute gradient"))
        ref <- fitted(f1, newdata = d[1:5, ])[, "Est.Error"]
      }
      expect_equal(both, ref, tolerance = 2e-3, info = lab)
    }
  }
})

test_that("an alias loses the same standard errors on every draw", {
  skip_on_cran()
  # at a calendar-year covariate the Hessian's rounding chose which of the
  # six parameters of the two terms were lost, and why
  for (k in 0:7) {
    set.seed(1)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
      stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
    d <- data.frame(g = g, g2 = factor(paste0("h", as.integer(g))),
                    x = 2000 + 3 * z,
                    y = (eta + stats::rnorm(300)) * (1 + 2e-15 * k))
    fit <- suppressWarnings(frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = d))
    expect_identical(sr_loss(fit),
                     stats::setNames(rep("flat", 6), paste0("theta_", 1:6)),
                     info = k)
    if (k == 0) {
      f1 <- frm(y ~ 1 + (1 + z | g), data = transform(d, z = (x - 2000) / 3))
      ref <- summary(f1)$spec_pars["sigma", "Est.Error"]
    }
    expect_equal(summary(fit)$spec_pars["sigma", "Est.Error"], ref,
                 tolerance = 1e-3, info = k)
  }
})

test_that("a prior on the group sds determines the split of an alias", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = stats::rnorm(300), g = factor(rep(1:30, 10)))
  d$g2 <- factor(paste0("h", d$g))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30, 0, 0.7)[d$g] +
    stats::rnorm(300, 0, 0.5)
  one <- function(fit) {
    fitted(fit, newdata = d[1:3, ], re_formula = ~ (1 | g))[, "Est.Error"]
  }
  fo <- y ~ x + (1 | g) + (1 | g2)
  fit <- frm(fo, data = d, prior = set_prior("normal(0, 1)", class = "sd"))
  expect_length(sr_loss(fit), 0L)
  expect_true(all(is.finite(one(fit))))
  # a prior on the coefficients does not
  fit <- allow_warnings(
    frm(fo, data = d, prior = set_prior("normal(0, 1)", class = "b")), sr_sum,
    require = sr_sum)
  expect_named(sr_loss(fit), c("theta_1", "theta_2"))
  expect_true(all(is.nan(allow_warnings(one(fit), sr_nopred))))
})

test_that("a direction joined to the null space leaves the others' marks", {
  null <- diag(4)[, 1:2]
  attr(null, "limit") <- c(TRUE, FALSE)
  attr(null, "runoff") <- c(FALSE, TRUE)
  new <- diag(4)[, 3, drop = FALSE]
  r <- sr_ns$joint_null_add(null, new, alias = FALSE)
  expect_identical(attr(r, "limit"), c(TRUE, FALSE, FALSE))
  expect_identical(attr(r, "runoff"), c(FALSE, TRUE, FALSE))
  expect_null(attr(r, "alias"))
  expect_identical(attr(sr_ns$joint_null_add(null, new), "alias"),
                   c(FALSE, FALSE, TRUE))
})

# an ordbeta() fit with no exact 0 in the response: the lower cutpoint runs
# off and has no standard error, the others have one
sr_ordbeta <- function() {
  set.seed(11)
  x <- stats::rnorm(300)
  set.seed(201)
  m <- 0.3 + 0.5 * x
  u <- stats::runif(300)
  mu <- stats::plogis(m)
  y <- stats::rbeta(300, mu * 6, (1 - mu) * 6)
  y[u < stats::plogis(-7 - m)] <- 0
  y[u > stats::plogis(2 - m)] <- 1
  stopifnot(!any(y == 0), any(y == 1))
  suppressWarnings(suppressMessages(
    frm(y ~ x, data = data.frame(y = y, x = x), family = ordbeta())))
}

test_that("diagnose() says only what is true of the other standard errors", {
  skip_on_cran()
  out <- function(fit) {
    paste(utils::capture.output(print(diagnose(fit))), collapse = " ")
  }
  txt <- out(sr_ordbeta())
  expect_match(txt, "it has no standard error", fixed = TRUE)
  expect_no_match(txt, "larger than the estimate itself", fixed = TRUE)
  expect_no_match(txt, "every other standard error", fixed = TRUE)
  # thresholds no row reaches are flat, and three standard errors are given
  set.seed(3)
  x <- stats::rnorm(200)
  y <- cut(x + stats::rnorm(200), c(-Inf, -0.5, 0.5, Inf), labels = FALSE)
  fit <- suppressWarnings(suppressMessages(
    frm(y | thres(4) ~ x, data = data.frame(y = y, x = x),
        family = cumulative("probit"))))
  expect_true(any(is.finite(summary(fit)$fixed[, "Est.Error"])))
  expect_no_match(out(fit), "every other standard error", fixed = TRUE)
})

test_that("a lost standard error of a prediction is NaN, not NA", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = stats::rnorm(150))
  d$y <- cut(d$x + stats::rlogis(150), c(-Inf, -1, 1, Inf), labels = FALSE)
  fit <- frm(y ~ x, data = d, family = cumulative())
  fi <- NULL
  expect_warning(fi <- sr_ns$fd_se_nonfinite(fit, function(f) {
    fitted(f)[, "Estimate", ]
  }))
  expect_true(all(is.nan(fi)) && !anyNA(fi[!is.nan(fi)]))
})

test_that("summary() never passes on a bare \"NaNs produced\"", {
  # a covariance that is not positive definite can give a threshold, a
  # combination of parameters, a variance below zero
  set.seed(1)
  d <- data.frame(x = stats::rnorm(150))
  d$y <- cut(d$x + stats::rlogis(150), c(-Inf, -1, 1, Inf), labels = FALSE)
  fit <- frm(y ~ x, data = d, family = cumulative())
  real <- sr_ns$brms_fixef_extra_vcov
  local_mocked_bindings(brms_fixef_extra_vcov = function(object, ...) {
    V <- real(object, ...)
    if (!is.null(V)) V[] <- -abs(V)
    V
  }, .package = "frmtmb")
  w <- list()
  s <- withCallingHandlers(summary(fit), warning = function(e) {
    w[[length(w) + 1L]] <<- e
    invokeRestart("muffleWarning")
  })
  expect_true(any(is.nan(s$fixed[, "Est.Error"])))
  expect_length(w, 1L)
  expect_s3_class(w[[1L]], "frmtmb_se_lost")
})

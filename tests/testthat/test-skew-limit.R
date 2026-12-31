# The half-normal limit of a skew-normal quadrature fit (R/skew-limit.R):
# alpha to +Inf or -Inf, where the log-likelihood can be above an interior
# maximum that every start agrees on. The same limit of a fit without
# random effects, where a fit below it gets a message.

# y ~ x + (1 | g), 20 groups of 6 rows, on ulp draw k
skew_one_data <- function(seed, k = 0) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(120),
                  g = factor(rep(1:20, length.out = 120)))
  d$y <- 0.2 + 0.5 * d$x + stats::rnorm(20, 0, 0.7)[d$g] +
    RTMBdist::rskewnorm2(120, 0, 1, 5)
  d$y <- d$y * (1 + 2e-15 * k)
  d
}

# y ~ x + (1 | ga/gb), 8 groups of two cells of 4 rows, on ulp draw k
skew_nest_data <- function(seed, k = 0) {
  set.seed(seed)
  d <- data.frame(ga = factor(rep(1:8, each = 8)),
                  gb = factor(rep(c("i", "ii"), length.out = 64)),
                  x = stats::rnorm(64))
  ab <- interaction(d$ga, d$gb, drop = TRUE)
  d$y <- 0.2 + 0.5 * d$x + stats::rnorm(8, 0, 0.7)[d$ga] +
    stats::rnorm(16, 0, 0.6)[ab] + RTMBdist::rskewnorm2(64, 0, 1, 5)
  d$y <- d$y * (1 + 2e-15 * k)
  d
}

skew_fit <- function(fo, d, ...) {
  withCallingHandlers(
    frm(fo, data = d, family = skew_normal(), quadrature = TRUE,
        control = frmtmb_control(starts = 0), ...),
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage"))
}

# log int N(v) prod_i 2 / om phi((a_i - v) / om) 1(v <= min a) dv, by
# integrate(): the limit's cell integral, sharing no code with the package
skew_cell_int <- function(a, om, tau) {
  f <- function(v) {
    vapply(v, function(t) {
      exp(sum(log(2 / om) + stats::dnorm((a - t) / om, log = TRUE)) +
            length(a) * log(om) + stats::dnorm(t, 0, tau, log = TRUE))
    }, 0)
  }
  up <- min(a, 9 * tau)
  if (up <= -9 * tau) return(-Inf)
  log(stats::integrate(f, -9 * tau, up, rel.tol = 1e-10,
                       subdivisions = 500L)$value) - length(a) * log(om)
}

test_that("the limit's closed form is the integral of the half normal", {
  skip_if_not_installed("RTMBdist")
  d <- skew_one_data(3)
  fit <- skew_fit(bf(y ~ x + (1 | g)), d)
  lm <- skew_limit_model(fit, "y")
  pars <- fit$estimates
  pars$beta[] <- c(0.1, 0.4)
  pars$theta[] <- log(0.9)
  om <- exp(pars$betad[[1]]) / sqrt(1 - 2 / pi)
  for (side in c(1, -1)) {
    a <- side * (d$y - 0.1 - 0.4 * d$x) + om * sqrt(2 / pi)
    ref <- -sum(vapply(split(a, d$g), skew_cell_int, 0, om = om, tau = 0.9))
    expect_equal(skew_limit_nll(lm, pars, side), ref, tolerance = 1e-8)
  }

  d <- skew_nest_data(7)
  fit <- skew_fit(bf(y ~ x + (1 | ga / gb)), d)
  lm <- skew_limit_model(fit, "y")
  pars <- fit$estimates
  pars$beta[] <- c(0.1, 0.4)
  for (inner in c(0.5, 0.01)) {
    pars$theta[] <- log(c(0.7, inner))
    om <- exp(pars$betad[[1]]) / sqrt(1 - 2 / pi)
    a <- d$y - 0.1 - 0.4 * d$x + om * sqrt(2 / pi)
    ref <- -sum(vapply(levels(d$ga), function(l) {
      cells <- split(a[d$ga == l], d$gb[d$ga == l])
      lf <- function(u) {
        sum(vapply(cells, function(b) {
          skew_cell_int(b - u, om, inner)
        }, 0)) + stats::dnorm(u, 0, 0.7, log = TRUE)
      }
      top <- min(a[d$ga == l]) + 9 * inner
      stopifnot(top < 6)
      at <- stats::optimize(lf, c(-5, top), maximum = TRUE, tol = 1e-8)
      cut <- at$maximum
      f <- function(u) vapply(u, function(t) exp(lf(t) - at$objective), 0)
      at$objective + log(
        stats::integrate(f, max(-5, cut - 5), cut, rel.tol = 1e-8,
                         subdivisions = 500L)$value +
          stats::integrate(f, cut, top, rel.tol = 1e-8,
                           subdivisions = 500L)$value)
    }, 0))
    expect_equal(skew_limit_nll(lm, pars, 1), ref, tolerance = 1e-6)
  }
})

test_that("a fit below its half-normal limit says so on every rounding", {
  skip_if_not_installed("RTMBdist")
  for (k in c(0, 1, 4)) {
    lab <- paste("draw", k)
    # interior maximum at alpha 37.6, 0.0402 below the limit
    fit <- skew_fit(bf(y ~ x + (1 | g)), skew_one_data(3, k))
    expect_identical(names(fit$cert$reasons), "skew_limit", info = lab)
    expect_identical(fit$cert$level, "short", info = lab)
    lim <- skew_limit_fit(skew_limit_model(fit, "y"), fit)
    expect_identical(lim$side, 1, info = lab)
    expect_lt(abs(fit$opt$objective - lim$value - 0.0402), 1e-3)
    # and under nested blocks: alpha 2.645, 0.0140 below it
    fit <- skew_fit(bf(y ~ x + (1 | ga / gb)), skew_nest_data(7, k))
    expect_identical(names(fit$cert$reasons), "skew_limit", info = lab)
    lim <- skew_limit_fit(skew_limit_model(fit, "y"), fit)
    expect_lt(abs(fit$opt$objective - lim$value - 0.0140), 1e-3)
  }
  expect_warning(
    frm(bf(y ~ x + (1 | g)), data = skew_one_data(3), family = skew_normal(),
        quadrature = TRUE, control = frmtmb_control(starts = 0)),
    "higher by 0.04.*as alpha goes to \\+Inf", class = "frmtmb_cert_short")
})

test_that("a fit above its half-normal limit is quiet", {
  skip_if_not_installed("RTMBdist")
  # alpha 33.3 and 6.4, the limit 0.031 and 0.55 below the maximum
  for (s in c(29, 1)) {
    fit <- skew_fit(bf(y ~ x + (1 | g)), skew_one_data(s))
    expect_identical(fit$cert$level, "certified", info = paste("seed", s))
  }
  fit <- skew_fit(bf(y ~ x + (1 | ga / gb)), skew_nest_data(1))
  expect_identical(fit$cert$level, "certified")
})

test_that("the limit is not read where the fit cannot go there", {
  skip_if_not_installed("RTMBdist")
  d <- skew_one_data(1)
  fo <- bf(y ~ x + (1 | g))
  # the Laplace approximation's own value is not the integral's
  lap <- frm(fo, data = d, family = skew_normal(),
             control = frmtmb_control(starts = 0))
  expect_null(skew_limit_model(lap, "y"))
  # a prior on alpha falls without bound toward the limit
  fit <- skew_fit(fo, d, prior = prior(normal(0, 4), class = "alpha"))
  expect_null(skew_limit_model(fit, "y"))
  # one alpha per level of x2 has no single limit
  d$x2 <- rep(0:1, 60)
  fit <- skew_fit(bf(y ~ x + (1 | g), alpha ~ x2), d)
  expect_null(skew_limit_model(fit, "y"))
  # weights are the density's power, in the limit as in the fit
  fit <- skew_fit(bf(y | weights(w) ~ x + (1 | g)), transform(d, w = 1))
  un <- skew_fit(fo, d)
  expect_equal(skew_limit_nll(skew_limit_model(fit, "y"), un$estimates, 1),
               skew_limit_nll(skew_limit_model(un, "y"), un$estimates, 1))
})

# y ~ x without groups, 60 rows, sigma constant or exp(0.3 z), on ulp
# draw k
skew_plain_data <- function(seed, k = 0, scale = 0) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(60), z = stats::rnorm(60))
  d$y <- 0.2 + 0.5 * d$x + exp(scale * d$z) *
    RTMBdist::rskewnorm2(60, 0, 1, 5)
  d$y <- d$y * (1 + 2e-15 * k)
  d
}

# the conditions of a fit by kind, and the fit
skew_plain_say <- function(fo, d) {
  got <- new.env()
  fit <- withCallingHandlers(
    frm(fo, data = d, family = skew_normal()),
    warning = function(w) {
      got$w <- c(got$w, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      got$m <- c(got$m, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  list(fit = fit, w = got$w, m = got$m)
}

test_that("the plain limit is the half normal's own maximum", {
  skip_if_not_installed("RTMBdist")
  # with a constant sigma the end is a + b x with a the least residual,
  # so one search over b gives the maximum
  ref <- function(y, x, side) {
    y <- side * y
    ss <- function(b) {
      r <- y - b * x
      sum((r - min(r))^2)
    }
    g <- side * stats::coef(stats::lm(y ~ x))[[2L]] * side +
      stats::sd(y) * seq(-3, 3, length.out = 2001L)
    i <- which.min(vapply(g, ss, 0))
    o <- stats::optimize(ss, g[c(max(1L, i - 1L), min(2001L, i + 1L))],
                         tol = 1e-12 * stats::sd(y))
    n <- length(y)
    n * (0.5 * log(o$objective / n) + 0.5 * log(2 * pi) - log(2) + 0.5)
  }
  for (s in c(1, 6)) {
    d <- skew_plain_data(s)
    for (u in c(1e-3, 1, 1e4)) {
      for (side in c(1, -1)) {
        got <- skew_limit_half(cbind(1, d$x), u * d$y, rep(0, 60),
                               rep(1, 60), side)
        expect_lt(abs(got$value - ref(u * d$y, d$x, side)), 1e-5)
      }
    }
  }
  # its derivative by the log scale, against central differences
  d <- skew_plain_data(6, scale = 0.3)
  val <- function(g) {
    skew_limit_half(cbind(1, d$x), d$y, g * d$z, rep(1, 60), 1)
  }
  num <- (val(0.3 + 1e-4)$value - val(0.3 - 1e-4)$value) / 2e-4
  expect_equal(sum(d$z * val(0.3)$dlog_h), unname(num), tolerance = 1e-2)
})

test_that("a plain fit below its half-normal limit gets a message", {
  skip_if_not_installed("RTMBdist")
  for (k in c(0, 1, 2, 5)) {
    lab <- paste("draw", k)
    # interior maxima at alpha 9.99 and 6.70, 1.043 and 3.112 below
    for (cs in list(list(bf(y ~ x), 6, 0, "higher by 1.04"),
                    list(bf(y ~ x, sigma ~ z), 12, 0.3, "higher by 3.11"))) {
      s <- skew_plain_say(cs[[1L]], skew_plain_data(cs[[2L]], k, cs[[3L]]))
      expect_null(s$w, info = lab)
      expect_length(s$m, 1L)
      expect_match(s$m, cs[[4L]], fixed = TRUE)
      expect_match(s$m, "half normal")
      expect_identical(s$fit$cert$level, "short", info = lab)
      expect_identical(names(s$fit$cert$reasons), "skew_limit", info = lab)
    }
    # above it by 0.036 (alpha 2.96) and by 0.36 (alpha 3.48): silent
    for (cs in list(list(bf(y ~ x), 3, 0),
                    list(bf(y ~ x, sigma ~ z), 25, 0.3))) {
      s <- skew_plain_say(cs[[1L]], skew_plain_data(cs[[2L]], k, cs[[3L]]))
      expect_null(c(s$w, s$m), info = lab)
      expect_identical(s$fit$cert$level, "certified", info = lab)
    }
  }
})

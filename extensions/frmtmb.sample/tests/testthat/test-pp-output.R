# posterior_predict(output = ) and predict(output = ) on draws: brms
# 2.24.0's outputs (brms#1857, #1923). Each comparison hands brms's own
# posterior_predict.brmsprep() a prep built from frmtmb's per-draw
# distributional parameters, so a difference is one of the output and
# never of the estimates. The same comparison was run over every core
# family; these are the cases that pin each mechanism.

# `quiet = FALSE` lets a warning of the fit itself reach the test; the
# sampler's short run warns on every fit
ppo_fit_draws <- function(form, family, data, quiet = TRUE) {
  skip_sampler()
  fit_call <- function() {
    suppressMessages(frm(if (inherits(form, "formula")) bf(form) else form,
                         family = family, data = data))
  }
  fit <- if (quiet) suppressWarnings(fit_call()) else fit_call()
  ds <- suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 1, iter = 46, warmup = 40, refresh = 0,
               seed = 7)))
  list(fit = fit, ds = ds, data = data)
}

ppo_data <- function(f) {
  set.seed(20261203)
  d <- data.frame(x = stats::runif(30, -1, 1))
  d$tr <- sample(5:12, 30, TRUE)
  f(d)
}

# brms's prep at frmtmb's per-draw parameters
ppo_prep <- function(cs, bfam, lb = NULL, ub = NULL) {
  ds <- cs$ds
  S <- nrow(ds$draws)
  n <- nrow(cs$data)
  idx <- frmtmb.sample:::draws_index(ds)
  dps <- lapply(seq_len(S), function(k) {
    eval_dpars(frmtmb.sample:::draws_fit_at(ds, k, idx))[[1L]]
  })
  nms <- names(dps[[1L]])
  prep <- structure(list(ndraws = S, nobs = n), class = "brmsprep")
  prep$dpars <- lapply(stats::setNames(nms, nms), function(dn) {
    t(vapply(dps, function(dp) rep_len(as.numeric(dp[[dn]]), n),
             numeric(n)))
  })
  prep$family <- brms::brmsfamily(bfam)
  prep$family$fun <- prep$family$family
  prep$data <- list(Y = cs$data$y, trials = cs$data$tr,
                    lb = if (!is.null(lb)) rep(lb, n),
                    ub = if (!is.null(ub)) rep(ub, n))
  prep
}

skip_unless_brms_224 <- function() {
  skip_if_not_installed("brms")
  skip_if(utils::packageVersion("brms") < "2.24.0",
          "brms's output argument is new in 2.24.0")
}

ppo_variants <- list(
  list(output = "probability"),
  list(output = "probability", lower.tail = FALSE, log.p = TRUE),
  list(output = "density"),
  list(output = "density", q = 2, log = TRUE),
  list(output = "quantile", p = 0.3),
  list(output = "quantile", p = 0.2, lower.tail = FALSE),
  list(output = "pit")
)

ppo_against_brms <- function(cs, bfam, lb = NULL, ub = NULL) {
  prep <- ppo_prep(cs, bfam, lb, ub)
  for (v in ppo_variants) {
    set.seed(11)
    a <- do.call(posterior_predict, c(list(cs$ds), v))
    set.seed(11)
    b <- do.call(utils::getFromNamespace("posterior_predict.brmsprep",
                                         "brms"), c(list(prep), v))
    # the quantile of a continuous response is found by bisection to
    # within an ulp or two of the computed CDF's own root
    expect_equal(unname(a), unname(b), tolerance = 1e-10,
                 label = paste(bfam, paste(names(v), v, collapse = " ")))
  }
}

test_that("posterior_predict()'s outputs are brms 2.24.0's", {
  skip_unless_brms_224()
  cs <- ppo_fit_draws(y ~ x, gaussian(), ppo_data(function(d) {
    d$y <- stats::rnorm(30, 1 + d$x, 1)
    d
  }))
  ppo_against_brms(cs, "gaussian")
  cs <- ppo_fit_draws(y ~ x, negbinomial(), ppo_data(function(d) {
    d$y <- stats::rnbinom(30, mu = exp(1 + d$x), size = 3)
    d
  }))
  ppo_against_brms(cs, "negbinomial")
  cs <- ppo_fit_draws(y ~ x, hurdle_gamma(), ppo_data(function(d) {
    d$y <- ifelse(stats::runif(30) < 0.3, 0,
                  stats::rgamma(30, 3, 3 / exp(0.5 + d$x)))
    d
  }))
  ppo_against_brms(cs, "hurdle_gamma")
  # closed forms, as brms's pzero_one_inflated_beta() and betareg's
  # pxbeta()
  zo <- ppo_data(function(d) {
    u <- stats::runif(30)
    d$y <- ifelse(u < 0.1, 0, ifelse(u > 0.85, 1, stats::rbeta(30, 2, 3)))
    d
  })
  cs <- ppo_fit_draws(y ~ x, zero_one_inflated_beta(), zo)
  ppo_against_brms(cs, "zero_one_inflated_beta")
  skip_if_not_installed("betareg")
  # data drawn from xbeta (phi 6, kappa 0.15). The beta with point masses
  # put in above is not xbeta data, and its fit ran along the ridge where
  # phi and kappa grow together to an end that rounding decided, with a
  # warning on some platforms. These 30 rows barely place phi and kappa
  # either (phi 89 with a standard error of about 2300), but their fit
  # stops at one interior point under ulp perturbations of y, without a
  # warning, which is what this comparison with brms needs
  xb <- ppo_data(function(d) {
    mx <- stats::plogis(0.2 + 0.6 * d$x)
    z <- stats::rbeta(30, mx * 6, (1 - mx) * 6)
    d$y <- pmin(pmax(1.3 * z - 0.15, 0), 1)
    d
  })
  cs <- ppo_fit_draws(y ~ x, xbeta(), xb, quiet = FALSE)
  ppo_against_brms(cs, "xbeta")
})

test_that("beta_binomial()'s outputs are brms 2.24.0's", {
  skip_unless_brms_224()
  # brms's pbeta_binomial() is extraDistr's
  skip_if_not_installed("extraDistr")
  cs <- ppo_fit_draws(y | trials(tr) ~ x, beta_binomial(),
                      ppo_data(function(d) {
                        d$y <- stats::rbinom(30, d$tr, stats::rbeta(30, 3, 3))
                        d
                      }))
  ppo_against_brms(cs, "beta_binomial")
})

test_that("a truncated count keeps its lower bound, as brms 2.24.0", {
  skip_unless_brms_224()
  dd <- ppo_data(function(d) {
    y <- stats::rpois(200, exp(1.3))
    d$y <- y[y >= 2 & y <= 8][1:30]
    d
  })
  cs <- ppo_fit_draws(y | trunc(lb = 2, ub = 8) ~ x, poisson(), dd)
  ppo_against_brms(cs, "poisson", lb = 2, ub = 8)
  # every draw's window holds all of its mass, lb included
  tot <- Reduce(`+`, lapply(2:8, function(k) {
    posterior_predict(cs$ds, output = "density", q = k)
  }))
  expect_equal(unname(tot), matrix(1, nrow(tot), ncol(tot)),
               tolerance = 1e-12)
  expect_true(all(posterior_predict(cs$ds, output = "quantile", p = 0) == 2))
  # below and above the window the CDF is 0 and 1. brms 2.24.0 returns
  # (F(q) - F(lb - 1)) / (F(ub) - F(lb - 1)) there, which leaves [0, 1]
  expect_true(all(posterior_predict(cs$ds, output = "probability",
                                    q = 0) == 0))
  expect_true(all(posterior_predict(cs$ds, output = "probability",
                                    q = 11) == 1))
})

test_that("posterior_predict() takes output in brms 2.24.0's position", {
  f <- names(formals(posterior_predict.frmtmb_draws))
  expect_identical(f[12:18], c("output", "q", "p", "cores", "lower.tail",
                               "log.p", "log"))
  skip_unless_brms_224()
  b <- names(formals(utils::getFromNamespace("posterior_predict.brmsfit",
                                             "brms")))
  k <- match("...", b) - 1L
  expect_identical(f[seq_len(k)], b[seq_len(k)])
})

test_that("a vector q is one value per row, where brms reads it per draw", {
  cs <- ppo_fit_draws(y ~ x, gaussian(), ppo_data(function(d) {
    d$y <- stats::rnorm(30, 1 + d$x, 1)
    d
  }))
  qv <- seq(-1, 3, length.out = 30)
  a <- posterior_predict(cs$ds, output = "probability", q = qv)
  b <- vapply(c(1L, 17L, 30L), function(i) {
    posterior_predict(cs$ds, output = "probability", q = qv[i])[, i]
  }, numeric(nrow(a)))
  expect_identical(unname(a[, c(1L, 17L, 30L)]), unname(b))
  expect_error(posterior_predict(cs$ds, output = "density", q = 1:2),
               "one value per predicted row")
})

test_that("a count's PIT is randomized, one uniform per row", {
  cs <- ppo_fit_draws(y ~ x, poisson(), ppo_data(function(d) {
    d$y <- stats::rpois(30, exp(1 + d$x))
    d
  }))
  set.seed(3)
  pit <- posterior_predict(cs$ds, output = "pit")
  F1 <- posterior_predict(cs$ds, output = "probability", q = cs$data$y - 1)
  F0 <- posterior_predict(cs$ds, output = "probability")
  # F(y - 1) + v (F(y) - F(y - 1)), and v is shared by a row's draws
  w <- (pit - F1) / (F0 - F1)
  expect_true(all(w >= 0 & w <= 1))
  expect_true(all(apply(w, 2L, function(col) diff(range(col))) <
                    1e-9 * max(abs(w))))
  set.seed(3)
  expect_identical(posterior_predict(cs$ds, output = "pit"), pit)
})

test_that("an output is refused where it cannot be given, and only there", {
  cs <- ppo_fit_draws(y ~ x, tweedie(), ppo_data(function(d) {
    d$y <- ifelse(stats::runif(30) < 0.3, 0, stats::rgamma(30, 2, 2))
    d
  }))
  expect_error(posterior_predict(cs$ds, output = "probability"),
               "frmtmb has no CDF for it")
  expect_true(all(posterior_predict(cs$ds, output = "density") > 0))
  expect_error(posterior_predict(cs$ds, q = 0.5), "read only when output")
  expect_error(posterior_predict(cs$ds, output = "quantile"),
               "Argument 'p' must be specified", fixed = TRUE)
  # a rowwise mixture whose components have CDFs is answered, where
  # brms refuses every mixture; the quantile inverts the CDF
  set.seed(20261203)
  dm <- data.frame(y = c(stats::rnorm(30, -2), stats::rnorm(30, 2)))
  cm <- ppo_fit_draws(y ~ 1, mixture(gaussian(), gaussian()), dm)
  qm <- posterior_predict(cm$ds, output = "quantile", p = 0.4)
  back <- vapply(seq_len(nrow(qm)), function(s) {
    posterior_predict(cm$ds, output = "probability", q = qm[s, 1L],
                      draw_ids = s)[1L, 1L]
  }, 0)
  expect_equal(back, rep(0.4, nrow(qm)), tolerance = 1e-10)
})

test_that("the joint draw of a rescor model is refused, one response not", {
  set.seed(20261203)
  d <- data.frame(x = stats::rnorm(40))
  d$y1 <- d$x + stats::rnorm(40)
  d$y2 <- 0.5 * d$x + stats::rnorm(40)
  cs <- ppo_fit_draws(mvbf(bf(y1 ~ x), bf(y2 ~ x), rescor = TRUE),
                      gaussian(), d)
  expect_error(posterior_predict(cs$ds, output = "probability"),
               "set_rescor\\(TRUE\\)")
  p1 <- posterior_predict(cs$ds, output = "probability", resp = "y1")
  expect_true(all(p1 > 0 & p1 < 1))
})

test_that("an ordinal CDF sums the category probabilities", {
  set.seed(20261203)
  d <- data.frame(x = stats::rnorm(50))
  d$y <- ordered(cut(d$x + stats::rlogis(50), c(-Inf, -1, 0.5, Inf),
                     labels = c("lo", "mid", "hi")))
  cs <- ppo_fit_draws(y ~ x, cumulative(), d)
  ep <- posterior_epred(cs$ds)
  pr <- posterior_predict(cs$ds, output = "probability")
  yi <- as.integer(d$y)
  ref <- t(vapply(seq_len(nrow(pr)), function(s) {
    vapply(seq_len(50), function(i) sum(ep[s, i, seq_len(yi[i])]), 0)
  }, numeric(50)))
  expect_equal(unname(pr), unname(ref), tolerance = 1e-12)
  qq <- posterior_predict(cs$ds, output = "quantile", p = 0.5)
  ref_q <- t(vapply(seq_len(nrow(pr)), function(s) {
    vapply(seq_len(50), function(i) which(cumsum(ep[s, i, ]) >= 0.5)[1L], 0)
  }, numeric(50)))
  expect_identical(unname(qq), unname(ref_q))
})

test_that("predict() summarizes an output, and its p reaches it", {
  cs <- ppo_fit_draws(y ~ x, gaussian(), ppo_data(function(d) {
    d$y <- stats::rnorm(30, 1 + d$x, 1)
    d
  }))
  s <- predict(cs$ds, output = "quantile", p = 0.5)
  pq <- posterior_predict(cs$ds, output = "quantile", p = 0.5)
  expect_equal(unname(s[, "Estimate"]), unname(colMeans(pq)))
  expect_identical(predict(cs$ds, output = "density", summary = FALSE),
                   posterior_predict(cs$ds, output = "density"))
})

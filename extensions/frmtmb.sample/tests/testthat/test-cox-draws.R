# A cox() baseline on the sampler (dev/moparity-findings.md, item 4).
# On 0.69.0 (rellib-r7) the baseline was sampled in the fit's softmax
# coordinates with no density on them: on seed 2 of
# dev/moparity-cox-sample.R two coordinates ran to -3e11 and -9e12, with
# 239 divergences and R-hat 3.07. It is now sampled in softmax
# coordinates under brms's dirichlet(1) and reported as brms's sbhaz[k];
# the same script compares the draws with brms 2.23.0's.
#
# cox() is in frmtmb.survival, a Suggests of this package, so each test
# skips without it; the check workflow installs it from the checkout.

cox_draws_data <- function() {
  set.seed(2)
  n <- 300
  x <- rnorm(n)
  tt <- stats::rexp(n, exp(-0.5 + 0.7 * x))
  ct <- stats::rexp(n, 0.2)
  data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)
}

test_that("a cox() baseline is drawn as brms's sbhaz weights", {
  skip_if_not_installed("frmtmb.survival")
  skip_on_cran()
  skip_sampler()
  fit <- frm(bf(time | cens(cens) ~ x), family = frmtmb.survival::cox(),
             data = cox_draws_data())
  ds <- allow_warnings(suppressMessages(frm_sample(
    fit, chains = 2, iter = 600, seed = 1, refresh = 0)),
    "Effective Samples Size")
  nm <- paste0("sbhaz[", 1:5, "]")
  expect_true(all(nm %in% variables(ds)))
  expect_false(any(grepl("^sbhaz_raw", variables(ds))))
  W <- as.matrix(ds, variable = nm)
  expect_lt(max(abs(rowSums(W) - 1)) / max(W), 1e-12)
  # every weight is interior under dirichlet(1), as in brms, where the
  # fit puts some at 0
  expect_gt(min(colMeans(W)), 0.01 * max(colMeans(W)))
  cb <- frmtmb.survival::cox_baseline(fit)
  expect_lt(min(cb), 1e-6 * max(cb))
  sp <- rstan::get_sampler_params(ds$stanfit, inc_warmup = FALSE)
  expect_identical(sum(vapply(sp, function(x) sum(x[, "divergent__"]), 0)),
                   0)
  # the draws go back to the model in the fit's chart: the baseline of
  # a draw read through cox_baseline() is the draw's own weights
  im <- frmtmb.sample:::draws_internal_matrix(ds)
  z <- im[1, grep("^sbhaz", colnames(im))[1:4]]
  expect_equal(unname(frmtmb:::mo_simplex(unname(z))), unname(W[1, ]))
})

test_that("a sbhaz prior replaces dirichlet(1) on the baseline", {
  skip_if_not_installed("frmtmb.survival")
  fit <- frm(bf(time | cens(cens) ~ x), family = frmtmb.survival::cox(),
             data = cox_draws_data())
  pr <- set_prior("dirichlet(c(5, 1, 1, 1, 1))", class = "sbhaz")
  ent <- frmtmb::resolve_prior_input(fit, pr)$entries
  expect_identical(ent[[1L]]$comp, "sbhaz_raw")
  se <- frmtmb.sample:::mo_sample_entries(ent)
  expect_identical(se[[1L]]$dist$chart, "softmax")
  expect_null(frmtmb.sample:::mo_simplex_nlp(fit, se))
})

# brms 2.24.0 keeps the baseline basis of the fit for log_lik(), loo()
# and kfold() on newdata, for nl formulas too (#1898); brms 2.23.0 built
# it again from newdata on an nl model. Here a subset of the fitted rows
# is read off the fitted columns, which the fit's own basis made, and
# other rows are refused, so no path builds the knots again. This held
# on 0.86.0 as well (dev/cox-findings.md, item 2). The draws are built
# by hand around the ML estimates, as in test-loo-newdata-subset.R.
test_that("log_lik() of fitted rows keeps the fit's baseline knots", {
  skip_if_not_installed("frmtmb.survival")
  set.seed(1234)
  # brms 2.24.0's design for #1898: censoring far past the last event
  dd <- data.frame(time = c(stats::rexp(80), rep(1000, 20)),
                   cens = c(rep(0, 80), rep(1, 20)), x = stats::rnorm(100))
  forms <- list(
    bf(time | cens(cens) + bhaz(df = 8) ~ x),
    bf(time | cens(cens) + bhaz(df = 8) ~ a0 + a1 * x, a0 ~ 1, a1 ~ 1,
       nl = TRUE))
  for (fo in forms) {
    fit <- frm(fo, family = frmtmb.survival::cox(), data = dd)
    tpl <- fit$frame[["par_template"]]
    est <- unlist(lapply(names(tpl), function(cp) fit$estimates[[cp]]))
    lab <- frmtmb::brms_par_labels(fit)
    set.seed(1)
    M <- matrix(rep(est, each = 6L) + stats::rnorm(6L * length(est), 0, 0.05),
                6L, dimnames = list(NULL, lab))
    M <- cbind(frmtmb.sample:::draws_to_natural(M, fit), lp__ = 0)
    ds <- structure(list(stanfit = NULL, draws = M, fit = fit,
                         data = fit$data), class = "frmtmb_draws")
    ll <- unclass(log_lik(ds))
    av <- fit$frame$aterm_values$time
    s <- as.matrix(ds, variable = paste0("sbhaz[", 1:8, "]"))
    eta <- unclass(posterior_linpred(ds))
    # brms's log_lik_cox() on the fit's basis: an event adds log h(t),
    # every row loses H(t)
    hand <- function(Zb, Zc, rows) {
      ev <- dd$cens[rows] == 0
      mu <- exp(eta[, rows, drop = FALSE])
      h0 <- s %*% t(Zb)
      H0 <- s %*% t(Zc)
      sweep(log(h0 * mu), 2L, ev, `*`) - H0 * mu
    }
    for (rows in list(1:10, c(85, 3, 90), 61:100)) {
      info <- paste(deparse(fo[[1L]]), paste(range(rows), collapse = ".."))
      l1 <- unclass(log_lik(ds, newdata = dd[rows, ]))
      attr(l1, "chain_id") <- NULL
      expect_identical(unname(l1), unname(ll[, rows, drop = FALSE]),
                       info = info)
      ref <- hand(av$Zbhaz[rows, , drop = FALSE],
                  av$Zcbhaz[rows, , drop = FALSE], rows)
      expect_lte(max(abs(l1 - ref)), 64 * .Machine$double.eps *
                   max(abs(ref)))
      # the guard's condition: knots built again from these rows are
      # other knots (or none: three rows cannot carry eight basis
      # functions), so the comparison above can tell them apart
      own <- tryCatch(
        frm(fo, family = frmtmb.survival::cox(), data = dd[rows, ],
            dry_run = "frame")$aterm_values$time$bhaz_spec$internal,
        frmtmb_error = function(e) NULL)
      expect_false(identical(own, av$bhaz_spec$internal), info = info)
    }
    # rows the fit did not see (censored rows given as events) are
    # refused, not given a basis of their own
    nd <- dd[81:90, ]
    nd$cens <- 0
    expect_error(log_lik(ds, newdata = nd), "does not take newdata",
                 fixed = TRUE)
  }
})

# The default prior note on a baseline steps aside for a sbhaz row
# (punch round 1, m4). Seen to fail on the lane build before the fix,
# which took no prior to read the row from.
test_that("the sbhaz note is left out when a sbhaz row priors the baseline", {
  skip_if_not_installed("frmtmb.survival")
  fit <- frm(bf(time | cens(cens) ~ x), family = frmtmb.survival::cox(),
             data = cox_draws_data())
  hit <- function(n) any(grepl("sbhaz: dirichlet(1)", n, fixed = TRUE))
  expect_true(hit(frmtmb.sample:::default_prior_notes(fit)))
  pr <- set_prior("dirichlet(2)", class = "sbhaz")
  expect_false(hit(frmtmb.sample:::default_prior_notes(fit, pr)))
})

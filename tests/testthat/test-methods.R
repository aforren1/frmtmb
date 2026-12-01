fit_sleep <- local({
  if (requireNamespace("lme4", quietly = TRUE)) {
    data(sleepstudy, package = "lme4", envir = environment())
    frm(bf(Reaction ~ Days + (Days | Subject)) + gaussian(),
           data = sleepstudy)
  } else {
    NULL
  }
})

test_that("accessor methods are consistent", {
  skip_if(is.null(fit_sleep))
  fit <- fit_sleep

  expect_identical(stats::nobs(fit), 180L)
  expect_s3_class(logLik(fit), "logLik")
  expect_identical(attr(logLik(fit), "df"), length(fit$opt$par))

  fe <- fixef_by_dpar(fit)
  expect_named(fe, c("mu", "sigma"))
  expect_named(fe$mu, c("(Intercept)", "Days"))

  V <- vcov(fit)
  # brms's population-level block since item 2.6f: sigma has no formula
  # here, so it is a distributional parameter and not a coefficient
  expect_identical(dim(V), c(2L, 2L))
  expect_identical(rownames(V), c("Intercept", "Days"))
  expect_true(isSymmetric(V, tol = 1e-8))
  expect_true(all(diag(V) > 0))

  re <- ranef(fit)
  expect_length(re, 1)
  expect_identical(dim(re[[1]]), c(18L, 4L, 2L))

  # brms's structure: keyed by grouping factor, then the residual SD
  vc <- VarCorr(fit)
  expect_named(vc, c("Subject", "residual__"))
  expect_named(vc$Subject, c("sd", "cor", "cov"))
  expect_identical(dim(vc$Subject$sd), c(2L, 4L))
  expect_identical(dim(vc$Subject$cor), c(2L, 4L, 2L))
  expect_identical(dim(varcorr_matrices(fit)[[1]]), c(2L, 2L))

  expect_identical(family(fit)$family, "gaussian")
  expect_s3_class(formula(fit), "formula")
})

test_that("predict/fitted/residuals invariants hold", {
  skip_if(is.null(fit_sleep))
  fit <- fit_sleep

  mu <- frm_linpred(fit, type = "response")
  expect_length(mu, stats::nobs(fit))
  # brms leaves the summary matrix's row dimnames NULL, so the
  # Estimate column is unnamed where frm_linpred() keeps the data's
  # row names; the values are the same numbers
  expect_identical(unname(mu), unname(fitted(fit)[, "Estimate"]))
  expect_identical(frm_linpred(fit, type = "link"), mu)  # identity link

  sig <- frm_linpred(fit, type = "response", dpar = "sigma")
  expect_true(all(sig > 0))
  expect_lt(stats::sd(sig), 1e-10)  # intercept-only sigma is constant

  r <- residuals(fit)[, "Estimate"]
  expect_equal(r, fit$frame$y$Reaction - fitted(fit)[, "Estimate"])
  rp <- residuals(fit, type = "pearson")[, "Estimate"]
  expect_equal(unname(rp), unname(r / sig), tolerance = 1e-10)
})

test_that("print and summary run without error", {
  skip_if(is.null(fit_sleep))
  expect_output(print(fit_sleep), "Regression Coefficients:")
  s <- summary(fit_sleep)
  expect_s3_class(s, "summary.frmtmb_fit")
  expect_output(print(s), "Multilevel Hyperparameters:")
  expect_named(s$coefficients, c("mu", "sigma"))
  expect_identical(rownames(s$fixed), c("Intercept", "Days"))
})

test_that("start values are validated", {
  skip_if(is.null(fit_sleep))
  data(sleepstudy, package = "lme4", envir = environment())
  expect_error(frm(bf(Reaction ~ Days) + gaussian(), sleepstudy,
                      start = list(bogus = 1)),
               "Unknown start component")
  expect_error(frm(bf(Reaction ~ Days) + gaussian(), sleepstudy,
                      start = list(beta = 1)),
               "length")
})

# --- every ranef() block is addressable -------------------------------
# 0.52.0 re-keyed ranef() by the GROUPING FACTOR, which is brms's and
# lme4's key and stays. A nonlinear model with (1 | id) on three
# parameters then has three entries all called "id", and [["id"]]
# reached the first one silently. The key now also takes the block
# label, and the bare factor name is refused rather than answered wrong.

ranef_multi_fit <- function() {
  set.seed(9)
  w <- seq(1, 6, by = 0.5)
  d <- do.call(rbind, lapply(1:10, function(i) {
    data.frame(id = i, group = i %% 2, w = w, logw = log(w),
               I = rexp(length(w), rate = 1 / exp(1.2 - 1.5 * log(w))))
  }))
  d$id <- factor(d$id)
  frm(bf(I ~ apo - chi * logw, apo ~ 1 + (1 | id),
         chi ~ 1 + group + (1 | id), nl = TRUE),
      family = exponential(link = "log"), data = d)
}

test_that("blocks sharing a grouping factor are addressed by their term label",
          {
  fit <- ranef_multi_fit()
  re <- ranef(fit)
  # one entry for the factor, as brms and lme4 give it, with both blocks'
  # columns
  expect_named(re, "id")
  expect_identical(dimnames(re$id)[[3]], c("apo_Intercept", "chi_Intercept"))
  expect_identical(attr(re$id, "term"), c("apo: 1 | id", "chi: 1 | id"))
  # the label reaches its own block's columns, and they are different
  a <- re[["apo: 1 | id"]]
  c2 <- re[["chi: 1 | id"]]
  expect_equal(dim(a), c(10L, 4L, 1L))
  expect_false(isTRUE(all.equal(as.vector(a), as.vector(c2))))
  expect_identical(unname(a[, , 1]), unname(re$id[, , "apo_Intercept"]))
  expect_identical(unname(c2[, , 1]), unname(re$id[, , "chi_Intercept"]))
  # `$` takes the label too
  expect_identical(re$`chi: 1 | id`, c2)
})

test_that("blocks on one factor with other levels stay apart and refused", {
  # two blocks are kept apart only when their levels differ; with the
  # same levels the factor name answers with the merged matrix
  fit <- ranef_multi_fit()
  re <- ranef(fit)
  expect_identical(re[["id"]], re[[1]])
  st <- c("Estimate", "Est.Error", "Q2.5", "Q97.5")
  y <- structure(list(a = array(1, c(2, 4, 1),
                                dimnames = list(c("p", "q"), st, "u")),
                      b = array(2, c(3, 4, 1),
                                dimnames = list(c("p", "q", "r"), st, "v"))),
                 names = c("id", "id"))
  attr(y[[1]], "term") <- "1 | id"
  attr(y[[2]], "term") <- "sigma: 1 | id"
  re2 <- structure(ranef_merge_groups(y), class = "ranef_frmtmb")
  expect_named(re2, c("id", "id"))
  expect_error(re2[["id"]], "2 random-effect blocks on grouping factor 'id'")
  expect_error(re2$id, "Address a block by its term label")
  expect_identical(dimnames(re2[["sigma: 1 | id"]])[[3]], "v")
})

test_that("one block per factor keeps the 0.52.0 key, and gains the label", {
  set.seed(1)
  dd <- data.frame(x = stats::rnorm(100), g = factor(rep(1:10, 10)))
  dd$y <- stats::rnorm(100, 1 + 0.5 * dd$x +
                         stats::rnorm(10, 0, 0.8)[dd$g], 1)
  fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
  re <- ranef(fit)
  expect_equal(dim(re$g), c(10L, 4L, 1L))
  expect_identical(re[["g"]], re[[1]])
  expect_identical(re[["1 | g"]], re[[1]])
  # base `$` partial matching is not lost
  expect_identical(re$g, re[[1]])
  # a name that is neither is still NULL through `$`
  expect_null(re$nosuchfactor)
})

test_that("as.data.frame() and print() still index by position", {
  fit <- ranef_multi_fit()
  re <- ranef(fit)
  df <- as.data.frame(re)
  expect_equal(nrow(df), 20L)
  expect_setequal(unique(df$grp), c("apo: 1 | id", "chi: 1 | id"))
  expect_output(print(re), "apo: 1 \\| id")
})

# The multi-block case is not a nonlinear-model corner. Two ordinary
# spellings put two blocks on one grouping factor, and the ranef()
# refusal reaches all of them; only the nonlinear one was covered above.

ranef_two_block_data <- function(seed = 21, n = 200) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:20, n / 20)))
  d$y <- stats::rnorm(n, 1 + 0.5 * d$x +
                        stats::rnorm(20, 0, 0.8)[d$g], exp(0.2))
  d
}

test_that("two bars on one factor are two blocks, and || is one", {
  d <- ranef_two_block_data()
  fit2 <- suppressWarnings(frm(bf(y ~ x + (1 | g) + (0 + x | g)) + gaussian(),
                               data = d))
  re2 <- ranef(fit2)
  # brms's one g entry, with both blocks' columns
  expect_named(re2, "g")
  expect_identical(attr(re2$g, "term"), c("1 | g", "0 + x | g"))
  expect_identical(dimnames(re2$g)[[3]], c("Intercept", "x"))
  expect_identical(dimnames(re2[["1 | g"]])[[3]], "Intercept")
  expect_identical(dimnames(re2[["0 + x | g"]])[[3]], "x")

  # an uncorrelated slope is ONE block with independent sds, as in
  # brms, so its factor addresses it; it was lme4's two blocks, the
  # same model
  fit <- suppressWarnings(frm(bf(y ~ x + (1 + x || g)) + gaussian(), data = d))
  re <- ranef(fit)
  expect_named(re, "g")
  expect_identical(dimnames(re$g)[[3]], c("Intercept", "x"))
  expect_equal(unname(cbind(re$g[, 1, 1], re$g[, 1, 2])),
               unname(cbind(re2$g[, 1, 1], re2$g[, 1, 2])),
               tolerance = 1e-6)
})

test_that("a random effect on a second dpar puts two blocks on one factor", {
  d <- ranef_two_block_data()
  fit <- suppressWarnings(frm(bf(y ~ x + (1 | g), sigma ~ (1 | g)) +
                                gaussian(), data = d))
  re <- ranef(fit)
  expect_named(re, "g")
  # the dpar rides in the label, which is what tells the two apart
  expect_identical(attr(re$g, "term"), c("1 | g", "sigma: 1 | g"))
  expect_identical(dimnames(re$g)[[3]], c("Intercept", "sigma_Intercept"))
  expect_equal(dim(re[["sigma: 1 | g"]]), c(20L, 4L, 1L))
})

test_that("a CORRELATED slope is one block and still answers to the factor", {
  d <- ranef_two_block_data()
  fit <- suppressWarnings(frm(bf(y ~ x + (1 + x | g)) + gaussian(), data = d))
  re <- ranef(fit)
  expect_named(re, "g")
  expect_equal(dim(re$g), c(20L, 4L, 2L))
  expect_identical(re[["1 + x | g"]], re[[1]])
})

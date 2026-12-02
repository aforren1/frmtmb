# Two gp() terms on the same covariates share brms's label (R/gp-by.R
# gp_brms_terms()). brms 2.23.0 repairs the names with make.unique(sep =
# "__"): `y ~ gp(x1, k = 10) + gp(x1, k = 5)` has sdgp_gpx1, sdgp_gpx1__1,
# lscale_gpx1 and lscale_gpx1__1 (dev/gp-findings.md, 5006).

gpn_data <- function() {
  set.seed(5006)
  d <- data.frame(x1 = sort(stats::runif(60, 0, 10)))
  d$y <- sin(d$x1) + 0.2 * stats::rnorm(60)
  d
}

gpn_fit <- function(fo, d) {
  # an approximate field here can end at its basis's white limit: a message
  # where the ridge is proved level, else the warning, which is the only one
  # these fits may give
  warned <- character(0)
  fit <- allow_gp_basis(allow_warnings(
    withCallingHandlers(frm(fo, data = d, family = gaussian()),
      warning = function(w) warned <<- c(warned, class(w)[1L])),
    "spacing its basis resolves"))
  expect_true(all(warned == "frmtmb_gp_basis"))
  fit
}

test_that("two gp() terms on one covariate get brms's repaired names", {
  d <- gpn_data()
  ns <- asNamespace("frmtmb")
  fit <- gpn_fit(bf(y ~ gp(x1, k = 10) + gp(x1, k = 5)), d)
  e <- ns$gp_brms_terms(fit)
  expect_identical(vapply(e, function(t) t$sdgp, ""),
                   c("sdgp_gpx1", "sdgp_gpx1__1"))
  expect_identical(vapply(e, function(t) as.vector(t$lscale), ""),
                   c("lscale_gpx1", "lscale_gpx1__1"))
  # 0.84.0 stopped here with "Internal error: two parameters of this model
  # share the name 'sdgp_gpx1'"
  for (nm in c("sdgp_gpx1", "sdgp_gpx1__1")) {
    # a field at its basis's white limit has no standard error for sdgp
    h <- allow_warnings(hypothesis(fit, paste(nm, "> 0"), class = NULL),
                        "move along a direction the fit does not determine")
    expect_true(is.finite(h$hypothesis$Estimate))
  }
})

test_that("two exact gp() terms of one label are two terms", {
  d <- gpn_data()
  ns <- asNamespace("frmtmb")
  fit <- gpn_fit(bf(y ~ gp(x1) + gp(x1, cov = "matern32")), d)
  e <- ns$gp_brms_terms(fit)
  # each term holds its own block; gp_brms_values() reads sdgp, lscale per
  # term, frmtmb's internal order (brms's variables() reads all sdgp, then
  # all lscale, and so does frmtmb's)
  expect_length(e, 2L)
  expect_identical(vapply(e, function(t) length(t$blocks), 1L), c(1L, 1L))
  v <- ns$gp_brms_values(fit, fit$estimates$theta)
  expect_identical(names(v), c("sdgp_gpx1", "lscale_gpx1", "sdgp_gpx1__1",
                               "lscale_gpx1__1"))
  # brms puts the suffix of a z name after its index
  lab <- ns$brms_r_labels(fit)
  expect_true(all(c("zgp_gpx1[1]", "zgp_gpx1[1]__1") %in% lab))
})

# brms raises every refusal as a `brms_error`; frmtmb keeps the same
# contract with `frmtmb_error` (?frmtmb::frmtmb-conditions). A refusal
# that this package raises also carries its own subclass,
# `frmtmb_sample_error`, so a caller can catch every frmtmb refusal or
# only the refusals of this package. The census in
# test-conditions-census.R keeps every call site on the helpers; this
# asserts that a real refusal arrives with the classes.

test_that("a frmtmb.sample refusal is caught as a frmtmb_error", {
  d <- data.frame(y = c(1, 2, 3))
  refuse <- function() {
    frm_sample(y ~ 1, data = d, priors = NULL)
  }
  e <- tryCatch(refuse(), frmtmb_error = function(e) e)
  expect_identical(class(e), c("frmtmb_sample_error", "frmtmb_error", "error",
                               "condition"))
  expect_match(conditionMessage(e), "takes `prior`, not `priors`", fixed = TRUE)
  # and by its own subclass alone
  expect_s3_class(tryCatch(refuse(), frmtmb_sample_error = function(e) e),
                  "frmtmb_sample_error")
})

test_that("the refusals this package writes carry the subclass", {
  # an argument refused by frm_match_arg(), and a refusal this package
  # wrote that another package raises, which is the case the subclass
  # used to miss
  cases <- list(
    criterion = quote(loo_compare(structure(list(), class = "frmtmb_draws"),
                  structure(list(), class = "frmtmb_draws"),
                  criterion = "bogus")),
    prefix = quote(pp_check(structure(list(), class = "frmtmb_draws"),
               prefix = "bogus")))
  n <- 0L
  for (nm in names(cases)) {
    e <- tryCatch(eval(cases[[nm]]), error = identity)
    expect_identical(class(e)[1:3], c("frmtmb_sample_error", "frmtmb_error",
                                      "error"), label = nm)
    n <- n + 1L
  }
  # the loop asserted once per case, not over nothing
  expect_identical(n, 2L)
})


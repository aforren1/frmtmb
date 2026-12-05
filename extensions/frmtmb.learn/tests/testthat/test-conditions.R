# Each extension has a file like this one, made by one script.
#
# brms raises every refusal as a `brms_error`; frmtmb keeps the same
# contract with `frmtmb_error` (?frmtmb::frmtmb-conditions). A refusal
# that this package raises also carries its own subclass,
# `frmtmb_learn_error`, so a caller can catch every frmtmb refusal or
# only the refusals of this package. The census in
# test-conditions-census.R keeps every call site on the helpers; this
# asserts that a real refusal arrives with the classes.

test_that("a frmtmb.learn refusal is caught as a frmtmb_error", {
  refuse <- function() {
    bandit4arm2_kalman_filter(subject = 1, sigma_o = -1)
  }
  e <- tryCatch(refuse(), frmtmb_error = function(e) e)
  expect_identical(class(e), c("frmtmb_learn_error", "frmtmb_error", "error",
                               "condition"))
  expect_match(conditionMessage(e), "observation noise", fixed = TRUE)
  # and by its own subclass alone
  expect_s3_class(tryCatch(refuse(), frmtmb_learn_error = function(e) e),
                  "frmtmb_learn_error")
})

test_that("the refusals this package writes carry the subclass", {
  # an argument refused by frm_match_arg(), and a refusal this package
  # wrote that another package raises, which is the case the subclass
  # used to miss
  cases <- list(
    task = quote(frm_task_design(task = "bogus")),
    split = quote(bandit2arm_dual(subject = id, split = "bogus")),
    task_simulate_nonfamily = quote(frm_task_simulate(1, data.frame(x = 1))),
    rlddm_pending_bound = quote(rlddm(subject = id)$links$ndt$linkinv(0)))
  n <- 0L
  for (nm in names(cases)) {
    e <- tryCatch(eval(cases[[nm]]), error = identity)
    expect_identical(class(e)[1:3], c("frmtmb_learn_error", "frmtmb_error",
                                      "error"), label = nm)
    n <- n + 1L
  }
  # the loop asserted once per case, not over nothing
  expect_identical(n, 4L)
})


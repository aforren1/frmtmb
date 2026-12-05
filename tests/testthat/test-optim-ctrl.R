# optimizer = "optim" runs L-BFGS-B, and an optCtrl name L-BFGS-B does
# not read is refused by name. Through the round of 2026-12-03 every
# name but maxit, factr, pgtol, trace and REPORT was dropped in silence:
# method = "BFGS" with reltol = 1e-14 gave the default fit bit for bit.

test_that("optim's names that L-BFGS-B does not read are refused", {
  for (nm in c("method", "reltol", "abstol", "type", "rel.tol")) {
    ctl <- stats::setNames(list(1), nm)
    expect_error(frmtmb_control(optimizer = "optim", optCtrl = ctl),
                 paste0("does not read optCtrl `", nm, "`"), fixed = TRUE,
                 class = "frmtmb_error")
  }
  # a list edited after the constructor is refused at the fit
  set.seed(2)
  d <- data.frame(x = stats::rnorm(80))
  d$y <- stats::rpois(80, exp(0.3 + 0.4 * d$x))
  ctl <- frmtmb_control(optimizer = "optim")
  ctl$optCtrl$method <- "BFGS"
  expect_error(frm(bf(y ~ x), family = poisson(), data = d, control = ctl),
               "does not read optCtrl `method`", fixed = TRUE)
})

test_that("L-BFGS-B's own names reach it, and the defaults still fit", {
  set.seed(2)
  d <- data.frame(x = stats::rnorm(80))
  d$y <- stats::rpois(80, exp(0.3 + 0.4 * d$x))
  g <- stats::glm(y ~ x, family = poisson, data = d,
                  control = stats::glm.control(epsilon = 1e-14))
  fit <- function(oc) {
    ctl <- if (is.null(oc)) frmtmb_control(optimizer = "optim") else
      frmtmb_control(optimizer = "optim", optCtrl = oc)
    frm(bf(y ~ x), family = poisson(), data = d, control = ctl)
  }
  err <- function(f) max(abs(fixef(f)[, "Estimate"] / stats::coef(g) - 1))
  f0 <- fit(NULL)
  # the default control's nlminb names are accepted: iter.max is maxit
  expect_lt(err(f0), 1e-4)
  # a loose factr is read: it stops farther from glm()'s optimum
  f1 <- fit(list(factr = 1e13, maxit = 1000, lmm = 7))
  expect_gt(err(f1), err(f0))
  # iter.max = 1 is read as maxit = 1, one iteration from the start,
  # where L-BFGS-B stops with NEW_X (20 of 20 ulp draws,
  # dev/misc-optim-warn.R)
  f2 <- allow_warnings(fit(list(iter.max = 1)),
                       "Optimizer did not report convergence",
                       require = "Optimizer did not report convergence")
  expect_gt(err(f2), err(f0))
})

test_that("allFit()'s optim names are the ones the refusal accepts", {
  # allFit() keeps optim_lbfgsb_names() of a fit's optCtrl; each kept
  # name must pass optim_lbfgsb_ctrl(), and a name it refuses must not
  # be kept
  ok <- frmtmb:::optim_lbfgsb_names()
  ctl <- stats::setNames(as.list(seq_along(ok)), ok)
  expect_setequal(names(frmtmb:::optim_lbfgsb_ctrl(ctl)),
                  setdiff(ok, c("iter.max", "eval.max")))
  expect_false("reltol" %in% ok)
  expect_error(frmtmb:::optim_lbfgsb_ctrl(c(ctl, list(reltol = 1e-8))),
               "does not read optCtrl `reltol`", fixed = TRUE)
})

test_that("the restart tolerance under optim reads factr, not reltol", {
  # L-BFGS-B does not read reltol, so a reltol that reached
  # restart_rel_tol() must not set the restart's tolerance
  rt <- frmtmb:::restart_rel_tol
  eps <- .Machine$double.eps
  expect_equal(rt("optim", list(factr = 1e9)), 1e9 * eps)
  expect_equal(rt("optim", list(reltol = 1e-3)), 1e7 * eps)
  # an optimizer function's reltol is still read
  expect_equal(rt(function(...) NULL, list(reltol = 1e-3)), 1e-3)
})

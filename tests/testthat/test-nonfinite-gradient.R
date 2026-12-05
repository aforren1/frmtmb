# check_convergence() at a reported optimum whose gradient is not
# finite. The gradient test compares a finite number with grad_tol, so
# such a fit used to pass in silence: lane ordmix's review found a
# three-component ordinal mixture that nlminb reported converged
# (X-convergence) with an infinite gradient and no warning
# (dev/ordmix-rev-probit-sat.R).

test_that("a non-finite gradient at the optimum warns, naming it", {
  set.seed(20261070)
  d <- data.frame(x = rnorm(60))
  d$y <- 1 + 0.5 * d$x + rnorm(60)
  fit <- frm(y ~ x, data = d, family = gaussian())
  # the fit as it is: a finite gradient, nothing to say
  expect_no_warning(frmtmb:::check_convergence(fit, fit$control))
  # the same fit, its gradient made infinite in the slope
  bad <- fit
  g0 <- fit$obj$gr
  bad$obj$gr <- function(p) {
    g <- g0(p)
    g[2] <- Inf
    g
  }
  expect_warning(frmtmb:::check_convergence(bad, fit$control),
                 "The gradient at the reported optimum is not finite (beta)",
                 fixed = TRUE)
  bad$obj$gr <- function(p) {
    g <- g0(p)
    g[1] <- NaN
    g
  }
  expect_warning(frmtmb:::check_convergence(bad, fit$control),
                 "is not finite", fixed = TRUE)
})

test_that("the three-component mixture the review found ends finite", {
  # the data of dev/ordmix-rev-probit-sat.R: the unused draws keep the
  # random stream where the review had it
  set.seed(20261005 + 31)
  n <- 400
  x <- rnorm(n)
  rnorm(n)
  sample(c("a", "b"), n, TRUE)
  rbinom(n, 1, 0.4)
  rlogis(n)
  runif(n)
  runif(n, 0.5, 2)
  cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
  lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
  d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))),
                  x = x)
  # On 0.68.1 the fit ended where the probit's log-odds had underflowed,
  # its gradient infinite, which the warning above was added for. With
  # the probit's logs read from pnorm(log.p = TRUE) the run went on to
  # sratio("cloglog")'s far tail, where the cloglog log-odds lost its
  # derivative below eta = -708, and died there (lane optima). Both
  # tails hold now: the degenerate first component is reported as
  # such, at a point with a finite gradient. A degenerate component
  # leaves the Hessian singular, so nlminb may also say "singular
  # convergence (7)": the ubuntu runners did, and so did 3 and 2 of 16
  # copies of these data with x moved by a few ulps, one count per BLAS,
  # each with a finite gradient (dev/ci691-mix3-probe.R).
  # The degenerate component is named in a warning or, where a jittered
  # start passed over it, in the step-start message, which is a message
  # since the user's decision of 2026-11-13. Where the run ends on the
  # degenerate component, some of its thresholds can be flat there too,
  # and then the standard-error check names them. Rounding in the
  # gradient decides which end: measured at -539.24592 with no such
  # threshold, and at -539.24588 and -539.24636 with two, all valid
  # (dev/ordinal-r87-mix3.R)
  said <- character(0)
  fit <- allow_warnings(
    withCallingHandlers(
      frm(bf(y ~ x), family = mixture(cumulative("probit"),
                                      sratio("cloglog"), acat()), data = d),
      frmtmb_mixture_step_start = function(m) {
        said <<- c(said, conditionMessage(m))
        invokeRestart("muffleMessage")
      },
      warning = function(w) said <<- c(said, conditionMessage(w))),
    c("mixture(cumulative, sratio, acat)",
      "Large maximum absolute gradient", "did not report convergence",
      "Standard errors are not available"))
  expect_true(any(grepl("mixture(cumulative, sratio, acat)", said,
                        fixed = TRUE)))
  expect_true(all(is.finite(fit$obj$gr(fit$opt$par))))
})

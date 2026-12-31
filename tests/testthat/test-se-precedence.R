# A verdict that names some parameters explains the standard errors of
# those parameters and of no others, so a second verdict on the same fit
# (a group sd's boundary message) is still given. Each draw perturbs the
# data by a few ulps, so the assertions hold on every rounding.

# The fit's warnings and messages, both muffled and recorded by class.
prec_conds <- function(expr) {
  w <- list()
  m <- list()
  val <- withCallingHandlers(expr,
    warning = function(x) {
      w[[length(w) + 1L]] <<- x
      invokeRestart("muffleWarning")
    },
    message = function(x) {
      m[[length(m) + 1L]] <<- x
      invokeRestart("muffleMessage")
    })
  list(value = val, w = w, m = m)
}
prec_has <- function(conds, cls) {
  any(vapply(conds, function(x) inherits(x, cls), NA))
}
# whether a certificate verdict of this reason was said, on its own or
# folded into the condition of a level that is not certified
prec_said <- function(conds, reason) {
  any(vapply(conds, function(x) reason %in% cert_reason(x), NA))
}
prec_text <- function(conds, txt) {
  any(vapply(conds, function(x) grepl(txt, conditionMessage(x), fixed = TRUE),
             NA))
}

test_that("the nonlinear alias warning leaves a group sd's boundary message", {
  skip_on_cran()
  # y ~ a + b + c * x with a ~ 1 + (1 | g): a and b enter only through
  # their sum, and the data have no group effect (seed 79, the first of
  # 77 to 96 whose fit without b gets the boundary message). Explaining
  # every lost parameter by the alias warning hid that message on 20 of
  # 20 draws
  set.seed(79)
  n <- 240
  d0 <- data.frame(x = runif(n, -1, 1), g = factor(sample(1:15, n, TRUE)))
  d0$y <- 2 - 0.7 * d0$x + rnorm(n, 0, 0.4)
  fa <- bf(y ~ a + b + c * x, a ~ 1 + (1 | g), b + c ~ 1, nl = TRUE)
  for (k in 1:20) {
    d <- d0
    d$x <- d0$x * (1 + 2e-15 * k)
    got <- prec_conds(frm(fa, data = d))
    # the alias warning, and no other warning: the alias's coefficients
    # are not warned about again. The group sd's boundary verdict is said
    # too, inside that warning, since the fit is not certified
    expect_length(got$w, 1L)
    expect_true(prec_text(got$w, "are not identified"))
    all <- c(got$w, got$m)
    expect_true(prec_said(all, "boundary"))
    expect_true(prec_text(all, "sd_g__a_Intercept"))
  }
})

test_that("a family's verdict on coi leaves a group sd's boundary message", {
  skip_on_cran()
  # zero_one_inflated_beta() with exact 0s and no 1: coi runs to 0, which
  # the family's fit-end check says. The group sd of mu is at 0 too;
  # explaining every lost parameter by the family's warning hid its
  # boundary message
  set.seed(1)
  n <- 300
  d0 <- data.frame(x = rnorm(n), g = factor(sample(1:12, n, TRUE)))
  m0 <- plogis(0.3 + 0.5 * d0$x)
  y <- pmin(pmax(rbeta(n, 4 * m0, 4 * (1 - m0)), 1e-6), 1 - 1e-6)
  y[sample(n, 30)] <- 0
  d0$y <- y
  for (k in 1:20) {
    d <- d0
    inner <- d0$y > 0
    d$y[inner] <- d0$y[inner] * (1 + 2e-15 * k)
    got <- prec_conds(frm(bf(y ~ x + (1 | g)), data = d,
                          family = zero_one_inflated_beta()))
    expect_true(prec_text(got$w, "coi goes to 0"))
    expect_true(prec_said(c(got$w, got$m), "boundary"))
    # the family's warning is the SE verdict; the SE check adds none of
    # its own
    expect_identical(got$value$cert$level, "edge")
    expect_true(prec_said(got$w, "zoi_coi"))
    expect_false(prec_said(got$w, "lost_se"))
    # the coefficient the verdict names gets no second warning
    expect_identical(got$value$cache$se_explained_named, "coi_(Intercept)")
  }
})

test_that("a family's warning leaves a stop short to its convergence warning", {
  # gen_extreme_value() with an identity xi run to its edge at -1 (seed
  # 621, 60 rows): the optimizer stops at false convergence, and the
  # convergence warning says the standard errors are those of the stop.
  # The family's edge warning used to replace that verdict, and the
  # standard-error check then dropped every standard error (the
  # intercept's NaN where the stop's is 0.109)
  rg <- function(n, m, s, k) m + s * (stats::rexp(n)^(-k) - 1) / k
  set.seed(621)
  y0 <- rg(60, 0, 1, -0.8)
  fam <- gen_extreme_value(link_xi = "identity")
  both <- 0L
  kept <- 0L
  for (k in 0:19) {
    d <- data.frame(y = y0 * (1 + 2e-15 * k))
    got <- prec_conds(frm(y ~ 1, family = fam, data = d))
    conv <- prec_has(got$w, "frmtmb_cert_short")
    edge <- prec_said(got$w, "gev_xi_edge")
    if (conv) {
      expect_identical(got$value$cache$se_explained, "convergence")
      # the stop's own inverse Hessian is not a covariance on some
      # roundings (every variance not positive on one draw of the ubuntu
      # runners), and then no standard error is shown, by that reason and
      # not a verdict's
      se <- fixef(got$value)[1L, "Est.Error"]
      if (is.finite(se)) {
        kept <- kept + 1L
      } else {
        expect_identical(unname(sdr_of(got$value)$se_lost["(Intercept)"]),
                         "nocurv", info = paste(k))
      }
    }
    both <- both + (conv && edge)
  }
  # the case is there on the draws, not only in principle
  expect_gt(both, 0L)
  expect_gt(kept, 0L)
})

test_that("a verdict explains only the parameters it records", {
  # se_explained_pars() reads what se_explain() recorded and the
  # separation's names; nothing else is dropped
  cache <- new.env(parent = emptyenv())
  fit <- list(cache = cache, frame = list())
  expect_identical(se_explained_pars(fit)$pars, character(0))
  se_explain(fit, c("a_(Intercept)", "b_(Intercept)"))
  se_explain(fit, "a_(Intercept)")
  cache$se_explained_sep <- "x"
  expect_setequal(se_explained_pars(fit)$pars,
                  c("x", "a_(Intercept)", "b_(Intercept)"))
  expect_null(se_explained_pars(fit)$family)
})

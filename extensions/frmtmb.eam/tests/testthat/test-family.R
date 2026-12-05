## The family as frmtmb sees it: does it tape, does it fit, does it
## recover, and does it refuse the things it cannot do.

test_that("check_custom_family() passes the wiener density", {
  set.seed(9)
  y <- stats::runif(60, 0.5, 2.0)
  expect_true(check_custom_family(
    wiener(max_ndt = 0.4), y = y,
    dpars = list(mu = rep(0.8, 60), bs = rep(1.4, 60),
                 ndt = rep(0.25, 60), bias = rep(0.45, 60)),
    aterms = list(vint1 = rep(0:1, 30))))
})

test_that("the AD gradient agrees with finite differences", {
  skip_if_not_installed("RTMB")
  skip_if_not_installed("numDeriv")
  tt <- c(0.35, 0.6, 0.9, 1.4, 2.6, 5.0)
  upv <- c(0, 1, 0, 1, 1, 0)
  lp <- function(p) sum(ddm_lpdf_both(tt - p[4], p[1], p[2], p[3], upv))
  # the points span normalized times on both sides of the blend band,
  # so the smooth switch itself is differentiated here
  pts <- list(c(0.8, 1.4, 0.5, 0.2), c(-1.2, 0.9, 0.35, 0.15),
              c(0.0, 2.4, 0.7, 0.30), c(2.5, 0.6, 0.45, 0.25),
              c(-0.3, 3.2, 0.2, 0.05))
  for (p in pts) {
    tp <- RTMB::MakeTape(lp, p)
    g_ad <- as.numeric(tp$jacobian(p))
    g_fd <- numDeriv::grad(lp, p)
    expect_equal(g_ad, g_fd, tolerance = 1e-7)
  }
})

test_that("a two-condition fit recovers the generating parameters", {
  skip_if_not_installed("RWiener")
  set.seed(404)
  cond <- rep(c(0, 1), each = 350)
  dat <- ddm_simulate(700, mu = 0.4 + 0.9 * cond, bs = 1.4, ndt = 0.28)
  dat$cond <- cond
  fit <- frm(bf(rt | vint(upper) ~ cond, bias = 0.5),
             family = wiener(), data = dat)
  e <- unlist(fixef_by_dpar(fit))
  ub <- min(dat$rt)
  ndt_hat <- ub / (1 + exp(-e[["ndt.(Intercept)"]]))

  # within the sampling noise of 700 trials: the boundary and the
  # non-decision time are the sharp ones, the drift intercept is loose
  expect_equal(exp(e[["bs.(Intercept)"]]), 1.4, tolerance = 0.06)
  expect_equal(ndt_hat, 0.28, tolerance = 0.02)
  expect_equal(e[["mu.cond"]], 0.9, tolerance = 0.15)
  expect_equal(e[["mu.(Intercept)"]], 0.4, tolerance = 0.25)

  # the data-bounded link keeps ndt strictly inside the support
  expect_lt(ndt_hat, ub)
  expect_gt(ndt_hat, 0)
  # fixing bias on the RESPONSE scale puts its linear predictor at 0
  expect_equal(unname(e[["bias.(Intercept)"]]), 0)

  # and the fitted log likelihood is RWiener's at the same parameters
  drift <- e[["mu.(Intercept)"]] + e[["mu.cond"]] * dat$cond
  ll_ref <- sum(mapply(function(q, up, v) {
    log(RWiener::dwiener(q, exp(e[["bs.(Intercept)"]]), ndt_hat, 0.5, v,
                         resp = if (up == 1) "upper" else "lower"))
  }, dat$rt, dat$upper, drift))
  expect_equal(as.numeric(logLik(fit)), ll_ref, tolerance = 1e-8)
})

test_that("the non-decision-time bound is found from the data", {
  skip_if_not_installed("RWiener")
  set.seed(12)
  dat <- ddm_simulate(200, mu = 0.9, bs = 1.3, ndt = 0.25)
  # no max_ndt argument: valid_y fills it in from min(rt)
  fit <- frm(bf(rt | vint(upper) ~ 1, bias = 0.5), family = wiener(),
             data = dat)
  e <- unlist(fixef_by_dpar(fit))
  ndt_hat <- min(dat$rt) / (1 + exp(-e[["ndt.(Intercept)"]]))
  expect_lt(ndt_hat, min(dat$rt))
  expect_equal(ndt_hat, 0.25, tolerance = 0.05)

  # and an explicit bound gives the same answer when it is the same bound
  fit2 <- frm(bf(rt | vint(upper) ~ 1, bias = 0.5),
              family = wiener(max_ndt = min(dat$rt)), data = dat)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(fit2)),
               tolerance = 1e-6)
})

test_that("the scaled-logit ndt link round-trips and keeps the support", {
  fam <- wiener(max_ndt = 0.5)
  lk <- fam$links[["ndt"]]
  v <- c(0.001, 0.05, 0.25, 0.45, 0.4999)
  expect_equal(lk$linkinv(lk$linkfun(v)), v, tolerance = 1e-10)
  eta <- c(-50, -5, 0, 5, 30)
  expect_true(all(lk$linkinv(eta) > 0))
  expect_true(all(lk$linkinv(eta) < 0.5))
  # the derivative agrees with a central difference
  h <- 1e-6
  expect_equal(lk$mu_eta(eta),
               (lk$linkinv(eta + h) - lk$linkinv(eta - h)) / (2 * h),
               tolerance = 1e-6)
  # a link used before frm() has seen data says so rather than
  # returning a silent NA
  expect_error(wiener()$links[["ndt"]]$linkinv(0),
               "bound is not set yet")
})

test_that("the missing decision indicator is refused, not ignored", {
  skip_if_not_installed("RWiener")
  set.seed(5)
  dat <- ddm_simulate(80, mu = 0.6, bs = 1.3, ndt = 0.2)
  # The refusal is now frmtmb's, by declaration:
  # required_aterms = list(c("dec", "vint1")) reads as "either of these
  # two spellings will do", and frame assembly enforces it BEFORE the
  # frame is built rather than after. Without it the density reads a
  # NULL and the log likelihood collapses to a sum over no rows.
  expect_error(frm(bf(rt ~ 1, bias = 0.5), family = wiener(), data = dat),
               "the density needs one of `dec` or `vint1`",
               class = "frmtmb_eam_error")
  # The message still points at a spelling the user can write, and it
  # is the brms one. What it no longer does is name the vint() form in
  # the example: a formula has to pick one spelling to be a formula,
  # and the alternative is named in the "one of" clause instead.
  expect_error(frm(bf(rt ~ 1, bias = 0.5), family = wiener(), data = dat),
               "rt | dec(<column>) ~", fixed = TRUE)
  expect_identical(wiener()[["required_aterms"]],
                   list(c("dec", "vint1")))
})

test_that("a decision indicator that is not 0/1 is refused", {
  skip_if_not_installed("RWiener")
  set.seed(5)
  dat <- ddm_simulate(80, mu = 0.6, bs = 1.3, ndt = 0.2)
  dat$bad <- dat$upper + 1
  expect_error(frm(bf(rt | vint(bad) ~ 1, bias = 0.5), family = wiener(),
                   data = dat),
               "must be 0 \\(lower boundary\\) or 1")
})

test_that("a non-decision-time bound at or above min(rt) is refused", {
  skip_if_not_installed("RWiener")
  set.seed(5)
  dat <- ddm_simulate(80, mu = 0.6, bs = 1.3, ndt = 0.2)
  expect_error(frm(bf(rt | vint(upper) ~ 1, bias = 0.5),
                   family = wiener(max_ndt = 5), data = dat),
               "above the smallest response time")
  expect_error(wiener(max_ndt = -1), "one positive finite number")
  # min(rt) itself is fine, and is what the default picks: the scaled
  # logit never reaches its bound at a finite linear predictor
  expect_no_error(frm(bf(rt | vint(upper) ~ 1, bias = 0.5),
                      family = wiener(max_ndt = min(dat$rt)), data = dat))
})

test_that("a non-positive response is refused", {
  set.seed(5)
  dat <- data.frame(rt = c(0.5, 0.7, -0.1), upper = c(1, 0, 1))
  expect_error(frm(bf(rt | vint(upper) ~ 1, bias = 0.5), family = wiener(),
                   data = dat),
               "strictly positive, finite response time")
})

test_that("the compat rows this package registers are present", {
  tb <- frm_compat("wiener")
  expect_true(nrow(tb) > 0)
  expect_true("vint()" %in% tb$feature_b)
  expect_equal(tb$status[tb$feature_b == "vint()"], "works")
  # censoring support turned this cell from refused to works; the
  # declared cdf
  # is the normalizer. test-wiener-cdf.R measures it.
  expect_equal(tb$status[tb$feature_b == "trunc()"], "works")
  expect_true("wiener" %in% frm_compat_features()$name)
})

test_that("a term a family does not accept reads refused, not untested", {
  # The declarations settle the cells nobody measured: a term outside a
  # family's accepts_aterms allow-list is refused BY NAME at frame
  # assembly, so `untested` was never the honest answer for it. The
  # converse is NOT derived: gddm x weights() is declared-accepted and
  # hand-written untested, and untested is right there until somebody
  # runs it.
  ft <- frm_compat_features()
  ats <- ft$name[ft$kind == "aterm"]
  for (fm in names(ddm_accepts)) {
    tb <- frm_compat(fm)
    other <- ifelse(tb$feature_a == fm, tb$feature_b, tb$feature_a)
    keep <- other %in% ats
    expect_equal(sum(keep), length(ats))
    # subset() and index() choose rows for every family and reach no
    # density, so no allow-list names them and core's compat table
    # reads them "works" for every family; core keeps that list
    unread <- keep & !(sub("[(][)]$", "", other) %in%
                         c(ddm_accepts[[fm]], frmtmb:::row_aterms))
    rows <- keep & sub("[(][)]$", "", other) %in% frmtmb:::row_aterms
    expect_equal(sum(rows), length(frmtmb:::row_aterms))
    expect_true(all(tb$status[rows] == "works"), info = fm)
    expect_true(all(tb$status[unread] == "refused"), info = fm)
  }
  # and a measured row keeps its own note rather than the derived
  # sentence, because the derivation defers to what is already refused
  tb <- frm_compat("rdm")
  note <- tb$note[ifelse(tb$feature_a == "rdm", tb$feature_b,
                         tb$feature_a) == "dec()"]
  expect_match(note, "a race of n accumulators needs a winner in 1..n",
               fixed = TRUE)
})

test_that("one boundary spelling at a time", {
  # Measured before exclusive_aterms existed: rt | dec(u) + vint(1 - u)
  # FITTED, with a log likelihood bit-identical to the dec()-only model.
  # ddm_indicator() reads dec and falls back to vint1, so the second
  # column travelled into the fit unread even when it contradicted the
  # first.
  set.seed(2)
  n <- 120
  dat <- data.frame(rt = 0.3 + stats::rexp(n, 3),
                    upper = stats::rbinom(n, 1, 0.6))
  err <- tryCatch(
    frm(bf(rt | dec(upper) + vint(1 - upper) ~ 1, bias = 0.5),
        family = wiener(), data = dat),
    error = conditionMessage)
  expect_match(err, "wiener: `dec` and `vint1` are spellings of the same",
               fixed = TRUE)
  expect_match(err, "Keep dec(<column>) and drop vint(<column>).",
               fixed = TRUE)
  # either alone is still accepted, and the two agree to the bit
  a <- frm(bf(rt | dec(upper) ~ 1, bias = 0.5), family = wiener(),
           data = dat)
  b <- frm(bf(rt | vint(upper) ~ 1, bias = 0.5), family = wiener(),
           data = dat)
  expect_identical(as.numeric(logLik(a)), as.numeric(logLik(b)))
})

test_that("gddm still reads dec() and vint() together", {
  # The reason exclusivity is opt-in rather than implied by an any-of
  # required_aterms group: here the two carry different data, the
  # boundary and the condition index.
  expect_length(gddm()[["exclusive_aterms"]], 0L)
  expect_identical(wiener()[["exclusive_aterms"]],
                   list(c("dec", "vint1")))
})

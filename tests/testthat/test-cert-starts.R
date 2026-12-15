# The start check of the certificate (R/cert-starts.R): its gate (the
# tier), the fit from a higher end (route B), the agreement of the
# starts, the admissible region, and the private random stream. Each test
# constructs the case it needs: a `start` in the basin of a lower maximum,
# a single start that cannot reach the fit's point, a region no end lies
# in. None rests on a start that happens to move on some rounding.

# sin(b x) on x over several periods: the likelihood in b has a maximum
# near the true b = 1 and lower ones near the other frequencies the
# design aliases; a start at b = 3 stops at one of those
sin_data <- function(k = 0) {
  set.seed(31)
  n <- 200
  d <- data.frame(x = seq(0, 10, length.out = n))
  d$y <- sin(d$x) + stats::rnorm(n, 0, 0.3)
  d$y <- d$y * (1 + 2e-15 * k)
  d
}
sin_body <- bf(y ~ sin(b * x), b ~ 1, nl = TRUE)

test_that("the tier is declared by families and blocks and read before the fit", {
  sp <- function(fo, fam = gaussian(), d = NULL) {
    set.seed(5)
    d <- d %||% data.frame(x = stats::rnorm(40), g = factor(rep(1:5, 8)))
    d$y <- exp(stats::rnorm(40))
    d$lo <- d$y / 2
    frm(fo, data = d, family = fam, dry_run = "objective")
  }
  expect_identical(cert_tier(sp(y ~ x)), "T1")
  # a censored or truncated row is the probability of a window, which the
  # theorem of T1 does not cover
  expect_identical(cert_tier(sp(y | cens("right") ~ x)), "T2")
  expect_identical(cert_tier(sp(y | trunc(lb = 0) ~ x)), "T2")
  # a family states its own tier; one built outside frmtmb that states
  # none is "U" (built in an environment off the package's namespace,
  # which the tests run in)
  dens <- function(y, dpars, aterms) {
    RTMB::dnorm(y, dpars[["mu"]], dpars[["sigma"]], log = TRUE)
  }
  mk <- function(tier = NULL) {
    e <- new.env(parent = globalenv())
    e$dens <- dens
    e$tier <- tier
    evalq(frmtmb::frmtmb_family("mygauss", dpars = c("mu", "sigma"),
                                links = list(mu = "identity",
                                             sigma = "log"),
                                lpdf = dens, tier = tier), e)
  }
  expect_identical(cert_family_tier(mk()), "U")
  expect_identical(cert_family_tier(mk("T3")), "T3")
  expect_identical(cert_family_tier(mk("T2")), "T2")
  expect_error(mk("T4"), "must be one of")
  expect_identical(cert_tier(sp(y ~ x, mk("T3"))), "T3")
  expect_identical(cert_tier(sp(y ~ x + (1 | g), mk("T2"))), "T2")
  # a structure's tier: a gp() field is declared T3
  expect_identical(cert_block_tier(list(covstruct = "gp")), "T3")
  expect_identical(cert_block_tier(list(covstruct = "us")), "T2")
  # the default count: 16 on T3, none elsewhere; a number runs it on T1
  # to T3; never on U or NC
  expect_identical(cert_starts_count(frmtmb_control(), "T3"), 16L)
  expect_identical(cert_starts_count(frmtmb_control(), "T2"), 0L)
  expect_identical(cert_starts_count(frmtmb_control(starts = 0), "T3"), 0L)
  expect_identical(cert_starts_count(frmtmb_control(starts = 4), "T1"), 4L)
  expect_identical(cert_starts_count(frmtmb_control(starts = 4), "U"), 0L)
  expect_identical(cert_starts_count(frmtmb_control(starts = 4), "NC"), 0L)
})

test_that("a family whose link is not its mu entry reads its tier at that link", {
  # an ordinal family's mu link is the identity on the latent scale and
  # its link reads the thresholds; the categorical and multinomial
  # families keep identity links because the softmax is in the density
  set.seed(3)
  n <- 60
  d <- data.frame(x = stats::rnorm(n), nt = 5L,
                  yo = factor(sample(1:4, n, TRUE), ordered = TRUE),
                  yf = factor(sample(c("a", "b", "c"), n, TRUE)))
  m <- t(stats::rmultinom(n, 5, c(0.3, 0.3, 0.4)))
  colnames(m) <- c("a", "b", "c")
  d$ym <- m
  tr <- function(fo, fam) {
    cert_tier(frm(fo, data = d, family = fam, dry_run = "objective"))
  }
  for (nm in c("cumulative", "sratio", "cratio")) {
    for (lk in c("logit", "probit", "cloglog")) {
      fam <- get(nm)(link = lk)
      expect_identical(tr(yo ~ x, fam), "T1", info = paste(nm, lk))
    }
    expect_identical(tr(yo ~ x, get(nm)(link = "cauchit")), "T2",
                     info = paste(nm, "cauchit"))
  }
  expect_identical(tr(yo ~ x, acat(link = "logit")), "T1")
  expect_identical(tr(yo ~ x, acat(link = "probit")), "T2")
  expect_identical(tr(yf ~ x, categorical()), "T1")
  expect_identical(tr(ym | trials(nt) ~ x, multinomial()), "T1")
  # a mixture is named for its components and reads U, a random slope
  # or not
  d$g <- factor(rep(1:6, length.out = n))
  expect_identical(tr(yo ~ x + (1 + x | g),
                      mixture(cumulative(), cumulative())), "U")
})

test_that("a registered block declares its tier and region", {
  local_frmtmb_registries()
  lp <- function(b, theta, blk) sum(stats::dnorm(b, 0, exp(theta[1]),
                                                 log = TRUE))
  vc <- function(theta, blk) {
    matrix(exp(2 * theta[1]), 1, 1, dimnames = list(blk[["cnms"]],
                                                    blk[["cnms"]]))
  }
  frmtmb_register_covstruct("xone", lpdf = lp, vcov = vc, npar = 1L,
                            sd_idx = 1L, tier = "T3",
                            admissible = function(theta, blk) TRUE)
  expect_identical(cert_block_tier(list(covstruct = "xone")), "T3")
  # a block that states "U" makes the fit's tier "U", as a family does,
  # so no start check runs on it
  frmtmb_register_covstruct("xu", lpdf = lp, vcov = vc, npar = 1L,
                            sd_idx = 1L, tier = "U")
  set.seed(5)
  d <- data.frame(x = stats::rnorm(40), g = factor(rep(1:5, 8)))
  d$y <- stats::rnorm(40)
  sp <- frm(y ~ x + (1 | g), data = d, dry_run = "objective")
  expect_false(identical(cert_tier(sp), "U"))
  sp$frame$re_blocks[[1L]]$covstruct <- "xu"
  expect_identical(cert_tier(sp), "U")
  expect_error(frmtmb_register_covstruct("xtwo", lpdf = lp, vcov = vc,
                                         npar = 1L, tier = "T1"),
               "must be one of")
})

test_that("a higher end is refitted and that fit is reported", {
  d <- sin_data()
  st <- list(beta = c("b_(Intercept)" = 3))
  conds <- list()
  fit <- withCallingHandlers(
    frm(sin_body, data = d, start = st),
    warning = function(w) {
      conds[[length(conds) + 1L]] <<- w
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      conds[[length(conds) + 1L]] <<- m
      invokeRestart("muffleMessage")
    })
  ev <- fit$cert$evidence$starts
  expect_identical(ev$k, 16L)
  expect_true(ev$moved)
  expect_identical(ev$refit, "kept")
  # the fit from the user's start, in the basin of a lower maximum, is
  # far below the fit reported
  off <- frm(sin_body, data = d, start = st,
             control = frmtmb_control(starts = 0))
  expect_null(off$cert$evidence$starts)
  expect_identical(off$cert$scope$means, "local")
  expect_gt(as.numeric(logLik(fit)) - as.numeric(logLik(off)), 1)
  expect_lt(abs(unname(fixef(fit)[1]) - 1), 0.1)
  expect_true(has_reason(conds, "starts_moved"))
  expect_true(any(vapply(conds, inherits, NA, "frmtmb_cert_moved")))
  expect_false(any(vapply(conds, inherits, NA, "warning")))
  expect_identical(fit$cert$scope$means, "searched")
  expect_true("starts" %in% fit$cert$scope$checks)
  expect_identical(fit$cert$level, "certified")
})

test_that("a refit that fails reports the first fit, short", {
  d <- sin_data()
  st <- list(beta = c("b_(Intercept)" = 3))
  fit <- frm(sin_body, data = d, start = st,
             control = frmtmb_control(starts = 0))
  held <- cert_hold_buffer(FALSE)
  r <- cert_starts_route(fit, list(), list(), 16L, held,
                         function(tpl) stop("no fit from here"))
  expect_identical(r$fit$opt$par, fit$opt$par)
  why <- vapply(r$records, `[[`, "", "reason")
  expect_true("starts_refit" %in% why)
  expect_identical(r$records[[match("starts_refit", why)]]$level, "short")
  expect_identical(r$fit$cache$cert_starts$refit, "failed")
})

test_that("a higher point that one start alone reaches says short", {
  # one start, the default one, and the fit from a start in the basin of
  # a lower maximum: the start ends higher, the fit from its end is
  # reported, and no second point confirms it
  d <- sin_data()
  st <- list(beta = c("b_(Intercept)" = 3))
  conds <- list()
  fit <- withCallingHandlers(
    frm(sin_body, data = d, start = st,
        control = frmtmb_control(starts = 1)),
    warning = function(w) {
      conds[[length(conds) + 1L]] <<- w
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      conds[[length(conds) + 1L]] <<- m
      invokeRestart("muffleMessage")
    })
  ev <- fit$cert$evidence$starts
  expect_true(ev$moved)
  expect_identical(ev$refit, "kept")
  expect_identical(ev$reach, 1L)
  expect_false(ev$agree)
  expect_true(has_reason(conds, "starts_disagree"))
  expect_true(has_reason(conds, "starts_moved"))
  expect_identical(fit$cert$level, "short")
  # the runs' record: one row per start
  expect_identical(dim(ev$runs), c(1L, 6L))
  # and its end's value as read, the one the check moved to
  expect_identical(unname(ev$runs[1L, "value"]), ev$values[[1L]])
  expect_identical(unname(ev$runs[1L, "admitted"]), 1)
})

test_that("an end outside the admissible region is not reported", {
  d <- sin_data()
  dens <- function(y, dpars, aterms) {
    RTMB::dnorm(y, dpars[["mu"]], dpars[["sigma"]], log = TRUE)
  }
  nowhere <- frmtmb_family("gauss_nowhere", dpars = c("mu", "sigma"),
                           links = list(mu = "identity", sigma = "log"),
                           lpdf = dens, tier = "T2",
                           admissible = function(y, dpars, aterms) FALSE)
  st <- list(beta = c("b_(Intercept)" = 3))
  # no end is left to say anything against the fit
  expect_no_warning(fit <- frm(sin_body, family = nowhere, data = d,
                               start = st))
  ev <- fit$cert$evidence$starts
  expect_false(ev$moved)
  expect_identical(ev$rejected + ev$failed, 16L)
  expect_identical(ev$reach, 1L)
  # asym_laplace()'s scale floor: a row's sigma run toward 0
  expect_true(ald_admissible(1, list(sigma = c(1, 2, 0.5)), list()))
  expect_false(ald_admissible(1, list(sigma = c(1, 2, 1e-12)), list()))
})

test_that("a tier-U fit runs no start check whatever starts says", {
  set.seed(7)
  n <- 120
  d <- data.frame(y = c(stats::rnorm(n / 2, -2), stats::rnorm(n / 2, 2)))
  fam <- mixture(gaussian(), gaussian())
  for (k in list(NULL, 16L)) {
    fit <- allow_warnings(frm(y ~ 1, family = fam, data = d,
                              control = frmtmb_control(starts = k)),
                          character(0))
    expect_identical(fit$cert$scope$tier, "U")
    expect_null(fit$cert$evidence$starts)
  }
})

test_that("the start check neither reads nor moves the session's stream", {
  d <- sin_data()
  set.seed(99)
  before <- get(".Random.seed", envir = globalenv())
  fit <- frm(sin_body, data = d)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_false(is.null(fit$cert$evidence$starts))
  # the same starts under another generator
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)), add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  expect_identical(cert_starts_shift(3), {
    RNGkind(old[1])
    cert_starts_shift(3)
  })
})

test_that("the move holds on every rounding of the response", {
  skip_on_cran()
  for (k in 1:20) {
    fit <- frm(sin_body, data = sin_data(k),
               start = list(beta = c("b_(Intercept)" = 3)))
    ev <- fit$cert$evidence$starts
    expect_true(ev$moved, info = paste(k))
    expect_identical(ev$refit, "kept", info = paste(k))
    expect_lt(abs(unname(fixef(fit)[1]) - 1), 0.1)
  }
})

test_that("starts that all end below the fit say nothing against it", {
  # a check whose every end is lower: reach 1, no move. The evidence keeps
  # the values; no condition is said and the fit is certified
  d <- sin_data()
  lower <- function(fit, k) {
    list(k = k, moved = FALSE, par = NULL, gain = 0, reach = 1L,
         agree = FALSE, tape = "user", rejected = 0L, failed = 0L,
         value_fit = 10, values = c(12, 15),
         seconds = c(starts = 0, read = 0, refit = 0),
         runs = matrix(c(20, NA, 0, 0), 1L, 4L, dimnames = list(
           NULL, c("evals", "reach_at", "conv", "sec"))))
  }
  conds <- list()
  fit <- with_mocked_bindings(
    withCallingHandlers(
      frm(sin_body, data = d),
      warning = function(w) {
        conds[[length(conds) + 1L]] <<- w
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        conds[[length(conds) + 1L]] <<- m
        invokeRestart("muffleMessage")
      }),
    cert_start_check = lower)
  expect_length(conds, 0L)
  ev <- fit$cert$evidence$starts
  expect_identical(ev$reach, 1L)
  expect_false(ev$agree)
  expect_identical(ev$value, 10)
  expect_identical(ev$values, c(12, 15))
  expect_null(fit$cert$reasons$starts_disagree)
  expect_identical(fit$cert$level, "certified")
})

test_that("a centered fit's starts run where the fit was found", {
  # x1 near 2000: the fit was found on the centered tape, by autoscale's
  # pre-fit. Starts on the user's tape all stopped 42 to 55 below it; on
  # the centered tape they reach it, and the fit is the centered twin's
  set.seed(2)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.5)
  b1 <- stats::rnorm(20, 0, 0.5)
  z2 <- stats::rnorm(300)
  b2 <- stats::rnorm(20, 0, 0.5)
  d <- data.frame(g = g, x1 = 2000 + 3 * z, x2 = 1 + 0.6 * z2,
                  y = 0.5 + b0[g] + (0.3 + b1[g]) * z + b2[g] * z2 +
                    stats::rnorm(300))
  fo <- y ~ 1 + (1 + x1 + x2 | g)
  expect_no_warning(fit <- frm(fo, data = d))
  ev <- fit$cert$evidence$starts
  expect_identical(ev$tape, "centered")
  expect_false(ev$moved)
  expect_gte(ev$reach, 2L)
  expect_identical(fit$cert$level, "certified")
  dz <- d
  dz$x1 <- (d$x1 - mean(d$x1)) / stats::sd(d$x1)
  dz$x2 <- (d$x2 - mean(d$x2)) / stats::sd(d$x2)
  lz <- as.numeric(logLik(frm(fo, data = dz,
                              control = frmtmb_control(starts = 0))))
  expect_lt(abs(lz - as.numeric(logLik(fit))), 1e-8 * abs(lz))
})

test_that("iter.max = 0 runs no start check", {
  # the objective at the start is what the call asks for: the check would
  # move the fit off it
  d <- sin_data()
  st <- list(beta = c("b_(Intercept)" = 3))
  fit <- allow_warnings(
    frm(sin_body, data = d, start = st, control = frmtmb_control(
      starts = 16, optCtrl = list(iter.max = 0))),
    allowed = c("did not report convergence", "gradient", "Standard errors"))
  expect_null(fit$cert$evidence$starts)
  expect_identical(unname(fit$estimates$beta[["b_(Intercept)"]]), 3)
})


test_that("a gain the refit does not reach is evidence only off an anchored rule", {
  # a check that reads an end higher, and a refit from it that does not
  # end above the first fit. On an anchored rule (a quadrature fit) the
  # reading is not the objective, so the first fit is reported and
  # nothing is said. On the user's or the centered tape the end's value
  # is the objective itself, so the first fit is short ("lost")
  d <- sin_data()
  fit <- frm(sin_body, data = d, control = frmtmb_control(starts = 0))
  worse <- fit
  worse$opt$objective <- fit$opt$objective + 5
  higher <- function(tape) {
    function(fit, k) {
      list(k = k, moved = TRUE, par = fit$opt$par, gain = 12.7, reach = 1L,
           agree = FALSE, tape = tape, rejected = 0L, failed = 0L,
           value_fit = 10, values = 10 - 12.7,
           seconds = c(starts = 0, read = 0, refit = 0),
           runs = matrix(c(20, NA, 0, 0), 1L, 4L, dimnames = list(
             NULL, c("evals", "reach_at", "conv", "sec"))))
    }
  }
  cases <- list(list(tape = "anchored", refit = fit),
                list(tape = "anchored", refit = worse))
  for (cs in cases) {
    r <- with_mocked_bindings(
      cert_starts_route(fit, list(), list(), 16L, cert_hold_buffer(FALSE),
                        function(tpl) cs$refit),
      cert_start_check = higher(cs$tape))
    info <- paste(cs$tape, cs$refit$opt$objective)
    expect_identical(r$fit$opt$objective, fit$opt$objective, info = info)
    expect_length(r$records, 0L)
    expect_identical(r$fit$cache$cert_starts$refit, "unreached", info = info)
  }
  # on the user's and the centered tape a refit that ends at the first
  # fit or below it leaves the first fit short
  for (cs in list(list(tape = "user", refit = fit),
                  list(tape = "user", refit = worse),
                  list(tape = "centered", refit = fit))) {
    r <- with_mocked_bindings(
      cert_starts_route(fit, list(), list(), 16L, cert_hold_buffer(FALSE),
                        function(tpl) cs$refit),
      cert_start_check = higher(cs$tape))
    info <- paste(cs$tape, cs$refit$opt$objective)
    why <- vapply(r$records, `[[`, "", "reason")
    expect_true(all(c("starts_refit", "starts_disagree") %in% why),
                info = info)
    expect_identical(r$fit$cache$cert_starts$refit, "lost", info = info)
    expect_identical(r$fit$opt$objective, fit$opt$objective, info = info)
  }
})

test_that("a higher refit that its own checks do not place at a maximum is not reported", {
  # a refit that ends above the first fit with a convergence verdict or a
  # Laplace approximation that does not hold: the higher value is not a
  # regular maximum, so the first fit is reported, short. Where the first
  # fit fails the same check, the two are alike and the higher one is
  # reported
  d <- sin_data()
  fit <- frm(sin_body, data = d, control = frmtmb_control(starts = 0))
  higher <- function(fit, k) {
    list(k = k, moved = TRUE, par = fit$opt$par, gain = 5, reach = 3L,
         agree = TRUE, tape = "user", rejected = 0L, failed = 0L,
         value_fit = 10, values = c(5, 5),
         seconds = c(starts = 0, read = 0, refit = 0),
         runs = matrix(c(20, NA, 0, 0), 1L, 4L, dimnames = list(
           NULL, c("evals", "reach_at", "conv", "sec"))))
  }
  copy_fit <- function(conv = character(0), down = 5) {
    b <- fit
    b$cache <- list2env(as.list(fit$cache, all.names = TRUE))
    b$opt$objective <- fit$opt$objective - down
    b$cache$conv_classes <- conv
    b
  }
  route <- function(first, b) {
    with_mocked_bindings(
      cert_starts_route(first, list(), list(), 16L, cert_hold_buffer(FALSE),
                        function(tpl) b),
      cert_start_check = higher)
  }
  regular <- copy_fit(down = 0)
  cases <- list(
    list(b = copy_fit("code"), why = "did not converge"),
    list(b = copy_fit("gradient"), why = "did not converge"),
    list(b = copy_fit("laplace_sawtooth"), why = "Laplace approximation"))
  for (cs in cases) {
    r <- route(regular, cs$b)
    expect_identical(r$fit$opt$objective, fit$opt$objective, info = cs$why)
    expect_identical(r$fit$cache$cert_starts$refit, "irregular",
                     info = cs$why)
    why <- vapply(r$records, `[[`, "", "reason")
    expect_identical(why, "starts_refit", info = cs$why)
    expect_match(r$records[[1L]]$text, cs$why, info = cs$why)
  }
  # the same refit at a regular maximum is reported
  r <- route(regular, copy_fit())
  expect_identical(r$fit$opt$objective, fit$opt$objective - 5)
  expect_identical(r$fit$cache$cert_starts$refit, "kept")
  expect_identical(vapply(r$records, `[[`, "", "reason"), "starts_moved")
  # a first fit that fails the same check: the higher fit is reported; one
  # that fails another check only: the refit's failure still counts
  r <- route(copy_fit("code", down = 0), copy_fit("code"))
  expect_identical(r$fit$opt$objective, fit$opt$objective - 5)
  expect_identical(r$fit$cache$cert_starts$refit, "kept")
  r <- route(copy_fit("code", down = 0), copy_fit("laplace_sawtooth"))
  expect_identical(r$fit$opt$objective, fit$opt$objective)
  expect_identical(r$fit$cache$cert_starts$refit, "irregular")
})

test_that("a higher refit on a boundary is reported, with or without SEs", {
  # a fit with its group sd at 0 is at a maximum that frm() rates "se" or
  # "edge": its Hessian is not positive definite there, which the sdreport
  # shows only once the standard errors are read. The rule reads the same
  # checks either way, so the higher fit is reported both times
  set.seed(31)
  n <- 200
  d <- data.frame(x = seq(0, 10, length.out = n), g = factor(rep(1:10, 20)))
  # this draw sets the stream that y is drawn from: without it the boundary
  # fit stops where its Hessian is positive definite, and the test would
  # pass under a rule that read the Hessian
  d$x1 <- stats::rnorm(n)
  d$y <- sin(d$x) + stats::rnorm(n, 0, 0.3)
  fo <- bf(y ~ sin(b * x) + a, b ~ 1, a ~ 1 + (1 | g), nl = TRUE)
  st <- list(beta = c("b_(Intercept)" = 3))
  quiet <- function(expr) suppressMessages(allow_warnings(expr,
    allowed = c("boundary", "variance", "standard error", "Standard error",
                "Hessian", "not positive definite", "maximum", "start")))
  for (se in c(FALSE, TRUE)) {
    first <- quiet(frm(fo, data = d, start = st, se = se,
                       control = frmtmb_control(starts = 0)))
    bnd <- quiet(frm(fo, data = d, se = se,
                     control = frmtmb_control(starts = 0)))
    info <- paste("se =", se)
    expect_lt(bnd$opt$objective, first$opt$objective, label = info)
    # the fixture's premise: under se = TRUE the sdreport shows a Hessian
    # that is not positive definite
    if (se) expect_true(isFALSE(bnd$cache$sdr$pdHess), info = info)
    expect_length(cert_starts_irregular(bnd), 0L)
    r <- with_mocked_bindings(
      cert_starts_route(first, list(), list(), 16L, cert_hold_buffer(FALSE),
                        function(tpl) bnd),
      cert_start_check = function(fit, k) {
        list(k = k, moved = TRUE, par = bnd$opt$par,
             gain = first$opt$objective - bnd$opt$objective, reach = 3L,
             agree = TRUE, comparable = TRUE, tape = "user", rejected = 0L,
             failed = 0L, value_fit = first$opt$objective,
             values = bnd$opt$objective,
             seconds = c(starts = 0, read = 0, refit = 0), runs = NULL)
      })
    expect_identical(r$fit$cache$cert_starts$refit, "kept", info = info)
    expect_identical(r$fit$opt$objective, bnd$opt$objective, info = info)
  }
})

test_that("a fit whose own value cannot be read moves nothing", {
  # with no value at the fit's point no end is higher or lower: the check
  # moves nothing, says so, and quotes no gain
  d <- sin_data()
  fit <- frm(sin_body, data = d, control = frmtmb_control(starts = 0))
  real_fn <- fit$obj$fn
  p_fit <- as.numeric(fit$opt$par)
  fit$obj$fn <- function(x, ...) {
    if (isTRUE(all(as.numeric(x) == p_fit))) NaN else real_fn(x, ...)
  }
  sc <- cert_start_check(fit, 4L)
  fit$obj$fn <- real_fn
  expect_false(sc$comparable)
  expect_false(sc$moved)
  expect_identical(sc$gain, 0)
  r <- with_mocked_bindings(
    cert_starts_route(fit, list(), list(), 4L, cert_hold_buffer(FALSE),
                      function(tpl) stop("no refit expected")),
    cert_start_check = function(fit, k) sc)
  expect_identical(r$fit$opt$objective, fit$opt$objective)
  expect_identical(vapply(r$records, `[[`, "", "reason"), "starts_unread")
  expect_identical(r$records[[1L]]$level, "undetermined")
  expect_no_match(r$records[[1L]]$text, "Inf")
  expect_false(r$fit$cache$cert_starts$comparable)
})

test_that("a start that ends in a refused pole gap is not reported", {
  # y = 1 for x > 2: a pole of a / (x + b) in the hole of x around 2
  # separates every row, and the likelihood rises without end as a grows.
  # frm() refuses that fit (its standard error of b is not below the span
  # of the poles), so the start check may not return it either
  set.seed(2)
  x <- runif(400, 0, 4)
  d <- data.frame(x = x[abs(x - 2) > 0.3])
  d$y <- as.integer(d$x > 2)
  body <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
  off <- frmtmb_control(nl_starts = FALSE, starts = 0)
  stop_warn <- c("Optimizer did not report convergence",
                 "Large maximum absolute gradient",
                 "Standard errors are not available", "complete separation")
  fit <- suppressMessages(allow_warnings(
    frm(body, family = bernoulli(), data = d, control = off), stop_warn))
  gap <- suppressMessages(allow_warnings(
    frm(body, family = bernoulli(), data = d, control = off,
        start = list(beta = c(1, -2))), stop_warn))
  expect_lt(gap$opt$objective, fit$opt$objective - 1)
  expect_null(cert_starts_gap_refused(fit))
  expect_false(is.null(cert_starts_gap_refused(gap)))
  r <- with_mocked_bindings(
    cert_starts_route(fit, list(), list(), 16L, cert_hold_buffer(FALSE),
                      function(tpl) gap),
    cert_start_check = function(fit, k) {
      list(k = k, moved = TRUE, par = gap$opt$par,
           gain = fit$opt$objective - gap$opt$objective, reach = 1L,
           agree = FALSE, tape = "user", rejected = 0L, failed = 0L,
           value_fit = fit$opt$objective, values = gap$opt$objective,
           seconds = c(starts = 0, read = 0, refit = 0),
           runs = matrix(c(20, 5, 0, 0), 1L, 4L, dimnames = list(
             NULL, c("evals", "reach_at", "conv", "sec"))))
    })
  expect_identical(r$fit$opt$objective, fit$opt$objective)
  expect_length(r$records, 0L)
  expect_identical(r$fit$cache$cert_starts$refit, "refused")
})

test_that("the check's refit template is not read as a name collision", {
  # a nonlinear parameter named `b` beside random effects: a start's `b`
  # is the random-effect vector, which frm() warns of when a caller gives
  # it. The check's refit gives the whole template, where that is meant
  set.seed(5)
  d <- data.frame(z = stats::rnorm(60), g = factor(rep(1:6, 10)))
  d$y <- 1 + 0.5 * d$z + 0.5 * stats::rnorm(6)[d$g] + stats::rnorm(60, sd = 0.3)
  body <- bf(y ~ a + b * z, a ~ 1 + (1 | g), b ~ 1, nl = TRUE)
  fit <- frm(body, data = d, control = frmtmb_control(starts = 0))
  tpl <- outer_into_template(fit$estimates, fit$opt$par, fit$frame)
  expect_warning(make_start(fit$frame, tpl), "sets the random-effect vector")
  attr(tpl, "frmtmb_whole_template") <- TRUE
  expect_no_warning(make_start(fit$frame, tpl))
})

test_that("a fit with no maximum runs no start check and keeps its verdict", {
  # complete separation: the likelihood rises without end, so no start
  # can find a higher maximum, and the separation verdict must stand
  set.seed(4)
  d <- data.frame(x = stats::rnorm(40))
  d$y <- as.integer(d$x > 0)
  ran <- FALSE
  conds <- list()
  fit <- with_mocked_bindings(
    withCallingHandlers(
      frm(y ~ x, data = d, family = bernoulli(),
          control = frmtmb_control(starts = 16)),
      warning = function(w) {
        conds[[length(conds) + 1L]] <<- w
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        conds[[length(conds) + 1L]] <<- m
        invokeRestart("muffleMessage")
      }),
    cert_start_check = function(fit, k) {
      ran <<- TRUE
      NULL
    })
  expect_false(ran)
  expect_true(has_reason(conds, "separation"))
  expect_null(fit$cert$evidence$starts)
  expect_identical(fit$cache$cert_starts_nomax, "separation")
  # an ALD search that read the likelihood still rising is one too
  ald <- list(opt = list(ald_cert = list(nomax = TRUE)))
  expect_identical(cert_starts_nomax(ald, list()), "ald_local")
  expect_length(cert_starts_nomax(list(opt = list()),
                                  list(list(reason = "boundary"))), 0L)
})

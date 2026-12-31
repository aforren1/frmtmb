# The one-block rule's anchor. A quadrature fit
# whose skew-normal alpha ran off reported the log-likelihood of a rule
# anchored at alpha's stall, 0.27 to 0.55 above the exact value, with no
# warning on 23 of 42 such fits, and the same rule ranked the stationary
# escape's restarts.

# starts = 0 on every fit (frm_no_starts()): the rule's anchor at the fit's
# own end is the subject, which the start check's refit would replace
frm <- frm_no_starts

# the skew normal's log density on the tape, as a function of mu
sn_lpdf_tape <- function(y, sigma, alpha) {
  fam <- skew_normal()
  RTMB::MakeTape(function(p) {
    fam$lpdf(y, list(mu = p[1], sigma = sigma, alpha = alpha), NULL)
  }, 0)
}

test_that("the skew normal's gradient stays right far in alpha * z's tail", {
  # RTMB's derivative of pnorm(log.p = TRUE) is 1 in place of 1e9 at -1e9
  # and NaN at points between -3.1e9 and -2.6e14 (RTMB-3); a quadrature
  # rule's far nodes put a run-off alpha * z there, and 0 times NaN made
  # the rule's gradient NaN. y = -3 sits below the location at every
  # alpha here (z about -1.01), so alpha * z runs from about -1e6 to -1e13
  al <- 10^seq(6, 13, length.out = 281)
  rel <- vapply(al, function(a) {
    g <- sn_lpdf_tape(-3, 1, a)$jacobian(0)
    # the same derivative on doubles: d/dmu of log phi(z) and of
    # log Phi(alpha z), phi(w) / Phi(w) by its Mills-ratio series (w is
    # below -1e5 here, where a difference of R's two logs cancels)
    dl <- a / sqrt(1 + a^2)
    om <- 1 / sqrt(1 - 2 * dl^2 / pi)
    z <- (-3 - (0 - om * dl * sqrt(2 / pi))) / om
    w <- a * z
    ref <- z / om - (a / om) * (-w / (1 - 1 / w^2 + 3 / w^4))
    abs(g[1, 1] / ref - 1)
  }, 0)
  expect_true(all(is.finite(rel)))
  # the tail's two leading terms past -1000: their error is about
  # 1 / 1000^2 of the derivative
  expect_lt(max(rel), 1e-4)
})

test_that("the skew normal's density inside the clamp is RTMBdist's exactly", {
  # pnorm_log_tape() changes nothing where |alpha * z| <= 1000: value and
  # gradient of the taped density equal dskewnorm2()'s exactly
  set.seed(5285)
  n <- 300
  y <- stats::rnorm(n, 0, 2)
  sg <- exp(stats::rnorm(n, 0, 0.5))
  al <- stats::rnorm(n, 0, 4)
  mine <- RTMB::MakeTape(function(p) {
    skew_normal()$lpdf(y, list(mu = p[1] + 0 * y, sigma = sg * exp(p[2]),
                               alpha = al + p[3]), NULL)
  }, c(0.1, 0, 0))
  theirs <- RTMB::MakeTape(function(p) {
    RTMBdist::dskewnorm2(y, p[1] + 0 * y, sg * exp(p[2]), al + p[3],
                         log = TRUE)
  }, c(0.1, 0, 0))
  for (p in list(c(0.1, 0, 0), c(-0.7, 0.3, 1.5), c(2, -0.4, -6))) {
    expect_identical(mine(p), theirs(p))
    expect_identical(mine$jacobian(p), theirs$jacobian(p))
  }
  # the guard's absent case: past -1000 the two differ, the plain one
  # being the wrong one (the test above)
  far <- sn_lpdf_tape(-3, 1, 1e9)$jacobian(0)
  plain <- RTMB::MakeTape(function(p) {
    RTMBdist::dskewnorm2(-3, p[1], 1, 1e9, log = TRUE)
  }, 0)$jacobian(0)
  expect_false(identical(far, plain))
})

test_that("a quadrature fit reads its value at its estimate, or says not", {
  # design SYMSMALL: symmetric data, alpha started at its
  # stall. The rule's escape runs alpha off past 1e5, where no rule tapes;
  # 0.84.0 ended there on all 63 roundings measured (k = 0..20 under
  # three BLAS builds) and reported the stall-anchored rule's value, 0.27
  # above the exact one, with no warning on 10 of 21 under the reference
  # BLAS. Either the estimate is a point a
  # rule tapes at and the fit reports that rule's value, or the fit warns
  # that it is not
  skip_on_cran()
  set.seed(1001)
  d0 <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
  d0$y <- 0.5 * d0$x + stats::rnorm(15, 0, 0.8)[d0$g] + stats::rnorm(60)
  fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1)
  # one rounding here, for its cost (30 s a fit); this assertion held on
  # k = 0..20 under three BLAS builds (63 of 63)
  for (k in 0) {
    d <- d0
    d$y <- d$y * (1 + 2e-15 * k)
    seen <- FALSE
    runoff <- FALSE
    fit <- allow_warnings(
      withCallingHandlers(
        frm(fo, family = skew_normal(), data = d, quadrature = TRUE,
            start = list(betad = c(0, 0))),
        frmtmb_quad_unanchored = function(w) seen <<- TRUE,
        frmtmb_quad_runoff = function(w) runoff <<- TRUE),
      allowed = c("could not tape the Gauss-Kronrod rule at the estimate",
                  "ran on to where no Gauss-Kronrod rule can be taped",
                  "did not settle the Gauss-Kronrod rule",
                  "Optimizer did not report convergence",
                  "Large maximum absolute gradient at the optimum",
                  "Standard errors are not available for"))
    esc <- fit$opt$stationary_escape
    v <- quad_reanchored_fn(fit)(fit$opt$par)
    if (is.finite(v)) {
      # the value reported is the rule's at the estimate, to a small share
      # of what the escape gained on that scale (about 2): up to 8.0e-6
      # over 63 roundings, where the stall's
      # rule read 0.27 high
      expect_lte(abs(fit$opt$objective - v), 1e-4 * esc[["gain"]],
                 label = paste("k =", k))
    } else {
      expect_true(seen, info = paste("k =", k))
      expect_false(is.null(fit$opt$quad_unanchored))
    }
    # a kept restart that ran past where rules tape says so, and only
    # then: SYMSMALL has no finite maximum in alpha, and such fits ended
    # up to 0.012 below its supremum with code 0 and no warning
    expect_identical(runoff, isTRUE(esc[["kept_pulled"]] > 0),
                     info = paste("k =", k))
  }
})

test_that("a rule that cannot be taped at the estimate warns by name", {
  # quad_settle() kept the value of the rule the estimate was optimized
  # on, anchored elsewhere, and said nothing
  opt <- list(par = c(a = 3, b = 1), objective = 10, convergence = 0L)
  obj <- list(par = c(a = 0, b = 1))
  ctl <- frmtmb_control()
  bnd <- list(lower = -Inf, upper = Inf)
  w <- NULL
  r <- withCallingHandlers(
    quad_settle(obj, opt, function(par) NULL, ctl, bnd, NULL),
    warning = function(x) {
      w <<- x
      invokeRestart("muffleWarning")
    })
  expect_s3_class(w, "frmtmb_quad_unanchored")
  # a short verdict of the certificate, which keeps its class
  expect_s3_class(w, "frmtmb_cert_short")
  expect_identical(cert_reason(w), "quad_unanchored")
  expect_match(conditionMessage(w), "anchored 3 away", fixed = TRUE)
  expect_identical(r$obj, obj)
  expect_identical(r$opt$objective, 10)
  expect_identical(r$opt$quad_unanchored, c(distance = 3))
  # a trial restart's settle leaves the warning to its caller
  r2 <- withCallingHandlers(
    quad_settle(obj, opt, function(par) NULL, ctl, bnd, NULL, warn = FALSE),
    warning = function(x) stop("warned: ", conditionMessage(x)))
  expect_identical(r2$info$msg, conditionMessage(w))
  expect_identical(r2$info$warn, quad_unanchored_warn)
})

test_that("the rule's escape ranks its endings by rules anchored at them", {
  # Endings A (alpha +5) and B (alpha -5) of a stall at alpha = 0. The
  # frozen rule reads A the lower; rules anchored at each read B the
  # lower. The escape keeps B, with B's gain on that scale
  set.seed(4041)
  dd <- data.frame(y = stats::rnorm(150))
  fit <- frm(bf(y ~ 1), family = skew_normal(), data = dd,
             start = list(betad = c(0, 3)))
  ia <- which(names(fit$opt$par) == "betad")[2]
  stall <- fit$opt
  stall$par[ia] <- 0
  stall$objective <- fit$obj$fn(stall$par)
  f0 <- stall$objective
  ending <- function(a, f) {
    p <- stall$par
    p[ia] <- a
    list(par = p, objective = f, convergence = 0L, message = "mock")
  }
  local_mocked_bindings(optimize_obj = function(obj, control,
                                                bounds = list(lower = -Inf,
                                                              upper = Inf),
                                                par_units = NULL,
                                                verbose = 0L,
                                                start_par = obj$par,
                                                tally = NULL) {
    if (start_par[[ia]] > 0) ending(5, f0 - 1) else ending(-5, f0 - 0.5)
  }, .package = "frmtmb")
  bnd <- list(lower = -Inf, upper = Inf)
  esc <- function(score) {
    escape_stationary(fit$obj, stall, fit$frame, fit$control, bnd,
                      score = score)
  }
  re <- function(gain_a, gain_b) {
    function(par) {
      a <- par[[ia]]
      if (a > 1) f0 - gain_a else if (a < -1) f0 - gain_b else f0
    }
  }
  # the frozen rule alone (no score, as under the Laplace approximation)
  got <- esc(NULL)
  expect_identical(got$par[[ia]], 5)
  expect_equal(got$stationary_escape[["gain"]], 1)
  # scored: B gains 0.8, A 0.2
  got <- esc(re(0.2, 0.8))
  expect_identical(got$par[[ia]], -5)
  expect_equal(got$stationary_escape[["gain"]], 0.8)
  # an ending no rule can be anchored at loses to a scored one that
  # gained, whatever the frozen rule reads
  got <- esc(function(par) if (par[[ia]] > 1) NA_real_ else re(0, 0.3)(par))
  expect_identical(got$par[[ia]], -5)
  # and is kept on the frozen rule when no scored ending gained
  got <- esc(function(par) if (par[[ia]] > 1) NA_real_ else re(0, -0.3)(par))
  expect_identical(got$par[[ia]], 5)
  expect_equal(got$stationary_escape[["gain"]], 1)
  # an incumbent no rule can be anchored at turns scoring off
  got <- esc(function(par) NA_real_)
  expect_identical(got$par[[ia]], 5)
})

test_that("se_limit_ranges() reads rules taped at its probes", {
  # a poisson level whose every count is zero (test-quadrature-defects.R):
  # fc's limit is predicted from, so its level range is measured. The
  # fit's own tape is the rule frozen at the estimate
  set.seed(5)
  d <- data.frame(g = factor(rep(1:20, each = 9)),
                  f = factor(rep(c("a", "b", "c"), 60)), x = rnorm(180))
  d$y <- rpois(180, exp(0.5 + 0.3 * d$x + rnorm(20, 0, 0.5)[d$g]))
  d$y[d$f == "c"] <- 0L
  fit <- allow_warnings(frm(y ~ f + x + (1 | g), family = poisson(),
                            data = d, quadrature = TRUE),
                        allowed = "fc (at ", require = "fc (at ")
  sdr <- sdr_of(fit)
  p <- fit$opt$par
  seen <- new.env()
  seen$n <- 0L
  real <- quad_reanchored_fn
  local_mocked_bindings(quad_reanchored_fn = function(fit) {
    f <- real(fit)
    function(q) {
      if (!identical(unname(q), unname(p))) seen$n <- seen$n + 1L
      f(q)
    }
  }, .package = "frmtmb")
  ln <- names(sdr$se_lost)[sdr$se_lost == "limit"]
  expect_length(ln, 1L)
  rg <- se_limit_ranges(fit, ln)
  expect_false(is.null(rg))
  expect_gt(seen$n, 0L)
})

test_that("a run past where rules tape is ranked at a point before its end", {
  # escape_pullback(): the run's points from its end back by 1, 2, 4, ...
  # are scored, then points on the segment from the best of them toward
  # the farthest that tapes; the lowest finite score is kept.
  # Ten points; rules tape at the first six only, and the score falls
  # along the run
  path <- lapply(1:10, function(i) list(par = c(a = i), f = 100 - i))
  score <- function(par) if (par[["a"]] <= 6) 50 - par[["a"]] else NA_real_
  pb <- escape_pullback(path, score)
  expect_identical(pb$par, c(a = 6L))
  expect_identical(pb$f, 94)
  expect_identical(pb$value, 44)
  # whether a rule tapes need not be monotone along the run: point 8
  # tapes again and reads lower still
  seen <- numeric()
  score2 <- function(par) {
    seen <<- c(seen, par[["a"]])
    if (par[["a"]] == 8) 40 else score(par)
  }
  expect_identical(escape_pullback(path, score2)$par, c(a = 8L))
  expect_identical(seen[1:5], c(10, 9, 8, 6, 2))
  # next to where taping stops a rule can tape and read far too low
  # (SYMSMALL k = 6: 9.7 too low at alpha 1.28e5, and the fit kept alpha
  # 8, 0.9 below the limit). Here points past 3.5 read 90: the scan finds
  # 2 and 6 (90), and the segment from 2 toward 6 a point a
  # quarter of the way, which reads lowest
  score3 <- function(par) {
    a <- par[["a"]]
    if (a <= 3.5) 50 - a else if (a <= 6) 90 else NA_real_
  }
  pb3 <- escape_pullback(path, score3)
  expect_identical(pb3$par, c(a = 3))
  expect_identical(pb3$value, 47)
  expect_identical(pb3$f, 98)
  # no point tapes: nothing to rank, the frozen rule decides
  expect_null(escape_pullback(path, function(par) NA_real_))
})

test_that("asym_laplace's breakdown under quadrature names the kinks", {
  # 9 of 10 fits of this design (seeds 1 to 10) broke down,
  # and the error advised quadrature = FALSE, whose Laplace
  # approximation check_ald_laplace() refuses here. The rule at the warm
  # start reads the exact marginal to 2e-4; it is not finite once mu's
  # coefficients move a few hundredths
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = stats::rnorm(80), g = factor(rep(1:20, each = 4)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(20, 0, 0.7)[as.integer(d$g)] +
    stats::rnorm(80)
  err <- tryCatch(frm(y ~ x + (1 | g), family = asym_laplace(), data = d,
                      quadrature = TRUE),
                  error = function(e) e)
  expect_s3_class(err, "frmtmb_quad_kinked")
  expect_match(conditionMessage(err), "quantile_elf()", fixed = TRUE)
  expect_no_match(conditionMessage(err), "Refit with quadrature = FALSE",
                  fixed = TRUE)
  # what the class reads: a random effect in an asym_laplace mu, not in
  # its sigma, not another family's
  fr <- function(fo, fam) {
    suppressMessages(frm(fo, family = fam, data = d, quadrature = TRUE,
                         dry_run = "frame"))
  }
  expect_identical(quad_kinked_mu(fr(bf(y ~ x + (1 | g)), asym_laplace())),
                   "asym_laplace")
  expect_identical(quad_kinked_mu(fr(bf(y ~ x, sigma ~ (1 | g)),
                                     asym_laplace())), character())
  expect_identical(quad_kinked_mu(fr(bf(y ~ x + (1 | g)), gaussian())),
                   character())
})

test_that("the skew normal's log Phi is right outside the clamp too", {
  # pnorm_log_tape() past +-1000:
  # the upper side read pnorm at w minus its excess, which cancelled from
  # about 1e19 and gave log(0.5) at 1e200; the lower side dropped the
  # 1 / w^2 term, 1e-6 per row
  tp <- RTMB::MakeTape(function(x) pnorm_log_tape(x), 0)
  for (x in c(1001, 1e5, 1e19, 1e100, 1e200, 1e300)) {
    expect_identical(abs(tp(x)), 0, info = format(x))
  }
  for (x in c(-1000.5, -1e4, -1e6, -1e9, -1e12)) {
    ref <- stats::pnorm(x, log.p = TRUE)
    # what is left is the series' next term, 2.5 / x^4 of the value's
    # scale x^2 / 2, or the rounding of the value itself
    expect_lt(abs(tp(x) / ref - 1), max(5 / x^6, 8 * .Machine$double.eps),
              label = format(x))
  }
  # past -1e154, where w^2 overflows, the log is -Inf, not NaN
  expect_identical(tp(-1e160), -Inf)
  # an infinite response has density 0, as in dskewnorm2()
  y <- c(-Inf, 0.3, Inf)
  got <- skew_normal()$lpdf(y, list(mu = 0, sigma = 1, alpha = 4), NULL)
  ref <- RTMBdist::dskewnorm2(y, 0, 1, 4, log = TRUE)
  expect_identical(got, ref)
  tpy <- RTMB::MakeTape(function(p) {
    sum(skew_normal()$lpdf(y, list(mu = p[1], sigma = 1, alpha = 4), NULL))
  }, 0)
  expect_identical(tpy(0), -Inf)
})

test_that("a restart whose end a rule misreads is ranked along its run", {
  # WEAK's layout (10 groups of 5, group sd 1.5) with skew-normal
  # residuals of true alpha 10, started at alpha's stall. The rule's
  # escape ran both restarts to alpha 6.6e6 and 9.9e6, where rules tape
  # but read 80 to 116 below the likelihood, so both lost to the stall and
  # the fit stopped on alpha = 0 with code 0, its exact log-likelihood
  # -58.684 against -54.649 where 0.84.0 ended (0.84.0 reported that
  # ending 31.6 too high)
  skip_on_cran()
  sn <- function(n, alpha) {
    dl <- alpha / sqrt(1 + alpha^2)
    dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
      sqrt(1 - dl^2) * stats::rnorm(n)
  }
  set.seed(9000 + 100 * 10 + 4)
  d <- data.frame(x = stats::rnorm(50), g = factor(rep(1:10, each = 5)))
  d$y <- 0.5 * d$x + stats::rnorm(10, 0, 1.5)[d$g] + sn(50, 10)
  # the exact marginal log-likelihood: per group, the integral over the
  # group effect by integrate(), split at each row's wall (where its
  # alpha * z is 0), which reads neither the rule nor the Laplace
  # approximation
  exact <- function(par) {
    b <- par[names(par) == "beta"]
    bd <- par[names(par) == "betad"]
    sdg <- exp(par[names(par) == "theta"][1])
    sig <- exp(bd[1])
    al <- bd[2]
    dl <- al / sqrt(1 + al^2)
    om <- sig / sqrt(1 - 2 * dl^2 / pi)
    mu <- b[1] + b[2] * d$x
    tot <- 0
    for (g in levels(d$g)) {
      i <- which(d$g == g)
      lf <- function(u) {
        l <- stats::dnorm(u, 0, sdg, log = TRUE)
        for (j in i) {
          l <- l + RTMBdist::dskewnorm2(d$y[j], mu[j] + u, sig, al,
                                        log = TRUE)
        }
        l
      }
      lo <- -14 * sdg - 10 * sig
      hi <- 14 * sdg + 10 * sig
      grid <- seq(lo, hi, length.out = 4001)
      mx <- max(lf(grid))
      walls <- d$y[i] - mu[i] + om * dl * sqrt(2 / pi)
      br <- sort(unique(c(lo, hi, walls[walls > lo & walls < hi])))
      s <- 0
      for (k in seq_len(length(br) - 1L)) {
        s <- s + stats::integrate(function(u) exp(lf(u) - mx), br[k],
                                  br[k + 1L], rel.tol = 1e-10,
                                  subdivisions = 2000L,
                                  stop.on.error = FALSE)$value
      }
      tot <- tot + mx + log(s)
    }
    tot
  }
  runoff <- FALSE
  fit <- allow_warnings(
    withCallingHandlers(
      frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1), family = skew_normal(),
          data = d, quadrature = TRUE, start = list(betad = c(0, 0))),
      frmtmb_quad_runoff = function(w) runoff <<- TRUE),
    allowed = c("ran on to where no Gauss-Kronrod rule can be taped",
                "could not tape the Gauss-Kronrod rule at the estimate",
                "did not settle the Gauss-Kronrod rule",
                "Optimizer did not report convergence",
                "Large maximum absolute gradient at the optimum",
                "Standard errors are not available for",
                "where the log-likelihood rises by a further"))
  a <- fit$opt$par[names(fit$opt$par) == "betad"][2]
  expect_gt(abs(a), 1)
  expect_gt(exact(fit$opt$par), -56)
  esc <- fit$opt$stationary_escape
  expect_identical(runoff, isTRUE(esc[["kept_pulled"]] > 0))
})

test_that("the rule's settle and the fit end read one Newton bound", {
  # a point a Newton step would improve by `gain`, past a failure code:
  # the settle called it unsettled where the fit end called it a
  # maximum, at gains between 1e-5 and 2e-5
  stuck <- function(par, fn, gr, lower, upper, control) {
    list(par = par, objective = fn(par), convergence = 1L,
         message = "false convergence (8)")
  }
  set.seed(1)
  d0 <- data.frame(x = stats::rnorm(100))
  d0$y <- 1 + 0.5 * d0$x + stats::rnorm(100)
  for (k in 0:19) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    fit <- frm(y ~ x, data = d)
    obj <- fit$obj
    p0 <- fit$opt$par
    e <- eigen(obj$he(p0), symmetric = TRUE)
    v <- e$vectors[, length(p0)]
    lam <- e$values[length(p0)]
    ctl <- fit$control
    ctl$optimizer <- stuck
    tol <- quad_newton_tol(ctl)
    for (gain in c(5e-6, 1.5e-5, 4e-5)) {
      p <- p0 + sqrt(2 * gain / lam) * v
      room <- newton_room(obj$he(p), as.numeric(obj$gr(p)), tol)
      at_max <- isTRUE(room + (attr(room, "flat_bound") %||% 0) <= tol)
      r <- quad_settle(obj, list(par = p, objective = obj$fn(p),
                                 convergence = 1L, message = "stuck"),
                       tape_at = function(q) obj, control = ctl,
                       bounds = list(), par_units = NULL, warn = FALSE)
      info <- paste(k, gain)
      expect_identical(isTRUE(r$info$settled), at_max, info = info)
      expect_identical(at_max, gain < tol, info = info)
    }
  }
})

# A skew normal whose group sd is small and not far from 0 in likelihood:
# the log-likelihood falls by 0.055 from the estimate to an sd of 0
quad_small_sd_fit <- function(...) {
  set.seed(6)
  n <- 200
  xs <- -abs(stats::rnorm(n)) * 3
  y <- xs + (abs(stats::rnorm(n)) - sqrt(2 / pi)) * 1.5 +
    stats::rnorm(n, 0, 0.3)
  d <- data.frame(y = y, xs = xs, g = factor(rep(1:20, length.out = n)))
  list(d = d, fit = frm(y ~ xs + (1 | g), data = d, family = skew_normal(),
                        quadrature = TRUE, ...))
}

test_that("the re-anchored objective reads a point far from the fit", {
  skip_on_cran()
  r <- quad_small_sd_fit()
  fit <- r$fit
  p <- fit$opt$par
  k <- length(p)
  fn <- quad_reanchored_fn(fit)
  at <- function(t) replace(p, k, t)
  # a vector without names, as a matrix product gives, read the estimate
  # itself, so the start check saw every end as equal to the fit
  expect_identical(fn(unname(at(-6))), fn(at(-6)))
  expect_gt(fn(at(0)), fn(p) + 10)
  # at an sd of 0 the model is the one with no group term. Calibrated from
  # the modes at the estimate, the rule was 0.19 off at a log sd of -20
  # and 3e6 off at -29
  mu <- p[[1L]] + p[[2L]] * r$d$xs
  al <- p[[4L]]
  de <- al / sqrt(1 + al^2)
  om <- exp(p[[3L]]) / sqrt(1 - 2 * de^2 / pi)
  z <- (r$d$y - mu) / om + de * sqrt(2 / pi)
  lim <- -sum(log(2) - log(om) + stats::dnorm(z, log = TRUE) +
                stats::pnorm(al * z, log.p = TRUE))
  for (t in c(-12, -20, -29, -55)) {
    expect_lt(abs(fn(at(t)) - lim), 1e-6, label = paste("log sd", t))
  }
})

test_that("a start check under quadrature reads each end at its own point", {
  skip_on_cran()
  # with the start check on, unlike the rest of this file
  set.seed(8)
  n <- 200
  xs <- -abs(stats::rnorm(n)) * 3
  y <- xs + (abs(stats::rnorm(n)) - sqrt(2 / pi)) * 1.5 +
    stats::rnorm(n, 0, 0.3)
  d <- data.frame(y = y, xs = xs, g = factor(rep(1:20, length.out = n)))
  fit <- allow_warnings(
    frmtmb::frm(y ~ xs + (1 | g), data = d, family = skew_normal(),
                quadrature = TRUE),
    c("did not settle", "Boundary"))
  # every end read the fit's own value, so the check could find nothing
  v <- fit$cache$cert_starts$values
  expect_gt(max(v, na.rm = TRUE) - min(v, na.rm = TRUE), 1e-3)
})

test_that("a quadrature profile walks on a rule taped at each step", {
  skip_on_cran()
  fit <- quad_small_sd_fit()$fit
  # the fit's own rule, frozen at the estimate, read a false rise at a log
  # sd of -6.6 and gave the lower end -6.45. The likelihood falls by 0.055
  # to an sd of 0, against the 1.92 of an end, so there is none; the upper
  # end is that of a dense quadrature profiled by optim()
  ci <- suppressWarnings(confint(fit, parm = "theta_1", method = "profile"))
  expect_true(is.na(ci[1L, 1L]))
  expect_equal(ci[1L, 2L], -1.38233, tolerance = 1e-4)
  # the fit is left as it was
  expect_equal(fit$obj$fn(fit$opt$par), -as.numeric(logLik(fit)),
               tolerance = 1e-10)
})

test_that("the nested reader places an outer point by position", {
  skip_on_cran()
  set.seed(4)
  d <- expand.grid(r = 1:3, gb = factor(1:3), ga = factor(1:6))
  d$x <- stats::rnorm(nrow(d))
  d$y <- 0.5 * d$x + stats::rnorm(6)[d$ga] + stats::rnorm(nrow(d), 0, 0.5)
  fit <- allow_warnings(
    frm(y ~ x + (1 | ga / gb), data = d, quadrature = TRUE,
        control = frmtmb_control(starts = 0)),
    c("Standard errors", "Boundary"))
  fn <- quad_reanchored_fn(fit)
  q <- fit$opt$par + 0.5
  expect_identical(fn(unname(q)), fn(q))
  # a gaussian response: the rule is exact, and so is the marginal normal
  V <- exp(2 * q[["betad"]]) * diag(nrow(d)) +
    exp(2 * q[names(q) == "theta"][[1L]]) * outer(d$ga, d$ga, "==") +
    exp(2 * q[names(q) == "theta"][[2L]]) *
      outer(paste(d$ga, d$gb), paste(d$ga, d$gb), "==")
  r <- d$y - q[[1L]] - q[[2L]] * d$x
  ex <- 0.5 * (nrow(d) * log(2 * pi) + as.numeric(determinant(V)$modulus) +
                 drop(crossprod(r, solve(V, r))))
  expect_lt(abs(fn(unname(q)) - ex), 1e-3)
})

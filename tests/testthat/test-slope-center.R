# Rescaling a random slope's
# column by its root mean square leaves it at the same angle to the
# intercept, and on two slopes, a nested term, cs(), gr(by =) and
# trt * year the default stopped 3.8 to 43.7 log-likelihood units short
# on 0.84.0, some with no warning.
# The slopes are now centered on the block's other columns, the
# covariance is mapped back exactly, and the outer Hessian is taken in
# the centered coordinates.

# starts = 0 on every fit (frm_no_starts()): the centered slopes' own route to
# the maximum is the subject, which the start check's refit would replace
frm <- frm_no_starts

slopecenter_data <- function(design, seed, s = 3) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.5)
  b1 <- stats::rnorm(20, 0, 0.5)
  if (design == "two_slopes") {
    z2 <- stats::rnorm(300)
    b2 <- stats::rnorm(20, 0, 0.5)
    return(data.frame(g = g, x1 = 2000 + 3 * z, x2 = 1 + 0.6 * z2,
                      y = 0.5 + b0[g] + (0.3 + b1[g]) * z + b2[g] * z2 +
                        stats::rnorm(300)))
  }
  if (design == "nested") {
    g1 <- factor(rep(1:10, each = 30))
    g2 <- factor(rep(1:3, each = 10, times = 10))
    c0 <- stats::rnorm(10, 0, 0.5)
    c1 <- stats::rnorm(10, 0, 0.5)
    k <- as.integer(interaction(g1, g2)) %% 20 + 1
    return(data.frame(g1 = g1, g2 = g2, x = 2000 + 3 * z,
                      y = 0.5 + c0[g1] + c1[g1] * z + b0[k] + b1[k] * z +
                        0.3 * z + stats::rnorm(300)))
  }
  if (design == "fac") {
    trt <- rep(c(1, 0), length.out = 300)
    bt <- stats::rnorm(20, 0, 0.5)
    return(data.frame(g = g, trt = trt, x = trt * (2000 + 3 * z),
                      y = 0.5 + b0[g] + trt * (0.2 + bt[g]) +
                        trt * (0.3 + b1[g]) * z + stats::rnorm(300)))
  }
  data.frame(g = g, h = factor(ifelse(as.integer(g) <= 10, "a", "b")),
             x = 2000 + s * z,
             y = 0.5 + b0[g] + (0.3 + b1[g]) * z + stats::rnorm(300))
}

# The year design:
# a slope of the response on z, fitted on x = 2000 + s z
year_data <- function(seed, s, family = "gaussian") {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  y <- if (family == "gaussian") eta + stats::rnorm(300) else
    stats::rpois(300, exp(eta))
  data.frame(g = g, x = 2000 + s * z, y = y)
}

# Every warning of `expr`. nlminb stops some of these fits at the maximum
# with "false convergence (8)", which the fit then measures and says
# nothing of; a warning there is a failure.
conditions_of <- function(expr) {
  w <- character(0)
  fit <- withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  })
  list(fit = fit, warnings = w)
}

test_that("a block's slopes are centered and its covariance mapped exactly", {
  # the maps of a centered block: Sigma = T Sigma' T' through the theta
  # of us() at dimension 3 and of cs() at dimension 2, and back
  Tm <- diag(3)
  Tm[1, 2:3] <- c(-667, -1.7)
  Tm[2, 2] <- 1 / 3
  Tm[3, 3] <- 1 / 0.6
  sig <- function(v, kind, d) {
    M <- autoscale_theta_root(v, kind, d)
    M %*% t(M)
  }
  for (cs in list(list("us", 3L, c(0.3, -0.2, 0.1, 0.4, -0.7, 0.2), Tm),
                  list("cs2", 2L, c(-0.4, 0.2, 1.3), Tm[1:2, 1:2]))) {
    cb <- list(kind = cs[[1]], dim = cs[[2]], T = cs[[4]])
    mp <- autoscale_block_maps(cb)
    v <- cs[[3]]
    w <- mp$to_raw(v)
    S <- cb$T %*% sig(v, cb$kind, cb$dim) %*% t(cb$T)
    expect_lt(max(abs(sig(w, cb$kind, cb$dim) / S - 1)), 1e-10,
              label = cs[[1]])
    expect_lt(max(abs(mp$to_c(w) - v)), 1e-10, label = cs[[1]])
  }
  # the plan: both slopes of a two-slope block are centered on the
  # intercept, and the block's map is that change of columns
  d <- slopecenter_data("two_slopes", 2)
  fr <- frm(y ~ 1 + (1 + x1 + x2 | g), data = d, dry_run = "frame")
  zz <- autoscale_plan(fr)$y.mu$z
  expect_length(zz, 2L)
  cb <- zz[[1]]$cblock
  expect_identical(cb$kind, "us")
  expect_equal(cb$T[1, 2:3], -c(mean(d$x1) / stats::sd(d$x1),
                                mean(d$x2) / stats::sd(d$x2)),
               tolerance = 1e-10)
  expect_equal(diag(cb$T), c(1, 1 / stats::sd(d$x1), 1 / stats::sd(d$x2)),
               tolerance = 1e-10)
  # a diagonal block is not centered: centered, it would be another model
  fr <- frm(y ~ 1 + (1 + x1 || g), data = d, dry_run = "frame")
  expect_true(all(vapply(autoscale_plan(fr)$y.mu$z,
                         function(e) is.null(e$cblock), NA)))
  # trt * year: the fixed column is centered on the intercept and trt,
  # and so is the random one, whose ratio then sees the angle to both
  d <- slopecenter_data("fac", 2)
  fr <- frm(y ~ trt + x + (1 + trt + x | g), data = d, dry_run = "frame")
  pl <- autoscale_plan(fr)$y.mu
  expect_length(pl$base, 2L)
  on <- d$trt == 1
  expect_equal(unname(pl$scale), stats::sd(d$x[on]) * sqrt(149 / 298),
               tolerance = 1e-10)
  expect_gt(pl$z[[1]]$ratio, 100)
  expect_false(is.null(autoscale_decide(fr, frmtmb_control(), FALSE)))
  # the absent case: an intercept alone keeps the mean and sd as before
  d$x2 <- stats::rnorm(300)
  fr <- frm(y ~ x2 + (1 | g), data = d, dry_run = "frame")
  pl <- autoscale_plan(fr)$y.mu
  expect_null(pl$cmat)
  expect_identical(pl$center, mean(d$x2))
  expect_identical(pl$scale, stats::sd(d$x2))
})

test_that("slopes near their intercept's span reach the maximum", {
  skip_on_cran()
  # each was short on 0.84.0, by 43.7 (silent), 9.37, 41.1, 15.6
  # (silent) and 3.84 units. trt * year at seed
  # 9 reaches the maximum too, but warns there on 6 of 21 roundings
  # (filed in the test backlog)
  cases <- list(
    list("two_slopes", 2, y ~ 1 + (1 + x1 + x2 | g)),
    list("nested", 3, y ~ 1 + (1 + x | g1 / g2)),
    list("grby", 2, y ~ 1 + cs(1 + x | g)),
    list("grby", 7, y ~ 1 + (1 + x | gr(g, by = h))),
    list("fac", 2, y ~ trt + x + (1 + trt + x | g)))
  for (cs in cases) {
    info <- paste(cs[[1]], cs[[2]], deparse(cs[[3]]))
    d <- slopecenter_data(cs[[1]], cs[[2]])
    # the same model on the centered, standardized column (on the
    # treated rows for trt * year, whose x is 0 elsewhere)
    dz <- d
    on <- if (cs[[1]] == "fac") d$trt == 1 else rep(TRUE, nrow(d))
    for (v in intersect(c("x", "x1", "x2"), names(d))) {
      dz[[v]][on] <- (d[[v]][on] - mean(d[[v]][on])) / stats::sd(d[[v]][on])
    }
    got <- conditions_of(frm(cs[[3]], data = d))
    fz <- frm(cs[[3]], data = dz)
    lz <- as.numeric(logLik(fz))
    expect_true(isTRUE(got$fit$autoscaled), label = info)
    expect_lt(lz - as.numeric(logLik(got$fit)), 1e-8 * abs(lz), label = info)
    expect_identical(got$warnings, character(0), label = info)
  }
})

test_that("a year slope's standard errors are those of its centered twin", {
  skip_on_cran()
  # On 0.84.0 the fixed intercept's SE was 0.63 percent low,
  # the fitted values' up to 2.9 percent off, the sds' 19 percent low and
  # the correlation's NaN, with a warning that theta_3 was flat.
  # Each is invariant to the column's affine
  # change. The twin's sds and correlation in x's units take their SEs
  # by the delta method through A = [[1, -m/s], [0, 1/s]]
  rel <- function(a, b) max(abs(a - b) / abs(b))
  for (cs in list(list(2, 3, y ~ 1 + (1 + x | g), "gaussian"),
                  list(3, 1, y ~ 1 + (1 + x | g), "gaussian"),
                  list(2, 3, y ~ x + (1 + x | g), "gaussian"),
                  list(2, 3, y ~ 1 + (1 + x | g), "poisson"))) {
    info <- paste(cs[[1]], cs[[2]], deparse(cs[[3]]), cs[[4]])
    d <- year_data(cs[[1]], cs[[2]], cs[[4]])
    m <- mean(d$x)
    sx <- stats::sd(d$x)
    dz <- d
    dz$x <- (d$x - m) / sx
    fam <- if (cs[[4]] == "gaussian") gaussian() else poisson()
    got <- conditions_of(frm(cs[[3]], family = fam, data = d))
    fd <- got$fit
    fz <- frm(cs[[3]], family = fam, data = dz)
    expect_identical(got$warnings, character(0), label = info)
    if (!"x" %in% rownames(fixef(fd))) {
      # the fixed intercept is the same parameter in both fits
      expect_lt(rel(fixef(fd)["Intercept", "Est.Error"],
                    fixef(fz)["Intercept", "Est.Error"]), 1e-3,
                label = paste(info, "fixef SE"))
    }
    expect_lt(rel(fitted(fd)[, "Est.Error"], fitted(fz)[, "Est.Error"]),
              1e-3, label = paste(info, "fitted SE"))
    vd <- VarCorr(fd)$g
    it <- which(names(fz$opt$par) == "theta")
    th <- fz$opt$par[it]
    V <- sdr_of(fz)$cov.fixed[it, it]
    A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
    nat <- function(t) {
      r <- t[3] / sqrt(1 + t[3]^2)
      S <- diag(exp(t[1:2])) %*% matrix(c(1, r, r, 1), 2) %*%
        diag(exp(t[1:2]))
      S <- A %*% S %*% t(A)
      c(sqrt(diag(S)), S[1, 2] / sqrt(S[1, 1] * S[2, 2]))
    }
    J <- vapply(1:3, function(k) {
      e <- replace(numeric(3), k, 1e-6)
      (nat(th + e) - nat(th - e)) / 2e-6
    }, numeric(3))
    se_ref <- sqrt(diag(J %*% V %*% t(J)))
    se_d <- c(vd$sd[, "Est.Error"], vd$cor[1, "Est.Error", 2])
    expect_true(all(is.finite(se_d)), label = info)
    expect_lt(rel(se_d, se_ref), 1e-2, label = paste(info, "VarCorr SE"))
  }
})

test_that("a correlation far out in a year's units is not an edge", {
  # The correlation of the year design's fit is -0.9999995 in x's units, its
  # parameter at -1047, past the clamp; in the centered coordinates it
  # is inside it, so se_cor_inner_centered() names it
  d <- year_data(2, 3)
  f <- frm(y ~ 1 + (1 + x | g), data = d)
  j <- which(names(f$opt$par) == "theta")[3]
  expect_gt(abs(f$opt$par[[j]]), se_cor_clamp_theta())
  # on 0.84.0 the check called it flat and lost its standard error
  expect_false(se_edge_cor(f, length(f$opt$par))[j])
  expect_length(sdr_of(f)$se_lost, 0L)
  expect_identical(se_cor_inner_centered(f, f$estimates$theta), j)
  # the absent cases: a slope proportional to its intercept in the
  # centered coordinates puts the
  # correlation at its limit there too, and a column near its spread's
  # scale has no centered block at all
  set.seed(1)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.6)
  d2 <- data.frame(g = g, x = 2000 + 3 * z,
                   y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z +
                     stats::rnorm(300))
  # it warns where its twin gives the boundary message, on 0.84.0 too
  # (filed LOW)
  f2 <- allow_warnings(frm(y ~ 1 + (1 + x | g), data = d2),
                      c("Optimizer did not report convergence",
                        "Large maximum absolute gradient"))
  expect_identical(se_cor_inner_centered(f2, f2$estimates$theta),
                   integer(0))
  d3 <- year_data(2, 3)
  d3$x <- d3$x - 2000
  f3 <- frm(y ~ 1 + (1 + x | g), data = d3)
  expect_null(outer_re_basis(f3))
})

test_that("a raw quadratic in a year beside a year slope keeps its SEs", {
  skip_on_cran()
  # y ~ x + I(x^2) + (1 + x | g), x = 2000 + 3 z: the fixed design and the
  # covariance block are both ill-conditioned. A first build of the
  # Hessian in the centered coordinates dropped the design's own, and
  # the fixed-effect SEs came out 2.75 times the twin's with no warning
  # (seed 7) or NaN with a false gradient warning (seed 8), and the
  # default kept a fit 14.3 units short (seed 9); 0.84.0 was right on
  # all three
  rel <- function(a, b) max(abs(a - b) / abs(b))
  fo <- y ~ x + I(x^2) + (1 + x | g)
  for (seed in 7:9) {
    d <- year_data(seed, 3)
    m <- mean(d$x)
    s <- stats::sd(d$x)
    dz <- d
    dz$x <- (d$x - m) / s
    got <- conditions_of(frm(fo, data = d))
    fd <- got$fit
    fz <- frm(fo, data = dz)
    lz <- as.numeric(logLik(fz))
    expect_lt(lz - as.numeric(logLik(fd)), 1e-8 * abs(lz), label = seed)
    expect_identical(got$warnings, character(0), label = seed)
    # the twin's coefficients in x's units: x = m + s u
    B <- rbind(c(1, -m / s, m^2 / s^2), c(0, 1 / s, -2 * m / s^2),
               c(0, 0, 1 / s^2))
    Vz <- vcov(fz)[1:3, 1:3]
    se_ref <- sqrt(diag(B %*% Vz %*% t(B)))
    expect_lt(rel(fixef(fd)[1:3, "Est.Error"], se_ref), 1e-3,
              label = paste(seed, "fixef SE"))
    expect_lt(rel(fitted(fd)[, "Est.Error"], fitted(fz)[, "Est.Error"]),
              1e-3, label = paste(seed, "fitted SE"))
  }
})

test_that("a fit far out is reported at the pre-fit's mapped optimum", {
  skip_on_cran()
  # trt * year, seed 9: in the year's units the correlation parameters
  # run to the noise of the user's objective, and the fit there stopped
  # at "false convergence (8)" with two standard errors lost on 6 of 21
  # roundings. It is now reported at the
  # pre-fit's optimum mapped back, with the pre-fit's curvature
  # (autoscale_route_b(); the user's decision of 2026-11-24)
  d <- slopecenter_data("fac", 9)
  # rounding k = 2 of that script, one where the present route warns
  # (k = 2, 3, 5, 10, 16 and 19 of 0 to 20)
  d$y <- d$y * (1 + 2e-15 * 2)
  dz <- d
  on <- d$trt == 1
  dz$x[on] <- (d$x[on] - mean(d$x[on])) / stats::sd(d$x[on])
  fo <- y ~ trt + x + (1 + trt + x | g)
  got <- conditions_of(frm(fo, data = d))
  f <- got$fit
  fz <- frm(fo, data = dz)
  lz <- as.numeric(logLik(fz))
  expect_false(is.null(f$opt$prefit_point))
  expect_identical(got$warnings, character(0))
  expect_lt(lz - as.numeric(logLik(f)), 1e-8 * abs(lz))
  expect_lt(max(abs(fitted(f)[, "Est.Error"] / fitted(fz)[, "Est.Error"] -
                      1)), 1e-3)
  # the gradient verdict reads the pre-fit's gradient taken to x's
  # units, and a Newton step from there gains nothing
  expect_false(isTRUE(grad_verdict(f)$warn))
  # the absent cases: a prior acts on the pre-fit's own coordinates, so
  # the present route stands, as it does without a pre-fit
  fp <- allow_warnings(
    frm(fo, data = d, prior = set_prior("normal(0, 100)", class = "b")),
    c("Optimizer did not report convergence",
      "Standard errors are not available",
      "Large maximum absolute gradient"))
  expect_null(fp$opt$prefit_point)
  ff <- allow_warnings(
    frm(fo, data = d, control = frmtmb_control(autoscale = FALSE)),
    c("Optimizer did not report convergence",
      "Standard errors are not available",
      "Large maximum absolute gradient"))
  expect_null(ff$opt$prefit_point)
})

test_that("a year slope proportional to its intercept is a boundary fit", {
  skip_on_cran()
  # The correlation is 1 in the centered coordinates, where the pre-fit
  # stops at code 1 with a singular curvature. The fit in the year's
  # units warned "false convergence (8)" and a gradient of 2.9e5 to
  # 6.1e6, where the standardized twin gives the boundary message; it is
  # now reported at the pre-fit's point with the pre-fit's verdict, and
  # its covariance is the pre-fit's taken through the map
  bnd <- function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    b0 <- stats::rnorm(20, 0, 0.6)
    data.frame(g = g, x = 2000 + 3 * z,
               y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z +
                 stats::rnorm(300))
  }
  twin <- function(d) {
    d$x <- (d$x - mean(d$x)) / stats::sd(d$x)
    d
  }
  held <- function(expr) {
    w <- character(0)
    m <- character(0)
    v <- withCallingHandlers(expr, warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }, message = function(cnd) {
      m <<- c(m, paste(class(cnd)[1L], conditionMessage(cnd)))
      invokeRestart("muffleMessage")
    })
    list(fit = v, warnings = w, messages = m)
  }
  fo <- y ~ 1 + (1 + x | g)
  d <- bnd(1)
  got <- held(frm(fo, data = d))
  tw <- held(frm(fo, data = twin(d)))
  f <- got$fit
  fz <- tw$fit
  expect_true(isTRUE(f$opt$prefit_point$boundary))
  expect_identical(got$warnings, character(0))
  expect_length(tw$messages, 1L)
  expect_match(tw$messages,
               paste("^frmtmb_cert_edge Boundary [(]singular[)] fit:",
                     "cor_g__Intercept__x is at the limit"))
  expect_identical(got$messages, tw$messages)
  expect_identical(sdr_of(f)$se_lost, sdr_of(fz)$se_lost)
  expect_false(isTRUE(grad_verdict(f)$warn))
  # diagnose() reports the gradient the fit was judged on, the centered
  # one, and not the column's, which runs off along the boundary
  dg <- diagnose(f, quiet = TRUE)
  expect_identical(dg$max_grad, f$opt$prefit_point$grad)
  expect_lt(dg$max_grad, f$control$grad_tol)
  expect_true(is.na(dg$worst_grad))
  lz <- as.numeric(logLik(fz))
  expect_lt(abs(as.numeric(logLik(f)) - lz), 1e-8 * abs(lz))
  # the slope's sd keeps its error, in the year's units
  sx <- stats::sd(d$x)
  ez <- VarCorr(fz)$g$sd["x", "Est.Error"]
  expect_lt(abs(VarCorr(f)$g$sd["x", "Est.Error"] * sx / ez - 1), 1e-3)
  expect_lt(max(abs(fitted(f)[, "Est.Error"] /
                      fitted(fz)[, "Est.Error"] - 1)), 1e-3)
  # the absent cases: an interior maximum takes the route as before, and
  # a pre-fit stopped short in the centered coordinates still warns
  f2 <- held(frm(fo, data = bnd(2)))
  expect_false(is.null(f2$fit$opt$prefit_point))
  expect_null(f2$fit$opt$prefit_point$boundary)
  expect_identical(f2$warnings, character(0))
  # the short stop is the subject, which the start check would repair
  short <- frmtmb_control(optCtrl = list(iter.max = 8, eval.max = 12),
                          starts = 0)
  fs <- allow_warnings(
    suppressMessages(frm(fo, data = d, control = short)),
    c("Optimizer did not report convergence",
      "Large maximum absolute gradient"),
    require = "Optimizer did not report convergence")
  expect_null(fs$opt$prefit_point)
})

test_that("a correlation at its limit only when centered is not a boundary", {
  skip_on_cran()
  # x = 2 + trt + 0.01 z: the pre-fit stops with its correlation
  # parameter at 148 (rho 1 - 2.3e-5), which is 23.2 in x's units, short
  # of the clamp. Reported there, the SEs read off the column's own check
  # were 0.6 percent off the standardized twin's
  set.seed(4)
  g <- factor(rep(1:20, each = 15))
  trt <- rep(c(TRUE, FALSE), length.out = 300)
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.5)[g]
  b1 <- stats::rnorm(20, 0, 0.5)[g]
  x <- 2 + trt + 0.01 * z
  d <- data.frame(g = g, x = x,
                  y = 0.5 + b0 + (0.3 + b1) * (x - 2) + stats::rnorm(300))
  fo <- y ~ x + (1 + x | g)
  f <- allow_boundary(frm(fo, data = d))
  expect_null(f$opt$prefit_point$boundary)
  # the condition is there: the pre-fit is a boundary stop by its own
  # check, and only the clamp in x's units refuses it
  plan <- autoscale_decide(f$frame, frmtmb_control(autoscale = TRUE), FALSE)
  pre <- autoscale_prefit(f$spec, f$frame, f$bform, f$call, REML = FALSE,
                          start = NULL, control = f$control, lower = NULL,
                          upper = NULL, prior = NULL, quadrature = FALSE,
                          plan = plan)
  bnd <- autoscale_fit_boundary(pre$fit)
  expect_true(isTRUE(bnd))
  ps <- outer_from_template(pre$template, f$obj, f$frame)
  L <- match(names(attr(bnd, "se")$lost), outer_par_names(pre$fit))
  expect_gt(abs(pre$fit$opt$par[L]), se_cor_clamp_theta())
  expect_lt(abs(ps[L]), se_cor_clamp_theta())
})

test_that("the starts of a boundary fit are compared on the centered tape", {
  # A start's own objective is on the column's tape, which near a
  # singular covariance read up to 1.9e-3 above its point's centered
  # value, more than grad_tol; a boundary fit carries the centered value.
  # Fits stand in for the three outcomes of that comparison
  local_mocked_bindings(autoscale_centered_value = function(fit) fit$cv,
                        autoscale_fit_sound = function(fit) FALSE,
                        .package = "frmtmb")
  fake <- function(objective, cv, boundary = FALSE) {
    structure(list(opt = list(objective = objective, prefit_point =
                                if (boundary) list(boundary = TRUE)),
                   cv = cv, REML = FALSE), class = "frmtmb_fit")
  }
  own_fit <- fake(100, NA, boundary = TRUE)
  starts <- function(cand) {
    run <- function(ctl, tpl, own = FALSE, beat = NULL) {
      if (own) own_fit else cand
    }
    autoscale_starts(run, function(plan) list(template = 1),
                     frmtmb_control(),
                     list(engaged = FALSE, ms = "plan", rob = NULL))
  }
  # better by 0.01 on its own tape, worse by 1e-3 centered: kept out
  expect_identical(starts(fake(99.99, 100.001))$opt$objective, 100)
  # no centered value: not kept on the other scale
  expect_identical(starts(fake(99.99, NA))$opt$objective, 100)
  # truly better: kept, and said
  expect_message(kept <- starts(fake(99.99, 99.99)),
                 class = "frmtmb_cert_moved")
  expect_identical(kept$opt$objective, 99.99)
})

test_that("a start that cannot be kept is told so before its checks", {
  # the checks of a dropped start cost up to as much as its run
  local_mocked_bindings(autoscale_centered_value = function(fit) fit$cv,
                        autoscale_fit_sound = function(fit) FALSE)
  fake <- function(objective, cv = NULL, point = NULL) {
    structure(list(opt = list(objective = objective, prefit_point = point),
                   cv = cv, REML = FALSE), class = "frmtmb_fit")
  }
  seen <- new.env()
  starts <- function(own_fit, cand) {
    seen$beat <- list()
    run <- function(ctl, tpl, own = FALSE, beat = NULL) {
      if (own) return(own_fit)
      seen$beat <- c(seen$beat, list(beat))
      cand
    }
    autoscale_starts(run, function(plan) list(template = 1),
                     frmtmb_control(),
                     list(engaged = TRUE, ms = "mean", rob = "median"))
  }
  expect_identical(starts(fake(100), fake(99.9995))$opt$objective, 100)
  expect_equal(seen$beat, list(100 - 1e-3, 100 - 1e-3))
  expect_message(kept <- starts(fake(100), fake(99.9)),
                 class = "frmtmb_cert_moved")
  expect_identical(kept$opt$objective, 99.9)
  # against a boundary fit the centered value decides, so every start is
  # checked
  starts(fake(100, point = list(boundary = TRUE)), fake(100.1, 100.1))
  expect_identical(seen$beat, list(NULL, NULL))
  # an interior pre-fit's objective is on the centered tape too: a start
  # below it on the column's tape alone is not a higher maximum
  own <- fake(100, point = list(pc = 1))
  expect_identical(starts(own, fake(99.99, 100.0004))$opt$objective, 100)
  expect_message(starts(own, fake(99.99, 99.99)),
                 class = "frmtmb_cert_moved")
})

test_that("a dropped start is returned without its convergence check", {
  set.seed(1)
  d <- data.frame(g = factor(rep(1:12, each = 8)), z = stats::rnorm(96))
  d$x <- 2000 + 3 * d$z
  d$y <- stats::rnorm(12)[d$g] + d$z * (1 + stats::rnorm(12, 0, 0.5)[d$g]) +
    stats::rnorm(96)
  n <- new.env()
  chk <- check_convergence
  fits <- function(gate) {
    n$n <- 0L
    starts <- autoscale_starts
    f <- with_mocked_bindings(
      frm(y ~ x + (1 + x | g), data = d),
      check_convergence = function(...) {
        n$n <- n$n + 1L
        chk(...)
      },
      autoscale_starts = function(run, prefit, control, st, vb = 0L) {
        starts(function(ctl, tpl, own = FALSE, beat = NULL) {
          run(ctl, tpl, own = own, beat = if (gate) beat)
        }, prefit, control, st, vb)
      })
    list(f = f, n = n$n)
  }
  on <- fits(TRUE)
  off <- fits(FALSE)
  # the plain fit and the one from the median, both at the default's end
  expect_identical(off$n - on$n, 2L)
  expect_identical(on$f$opt$par, off$f$opt$par)
  expect_identical(on$f$opt$objective, off$f$opt$objective)
})

test_that("a boundary pre-fit is judged by its Newton gain", {
  skip_on_cran()
  # slopes proportional to their intercepts: the correlation runs to 1 and
  # the pre-fit stops with a gradient above grad_tol (1e-3 to 8e-2) that a
  # Newton step gains 1e-8 to 2e-5 from. Refused by the gradient's size,
  # these fits stopped on the column's tape, up to 6e-3 above their
  # point's value, and warned; the fit on z gives the boundary message
  slopes <- function(fam, seed) {
    set.seed(seed)
    g <- factor(rep(1:25, each = 12))
    z <- stats::rnorm(300)
    b0 <- stats::rnorm(25)
    d <- data.frame(g = g, z = z, x = 1990 + 5 * z)
    d$y <- if (fam == "binomial") {
      stats::rbinom(300, 20, stats::plogis(0.7 * b0[g] + 0.5 * b0[g] * z))
    } else {
      1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(300)
    }
    d
  }
  taken <- 0L
  for (cs in list(list("binomial", 4), list("binomial", 6),
                  list("gaussian", 4), list("gaussian", 6))) {
    d0 <- slopes(cs[[1]], cs[[2]])
    bin <- cs[[1]] == "binomial"
    ft <- function(f, d) {
      frm(f, data = d, family = if (bin) binomial() else gaussian(),
          REML = !bin)
    }
    lhs <- if (bin) "y | trials(20) ~ " else "y ~ "
    twin <- allow_boundary(ft(stats::as.formula(
      paste0(lhs, "z + (1 + z | g)")), d0))
    for (k in 0:2) {
      d <- d0
      # a count takes no rounding draw, its column does
      v <- if (bin) "x" else "y"
      d[[v]] <- d[[v]] * (1 + 2e-15 * k)
      warned <- 0L
      f <- withCallingHandlers(
        allow_boundary(ft(stats::as.formula(
          paste0(lhs, "x + (1 + x | g)")), d)),
        warning = function(w) {
          warned <<- 1L
          invokeRestart("muffleWarning")
        })
      # a pre-fit that did stop short is refused, and the fit says so
      if (!isTRUE(f$opt$prefit_point$boundary)) next
      taken <- taken + 1L
      expect_identical(warned, 0L)
      # REML's constant for the column's map is log(5)
      expect_lt(abs(f$opt$objective - twin$opt$objective -
                      if (bin) 0 else log(5)), 1e-3)
      expect_equal(5 * fixef(f)["x", "Est.Error"],
                   fixef(twin)["z", "Est.Error"], tolerance = 1e-3)
    }
  }
  # judged by the size of the gradient, most of the 12 were refused
  expect_gt(taken, 8L)
})

test_that("a year over a few months keeps its group effects' SEs", {
  skip_on_cran()
  # x = 2000 + s z at s = 0.1 and 0.03, a decimal date over a few months.
  # The joint precision of the user's tape loses digits near a singular
  # Sigma, and the in-sample fitted() SEs, which read it, came out up to
  # 1.16 off at s = 0.1 and 1280 times at s = 0.03, with no warning
  # They and ranef()'s conditional
  # SDs are now taken on the centered tape and mapped exactly. The
  # twin's in x's units: b = A b' with A = [[1, -m/s], [0, 1/s]]
  for (s in c(0.1, 0.03)) {
    d <- year_data(12, s)
    m <- mean(d$x)
    sx <- stats::sd(d$x)
    dz <- d
    dz$x <- (d$x - m) / sx
    got <- conditions_of(frm(y ~ x + (1 + x | g), data = d))
    fd <- got$fit
    fz <- frm(y ~ x + (1 + x | g), data = dz)
    expect_identical(got$warnings, character(0), label = s)
    r <- fitted(fd)[, "Est.Error"] / fitted(fz)[, "Est.Error"]
    expect_lt(max(abs(r - 1)), 1e-3, label = paste(s, "fitted SE"))
    cs <- unname(ranef(fd)$g[, "Est.Error", ])
    jc <- get_joint_cov(fz)
    bj <- which(jc$names == "b")
    A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
    ref <- t(vapply(seq_len(nrow(cs)), function(l) {
      sqrt(diag(jc_quad(jc, A, bj[2 * l - 1:0])))
    }, numeric(2)))
    expect_lt(max(abs(cs / ref - 1)), 1e-3, label = paste(s, "condSD"))
  }
  # without route (b), on the user's optimum (autoscale = FALSE): the
  # outer Hessian is the centered tape's at the fit's point mapped. On
  # the user's tape it was differenced along U, and the fitted() SEs
  # were 1.6e-2 off at s = 1 with no warning
  d <- year_data(11, 1)
  dz <- d
  dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
  ff <- frm(y ~ x + (1 + x | g), data = d,
            control = frmtmb_control(autoscale = FALSE))
  fz <- frm(y ~ x + (1 + x | g), data = dz)
  expect_null(ff$opt$prefit_point)
  expect_false(is.null(outer_re_basis(ff)))
  r <- fitted(ff)[, "Est.Error"] / fitted(fz)[, "Est.Error"]
  expect_lt(max(abs(r - 1)), 1e-3, label = "autoscale = FALSE fitted SE")
  # under a prior the centered tape carries the prior's Hessian, and the
  # readers are as accurate and as quiet as without one; the warning
  # fired on every such fit before
  pr <- set_prior("normal(0, 1000)", class = "b")
  fp <- frm(y ~ x + (1 + x | g), data = year_data(12, 1), prior = pr)
  fpz <- frm(y ~ x + (1 + x | g), data = {
    dd <- year_data(12, 1)
    dd$x <- (dd$x - mean(dd$x)) / stats::sd(dd$x)
    dd
  }, prior = pr)
  expect_no_warning(rp <- fitted(fp)[, "Est.Error"])
  expect_lt(max(abs(rp / fitted(fpz)[, "Est.Error"] - 1)), 1e-3,
            label = "prior fitted SE")
  # REML integrates beta on the centered tape as well: its readers are as
  # accurate and as quiet. Without the tape they warned on every such fit,
  # at fitted() SE errors of 1.8e-10 at a slope ratio of 7
  for (s in c(1, 0.03)) {
    d <- year_data(12, s)
    dz <- d
    dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
    fr <- frm(y ~ x + (1 + x | g), data = d, REML = TRUE)
    frz <- frm(y ~ x + (1 + x | g), data = dz, REML = TRUE)
    expect_no_warning(vr <- vcov(fr))
    expect_no_warning(er <- fitted(fr)[, "Est.Error"])
    expect_lt(max(abs(er / fitted(frz)[, "Est.Error"] - 1)), 1e-4,
              label = paste(s, "REML fitted SE"))
    expect_lt(abs(sqrt(vr[2, 2]) * stats::sd(d$x) /
                    sqrt(vcov(frz)[2, 2]) - 1), 1e-4,
              label = paste(s, "REML vcov"))
  }
  # a prior on an integrated coefficient has no centered tape: there the
  # readers say that they read the user's tape
  fpr <- frm(y ~ x + (1 + x | g), data = year_data(12, 1), REML = TRUE,
             prior = pr)
  expect_warning(fitted(fpr), class = "frmtmb_cert_se")
  # the readers solve the centered precision sparse at any size. Above
  # the dense factor's limit they inverted it in the user's coordinates,
  # and the fitted() SEs were 1.5e-3 to 3.7e-2 off at s = 0.03 and 0.01,
  # with the lossy warning; the probe of that inverse, a second dense
  # inverse, is not taken
  for (s in c(0.03, 3)) {
    d <- year_data(12, s)
    dz <- d
    dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
    fz3 <- frm(y ~ x + (1 + x | g), data = dz)
    withr::with_options(list(frmtmb.joint_root_max = 10L), {
      f3 <- frm(y ~ x + (1 + x | g), data = d)
      expect_no_warning(e3 <- fitted(f3)[, "Est.Error"])
      expect_true(jc_is_sparse(get_joint_cov(f3)), label = paste(s, "route"))
    })
    expect_null(f3$cache$joint_checked)
    # 1.5e-3 off at s = 0.03 in the user's coordinates, 8.6e-11 here
    expect_lt(max(abs(e3 / fitted(fz3)[, "Est.Error"] - 1)), 1e-6,
              label = paste(s, "fitted SE above the limit"))
  }
  # below the limit the same route, with no dense factor kept
  f5 <- frm(y ~ x + (1 + x | g), data = year_data(12, 0.03))
  expect_true(jc_is_sparse(get_joint_cov(f5)))
  expect_null(sdr_of(f5)$joint_root)
})

test_that("marginaleffects reads a centered fit's covariance where it can", {
  skip_on_cran()
  skip_if_not_installed("marginaleffects")
  # Every fit with a centered block holds its covariance as a factor, and
  # get_vcov() refused any factor: predictions() were NaN on every row
  # of an age slope (ratio 4) and a year slope (ratio 697), where 0.84.0
  # gave them within 5e-6 and 9.6e-5. A gate on the cancellation then
  # refused averages accurate to 1e-7. marginaleffects now
  # differentiates in the centered coordinates, scaled by their SEs
  # (interop_centered()), and the cluster sandwich takes its scores on the
  # centered tape: with vcov = ~ g the SEs were 6.5e-3 off at s = 0.03
  for (cs in list(c(40, 10), c(2000, 3), c(2000, 0.3), c(2000, 0.03),
                  c(2000, 0.01))) {
    set.seed(11)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
      stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
    d <- data.frame(g = g, x = cs[1] + cs[2] * z, y = eta + stats::rnorm(300))
    dz <- d
    dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
    f <- frm(y ~ x + (1 + x | g), data = d)
    fz <- frm(y ~ x + (1 + x | g), data = dz)
    info <- paste(cs, collapse = " + z * ")
    for (vc in list(TRUE, ~ g)) {
      expect_no_warning(a <- marginaleffects::predictions(f, vcov = vc))
      b <- marginaleffects::predictions(fz, vcov = vc)
      expect_lt(max(abs(a$std.error / b$std.error - 1)), 1e-4,
                label = paste(info, deparse(vc)))
    }
    expect_no_warning(a <- marginaleffects::avg_predictions(f))
    b <- marginaleffects::avg_predictions(fz)
    expect_lt(abs(a$std.error / b$std.error - 1), 1e-4,
              label = paste(info, "average"))
    # a test of the slope reads its own entry of the covariance, in the
    # model's coordinates; it was NaN at s <= 0.1
    # (marginaleffects' own advice on positional names, once per session)
    a <- allow_warnings(marginaleffects::hypotheses(f, "b2 = 0"),
                        "check the order of estimates")
    b <- suppressWarnings(marginaleffects::hypotheses(fz, "b2 = 0"))
    expect_lt(abs(a$std.error * stats::sd(d$x) / b$std.error - 1), 1e-4,
              label = paste(info, "test of the slope"))
  }
  # under REML the coefficients are integrated with the group effects, and
  # the fit keeps no dense factor of their joint covariance: marginaleffects
  # reads them from the centered precision
  set.seed(11)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  d <- data.frame(g = g, x = 2000 + 0.3 * z, y = eta + stats::rnorm(300))
  dz <- d
  dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
  f <- frm(y ~ x + (1 + x | g), data = d, REML = TRUE)
  fz <- frm(y ~ x + (1 + x | g), data = dz, REML = TRUE)
  expect_null(sdr_joint_of(f)$joint_root)
  expect_no_warning(a <- marginaleffects::predictions(f))
  b <- marginaleffects::predictions(fz)
  expect_lt(max(abs(a$std.error / b$std.error - 1)), 1e-4,
            label = "REML predictions")
  expect_no_warning(a <- marginaleffects::avg_predictions(f))
  b <- marginaleffects::avg_predictions(fz)
  expect_lt(abs(a$std.error / b$std.error - 1), 1e-4,
            label = "REML average")
})

test_that("a zero variance outside the centered slope keeps the route", {
  # A flat s(w) or a (1 | h) with no variance beside a year slope sent the
  # fit back to the tape in the year's units, whose gradient there is
  # rounding (up to 8e4): fits at the maximum warned that they had stopped
  # short. The standardized column gives the same model
  skip_on_cran()
  set.seed(901)
  g <- factor(rep(1:20, each = 15))
  h <- factor(sample(rep(1:10, 30)))
  z <- stats::rnorm(300)
  d <- data.frame(g = g, h = h, w = stats::runif(300), x = 2000 + 0.03 * z)
  d$y <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    (0.3 + stats::rnorm(20, 0, 0.5)[g]) * z + stats::rnorm(300)
  dz <- d
  dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
  for (fo in list(y ~ s(w) + x + (1 + x | g), y ~ x + (1 + x | g) + (1 | h))) {
    f <- allow_boundary(frm(fo, data = d))
    fz <- allow_boundary(frm(fo, data = dz))
    # the condition: a pre-fit stop at a boundary, reported there
    expect_true(isTRUE(f$opt$prefit_point$boundary))
    expect_identical(f$cert$level, fz$cert$level)
    expect_lt(abs(as.numeric(logLik(f) - logLik(fz))), 1e-9)
    # 1.6e-5 and 2.5e-5 off on the year's own tape
    expect_lt(max(abs(fitted(f)[, "Est.Error"] /
                        fitted(fz)[, "Est.Error"] - 1)), 1e-6)
    expect_identical(names(f$cache$se_boundary_kind),
                     names(fz$cache$se_boundary_kind))
  }
})

test_that("raw powers beside a year's slope keep the twin's REML errors", {
  # the centered tape held the powers' coefficients as they are, where the
  # user's tape takes the design's coordinates, and a row of its Hessian
  # that the differences do not resolve was not measured again: the first
  # threshold's standard error was 0.88 to 1.28 times the twin's or lost,
  # and at degree 7 a gaussian fit lost every coefficient's
  skip_on_cran()
  set.seed(1)
  n <- 300L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(1:30, length.out = n)))
  z <- stats::rnorm(n)
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  s <- stats::rnorm(30, 0, 0.4)[d$g]
  e <- 0.8 * (sin(3 * d$x) + u + s * z)
  d$o <- ordered(cut(e + stats::rlogis(n), c(-Inf, -0.5, 0.3, 1.1, Inf),
                     labels = 1:4))
  d$y <- e + stats::rnorm(n, 0, 0.5)
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  fit <- function(y, deg, v, family) {
    d$v <- v
    fo <- stats::as.formula(paste(y, "~", paste0("x", 1:deg, collapse = "+"),
                                  "+ (1 + v | g)"))
    frm(fo, data = d, family = family, REML = TRUE,
        control = frmtmb_control(starts = 0))
  }
  expect_no_warning(a <- fit("o", 6, 2000 + 3 * z, cumulative()))
  b <- fit("o", 6, 3 * z, cumulative())
  # the threshold, and the slope's sd and correlation past the intercept's
  se <- function(f) {
    suppressWarnings(sqrt(diag(stats::vcov(f, full = TRUE))))
  }
  expect_equal(unname(se(a))[4], unname(se(b))[4], tolerance = 1e-3)
  expect_no_warning(a <- fit("y", 7, 2000 + 3 * z, gaussian()))
  b <- fit("y", 7, 3 * z, gaussian())
  keep <- paste0("x", 1:7)
  expect_equal(fixef(a)[keep, "Est.Error"], fixef(b)[keep, "Est.Error"],
               tolerance = 1e-4)
  expect_equal(frm_linpred(a, se = TRUE)$se.fit,
               frm_linpred(b, se = TRUE)$se.fit, tolerance = 1e-4)
})
test_that("a REML threshold too flat for its gradient reaches the maximum", {
  # the first threshold's curvature is 1.5e-9 here, so the stop at its start
  # had a gradient below grad_tol 0.066 short of the maximum
  skip_on_cran()
  set.seed(7)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(1:30, length.out = 300)))
  z <- stats::rnorm(300)
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  s <- stats::rnorm(30, 0, 0.1)[d$g]
  d$v <- 2000 + 3 * z
  d$o <- ordered(cut(0.8 * (sin(3 * d$x) + u + s * z) + stats::rlogis(300),
                     c(-Inf, 0, 0.8, Inf), labels = 1:3))
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  expect_no_warning(
    f <- frm(o ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 + v | g), data = d,
             family = cumulative(), REML = TRUE,
             control = frmtmb_control(starts = 0)))
  p <- f$opt$par
  j <- which(names(p) == "tau_raw")[1]
  along <- function(t) as.numeric(f$obj$fn(replace(p, j, t)))
  best <- stats::optimize(along, p[[j]] + c(-3e4, 3e4), tol = 1)$objective
  expect_lt(f$opt$objective - best, 1e-3)
  h <- 3000
  curv <- (along(p[[j]] + h) + along(p[[j]] - h) - 2 * along(p[[j]])) / h^2
  se <- sqrt(diag(stats::vcov(f, full = TRUE)))[[grep("tau|Intercept",
    rownames(stats::vcov(f, full = TRUE)))[1]]]
  expect_equal(se, 1 / sqrt(curv), tolerance = 0.01)
})

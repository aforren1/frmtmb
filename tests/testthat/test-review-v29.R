# Confirmed defects from the exotic-model wave (animal models,
# phylogenetic regression, meta-analysis, ordinal cs(), multivariate
# |ID| blocks).
#
# The headline one is the first: the whole point of gr(cov = A) is
# heritability-as-ICC, and the block's standard deviation was invisible
# to hypothesis() and variables(), so the idiom could not be written at
# all. The rest are a false-positive check, a prediction that never left
# the link scale, a p-value for a test that was never run, and a
# delta-method interval that degenerated on a boundary correlation.

skip_on_cran()

# A small relationship matrix with real off-diagonal structure: with A
# the identity the genetic and residual variances are NOT separately
# identified, which is exactly what the OLRE test below turns on. The
# related pairs are DISJOINT, so the matrix is block diagonal and stays
# positive definite for any |rho| < 1.
v29_relmat <- function(ng, pairs = 1L, rho = 0.5) {
  A <- diag(ng)
  for (i in seq_len(pairs)) {
    a <- 2L * i - 1L
    b <- 2L * i
    A[a, b] <- A[b, a] <- rho
  }
  dimnames(A) <- list(paste0("a", seq_len(ng)), paste0("a", seq_len(ng)))
  A
}

# One record per individual: the animal-model shape that used to trip
# the observation-level-random-effect warning.
v29_animal_data <- function(seed, ng = 40, per = 1L, sd_u = 0.8,
                            sd_e = 0.5) {
  set.seed(seed)
  A <- v29_relmat(ng, pairs = 8L)
  u <- drop(crossprod(chol(A), stats::rnorm(ng))) * sd_u
  dd <- data.frame(
    id = factor(rep(rownames(A), each = per), levels = rownames(A)),
    x = stats::rnorm(ng * per)
  )
  dd$y <- 1 + 0.5 * dd$x + u[as.integer(dd$id)] +
    stats::rnorm(nrow(dd), 0, sd_e)
  list(dd = dd, A = A)
}


## sd of known-structure blocks ----------------------------------------
# hypothesis() and variables() skipped every known-structure block, so
# sd_<group>__<term> did not exist for gr(cov =), gr(prec =) or
# equalto() and the ICC could not be written.

test_that("gr(cov =) blocks expose sd_/cor_ names to hypothesis()", {
  d <- v29_animal_data(1, ng = 40, per = 2L)
  fit <- frm(bf(y ~ x + (1 | gr(id, cov = A))) + gaussian(), data = d$dd,
             data2 = list(A = d$A))

  expect_true("sd_id__Intercept" %in% variables(fit))
  expect_true("sigma" %in% variables(fit))

  # the name is the block's own within-level sd, which is what VarCorr
  # reports for the block
  vc <- as.data.frame(varcorr_matrices(fit))
  h_sd <- hypothesis(fit, "sd_id__Intercept = 0", class = NULL)$hypothesis
  expect_equal(h_sd$Estimate, vc$sdcor[1], tolerance = 1e-10)

  # the headline idiom: heritability as an ICC
  h <- hypothesis(fit,
                  "sd_id__Intercept^2 / (sd_id__Intercept^2 + sigma^2) = 0",
                  class = NULL)$hypothesis
  expect_equal(nrow(h), 1L)
  expect_true(is.finite(h$Estimate) && h$Estimate > 0 && h$Estimate < 1)
  expect_gt(h$Est.Error, 0)
  expect_lt(h$CI.Lower, h$Estimate)
  expect_gt(h$CI.Upper, h$Estimate)

  # hand-computed from the same two quantities
  expect_equal(h$Estimate,
               vc$sdcor[1]^2 / (vc$sdcor[1]^2 + sigma(fit)^2),
               tolerance = 1e-10)

  # a bootstrap sanity check on the delta-method interval: the two
  # methods agree on the point estimate and overlap substantially
  hb <- hypothesis(fit,
                   "sd_id__Intercept^2 / (sd_id__Intercept^2 + sigma^2) = 0",
                   class = NULL, method = "boot", nsim = 40,
                   seed = 7)$hypothesis
  expect_equal(hb$Estimate, h$Estimate, tolerance = 1e-10)
  expect_lt(abs(hb$Est.Error - h$Est.Error), 0.5 * h$Est.Error + 0.05)
  expect_lt(hb$CI.Lower, h$CI.Upper)
  expect_gt(hb$CI.Upper, h$CI.Lower)
})

test_that("gr(prec =) and equalto() blocks contribute names too", {
  ng <- 12
  Q <- Matrix::bandSparse(ng, k = c(-1, 0, 1),
                          diagonals = list(rep(-0.4, ng - 1),
                                           rep(1.2, ng),
                                           rep(-0.4, ng - 1)))
  dimnames(Q) <- list(paste0("g", seq_len(ng)), paste0("g", seq_len(ng)))
  Sm <- solve(as.matrix(Q))
  set.seed(12)
  b <- drop(crossprod(chol(Sm), stats::rnorm(ng))) * 0.7
  dd <- data.frame(g = factor(rep(rownames(Sm), each = 8),
                              levels = rownames(Sm)),
                   x = stats::rnorm(ng * 8))
  dd$y <- 1 + 0.5 * dd$x + b[as.integer(dd$g)] +
    stats::rnorm(nrow(dd), 0, 0.5)
  fp <- frm(bf(y ~ x + (1 | gr(g, prec = Q))) + gaussian(), data = dd,
            data2 = list(Q = Q))
  expect_true("sd_g__Intercept" %in% variables(fp))
  expect_equal(hypothesis(fp, "sd_g__Intercept = 0",
                          class = NULL)$hypothesis$Estimate,
               as.data.frame(varcorr_matrices(fp))$sdcor[1], tolerance = 1e-10)

  # equalto() estimates nothing: its sds are known constants, so the
  # names are there and their delta-method standard errors are zero
  set.seed(13)
  ng2 <- 30
  V <- matrix(c(1.2, 0.5, 0.5, 0.8), 2, 2)
  bb <- t(chol(V)) %*% matrix(stats::rnorm(2 * ng2), 2)
  ed <- data.frame(y = 1 + as.vector(bb) + stats::rnorm(2 * ng2, 0, 0.5),
                   f = factor(rep(c("a", "b"), ng2)),
                   g = factor(rep(seq_len(ng2), each = 2)))
  fe <- frm(bf(y ~ 1 + equalto(f + 0 | g, V)) + gaussian(), data = ed)
  vv <- variables(fe)
  sd_nms <- grep("^sd_g__", vv, value = TRUE)
  expect_length(sd_nms, 2L)
  he <- hypothesis(fe, paste0(sd_nms, " = 0"), class = NULL)$hypothesis
  expect_equal(he$Est.Error, c(0, 0), tolerance = 1e-10)
  expect_vector_equal(he$Estimate, sqrt(diag(V)), tol = 1e-10)
  # the correlation of a fixed covariance is a constant too
  cor_nms <- grep("^cor_g__", vv, value = TRUE)
  expect_length(cor_nms, 1L)
  expect_equal(hypothesis(fe, paste0(cor_nms, " = 0"),
                          class = NULL)$hypothesis$Estimate,
               V[1, 2] / sqrt(V[1, 1] * V[2, 2]), tolerance = 1e-10)
})

test_that("blocks whose theta is not a set of sds stay excluded", {
  set.seed(14)
  dd <- data.frame(x = stats::runif(120, 0, 5))
  dd$y <- stats::rnorm(120, sin(dd$x), 0.4)
  fs <- frm(bf(y ~ s(x)) + gaussian(), data = dd)
  # a smooth's theta is an inverse smoothing parameter, not an sd
  expect_false(any(grepl("^sd_", variables(fs))))
  # and confint_varcorr() still reports it under its own label
  expect_true(any(grepl("wiggle", confint_varcorr(fs)$term)))
})


## vcov(full = TRUE) under REML ----------------------------------------
# vcov(full = TRUE) refused to report theta under REML, which left no
# delta-method route to a variance component for a REML fit.

test_that("vcov(full = TRUE) carries theta under REML", {
  d <- v29_animal_data(2, ng = 30, per = 3L)
  fr <- frm(bf(y ~ x + (1 | gr(id, cov = A))) + gaussian(), data = d$dd,
            data2 = list(A = d$A), REML = TRUE)

  V <- expect_silent(vcov(fr, full = TRUE))
  # the documented invariant: full = TRUE is labeled like confint rows
  expect_identical(rownames(V), rownames(confint(fr)))
  expect_true("theta_1" %in% rownames(V))
  expect_true(all(diag(V) > 0))
  # and it is the covariance confint()'s Wald interval is built from
  expect_equal(sqrt(diag(V)),
               unname((confint(fr)[, "upr"] - confint(fr)[, "lwr"]) /
                        (2 * stats::qnorm(0.975))),
               tolerance = 1e-8, ignore_attr = TRUE)
  # beta is integrated out of the REML outer problem; vcov() still has it
  expect_false("x" %in% rownames(V))
  expect_true("x" %in% rownames(vcov(fr)))

  # so the ICC is available under REML as well
  h <- hypothesis(fr,
                  "sd_id__Intercept^2 / (sd_id__Intercept^2 + sigma^2) = 0",
                  class = NULL)
  expect_gt(h$hypothesis$Est.Error, 0)
})


## observation-level check on gr(cov = A) -----------------------------
# The observation-level-random-effect check fired on gr(cov = A) fits
# with one row per level, where the fixed relationship matrix breaks the
# confounding it warns about.

test_that("the OLRE check skips known-structure blocks", {
  d <- v29_animal_data(3, ng = 40, per = 1L)

  expect_silent(
    frm(bf(y ~ x + (1 | gr(id, cov = A))) + gaussian(), data = d$dd,
        data2 = list(A = d$A))
  )
  # gr(prec =) is the same argument on the precision side
  Q <- solve(d$A)
  dimnames(Q) <- dimnames(d$A)
  expect_silent(
    frm(bf(y ~ x + (1 | gr(id, prec = Q))) + gaussian(), data = d$dd,
        data2 = list(Q = Q))
  )
  # but a plain (1 | id) with one row per level is still confounded
  expect_warning(
    frm(bf(y ~ x + (1 | id)) + gaussian(), data = d$dd),
    "own random effect"
  )
})


## frm_linpred(type = "response") on ordinal families -----------------
# frm_linpred(type = "response") returned the linear predictor for the
# ordinal families; an ordinal response has no mean, so what "response"
# has to give is the category distribution.

v29_ordinal_data <- function(seed, n = 250, tau = c(-0.8, 0.6),
                             beta = 0.9) {
  set.seed(seed)
  dd <- data.frame(x = stats::rnorm(n))
  eta <- beta * dd$x
  p <- cbind(stats::plogis(tau[1] - eta),
             stats::plogis(tau[2] - eta) - stats::plogis(tau[1] - eta),
             1 - stats::plogis(tau[2] - eta))
  dd$y <- factor(apply(p, 1L, function(pr) sample(3L, 1L, prob = pr)),
                 levels = 1:3, ordered = TRUE)
  dd
}

test_that("frm_linpred(type = 'response') gives ordinal category probabilities",
          {
  dd <- v29_ordinal_data(41)
  fit <- frm(bf(y ~ x) + cumulative(), data = dd)

  nd <- data.frame(x = c(-1, 0, 1))
  P <- frm_linpred(fit, newdata = nd, type = "response")
  expect_true(is.matrix(P))
  expect_equal(dim(P), c(3L, 3L))
  expect_equal(colnames(P), levels(dd$y))
  expect_equal(unname(rowSums(P)), rep(1, 3), tolerance = 1e-12)

  # hand-computed: differences of plogis(tau_k - eta), with the
  # thresholds read off the fit's own (tau_1, log increment) storage
  raw <- fit$estimates$tau_raw
  tau <- c(raw[1], raw[1] + exp(raw[2]))
  eta <- frm_linpred(fit, newdata = nd, type = "link")
  Fm <- cbind(0, stats::plogis(tau[1] - eta),
              stats::plogis(tau[2] - eta), 1)
  ref <- Fm[, -1L, drop = FALSE] - Fm[, -4L, drop = FALSE]
  expect_vector_equal(as.vector(P), as.vector(ref), tol = 1e-12)

  # the probabilities move monotonically with the predictor, as a
  # cumulative model requires
  expect_true(all(diff(P[, 3]) > 0))
  expect_true(all(diff(P[, 1]) < 0))

  # in sample: one row per observation, still a distribution
  Pin <- frm_linpred(fit, type = "response")
  expect_equal(nrow(Pin), nobs(fit))
  expect_equal(unname(rowSums(Pin)), rep(1, nobs(fit)), tolerance = 1e-12)

  # the link scale is untouched, and se.fit lives there
  expect_true(is.numeric(frm_linpred(fit, newdata = nd)))
  # dpar = "mu" on the response scale is the family's link inverse, as
  # brms's posterior_epred(dpar = "mu")
  expect_equal(frm_linpred(fit, newdata = nd, dpar = "mu", type = "response"),
               stats::plogis(frm_linpred(fit, newdata = nd, type = "link")))
  expect_error(frm_linpred(fit, type = "response", se.fit = TRUE),
               "not supported")
})

test_that("the other three ordinal families predict distributions too", {
  dd <- v29_ordinal_data(42)
  for (fam in list(sratio(), cratio(), acat())) {
    fit <- frm(bf(y ~ x) + fam, data = dd)
    P <- frm_linpred(fit, newdata = data.frame(x = c(-1, 0, 1)),
                 type = "response")
    expect_equal(dim(P), c(3L, 3L), info = fam$family)
    expect_equal(unname(rowSums(P)), rep(1, 3), tolerance = 1e-12,
                 info = fam$family)
    expect_true(all(P > 0 & P < 1), info = fam$family)
  }
  # probit is the other supported link
  fp <- frm(bf(y ~ x) + cumulative("probit"), data = dd)
  Pp <- frm_linpred(fp, newdata = data.frame(x = 0), type = "response")
  expect_equal(unname(rowSums(Pp)), 1, tolerance = 1e-12)
})

test_that("cs() terms enter the ordinal predictions and are re-evaluated", {
  dd <- v29_ordinal_data(43)
  # `y ~ x + cs(x)` was what this test fitted, and it is refused now:
  # the global slope and the category-specific slopes of the SAME column
  # span one direction twice (test-cs-factor.R). `cs(x)` alone fits the
  # same set of distributions, so every assertion below is unchanged.
  expect_error(frm(bf(y ~ x + cs(x)) + sratio(), data = dd),
               "is not identified", fixed = TRUE)
  fit <- frm(bf(y ~ cs(x)) + sratio(), data = dd)

  nd <- data.frame(x = c(-1, 0, 1))
  P <- frm_linpred(fit, newdata = nd, type = "response")
  expect_equal(unname(rowSums(P)), rep(1, 3), tolerance = 1e-12)
  # non-degenerate: the defect returned a constant (all-zero) prediction
  expect_gt(min(P), 0)
  expect_gt(stats::sd(P[, 1]), 0.05)

  # the cs() coefficients really move the answer: dropping them changes
  # the distribution at a non-zero x
  P0 <- frm_linpred(fit, newdata = data.frame(x = 0), type = "response")
  # sratio holds its thresholds themselves, as brms declares them
  tau <- fit$estimates$tau_raw
  h <- stats::plogis(tau)          # at x = 0 the cs offsets vanish
  expect_vector_equal(as.vector(P0),
                      c(h[1], (1 - h[1]) * h[2], (1 - h[1]) * (1 - h[2])),
                      tol = 1e-10)

  # in-sample and newdata routes agree on the training rows, which is
  # the check that the newdata re-evaluation of cs(x) is the same column
  Pin <- frm_linpred(fit, type = "response")
  Pnd <- frm_linpred(fit, newdata = fit$frame$data_frame[1:5, ],
                 type = "response")
  expect_vector_equal(as.vector(Pin[1:5, ]), as.vector(Pnd), tol = 1e-10)
})


## anova() of models of one dimension ----------------------------------
# anova() ran pchisq(0, df = 0), which is 0, so two models of the same
# dimension printed "< 2.2e-16 ***" for a test that never happened.

test_that("anova() reports NA, not a p-value, at zero df difference", {
  set.seed(51)
  d <- data.frame(x = stats::rnorm(80), z = stats::rnorm(80))
  d$y <- stats::rnorm(80, 1 + 0.5 * d$x, 1)
  m1 <- frm(bf(y ~ x) + gaussian(), data = d)

  a <- anova(m1, m1)
  expect_equal(a$`Chi Df`[2], 0L)
  expect_equal(a$Chisq[2], 0, tolerance = 1e-8)
  expect_true(is.na(a$`Pr(>Chisq)`[2]))
  expect_false(any(grepl("2.2e-16", utils::capture.output(print(a)))))
  expect_false(any(grepl("\\*", utils::capture.output(print(a)))))

  # a non-nested pair of the same dimension is equally untestable, and
  # anova() now says so instead of leaving the reader to notice
  m2 <- frm(bf(y ~ z) + gaussian(), data = d)
  expect_warning(p12 <- anova(m1, m2)$`Pr(>Chisq)`[2], "are not nested")
  expect_true(is.na(p12))

  # a real df difference still gets its p-value
  m3 <- frm(bf(y ~ x + z) + gaussian(), data = d)
  a3 <- anova(m1, m3)
  expect_equal(a3$`Chi Df`[2], 1L)
  expect_false(is.na(a3$`Pr(>Chisq)`[2]))
})


## confint_varcorr() at a boundary correlation -------------------------
# confint_varcorr() degenerated on a boundary correlation (the Fisher-z
# clamp flattened the jacobian, so lwr == est == upr == the clamp), and
# VarCorr()/ranef() looked their blocks up by name, so two blocks with
# the same term label collapsed onto the first.

test_that("a boundary correlation reports NA bounds, not a clamp", {
  set.seed(61)
  ng <- 12
  u <- stats::rnorm(ng, 0, 0.8)
  per <- 5
  dd <- data.frame(id = factor(rep(paste0("a", seq_len(ng)), each = per)),
                   x = stats::rnorm(ng * per))
  # both responses driven by the SAME group effect, so the estimated
  # correlation of the merged |ID| block runs to 1
  dd$y1 <- 1 + 0.5 * dd$x + u[as.integer(dd$id)] +
    stats::rnorm(nrow(dd), 0, 0.4)
  dd$y2 <- -1 + 0.2 * dd$x + 0.6 * u[as.integer(dd$id)] +
    stats::rnorm(nrow(dd), 0, 0.3)
  # The model at the boundary is rank one, y_r = a_r + b_r x + s_r u_id +
  # e_r, fitted here directly: the sds' standard errors at the boundary
  # are its own
  gi <- as.integer(dd$id)
  r1 <- RTMB::MakeADFun(function(p) {
    RTMB::getAll(p)
    m1 <- a[1] + b[1] * dd$x + exp(ls[1]) * u[gi]
    m2 <- a[2] + b[2] * dd$x + exp(ls[2]) * u[gi]
    -sum(RTMB::dnorm(dd$y1, m1, exp(le[1]), log = TRUE)) -
      sum(RTMB::dnorm(dd$y2, m2, exp(le[2]), log = TRUE)) -
      sum(RTMB::dnorm(u, 0, 1, log = TRUE))
  }, list(a = c(0, 0), b = c(0, 0), ls = c(0, 0), le = c(0, 0),
          u = numeric(ng)), random = "u", silent = TRUE)
  o1 <- stats::nlminb(r1$par, r1$fn, r1$gr)
  se1 <- sqrt(diag(RTMB::sdreport(r1)$cov.fixed))[names(o1$par) == "ls"]

  # Where the optimizer stops on the way to +1 is rounding. The
  # correlation parameter ends between 1666 and 13371 on ulp-moved data.
  # Most stops end with a convergence warning,
  # and then the standard-error check does not run. The macOS runner
  # stopped where nlminb reports convergence, and then the check runs.
  # Two starts reach that side here: t = 500, and t = 2000 on data moved
  # by a few ulps (seed 8004), a code-0 stop where 0.70.0 lost both sds
  # as flat. The assertions hold on both sides.
  dk <- dd
  set.seed(8004)
  for (v in c("x", "y1", "y2")) {
    dk[[v]] <- dk[[v]] * (1 + sample(0:4, nrow(dk), TRUE) * 2^-52)
  }
  cases <- list(list(d = dd, t0 = NULL), list(d = dd, t0 = 500),
                list(d = dk, t0 = 2000))
  for (cs in cases) {
    bmsg <- 0L
    st <- if (!is.null(cs$t0)) list(theta = c(0, 0, cs$t0))
    # the boundary is an edge of the certificate: its own message on a
    # certified fit, part of the warning of one that is not, so it is
    # counted in either
    fit <- suppressWarnings(withCallingHandlers(
      frm(mvbf(bf(y1 ~ x + (1 | q | id)) + gaussian(),
               bf(y2 ~ x + (1 | q | id)) + gaussian()), data = cs$d,
          start = st),
      frmtmb_cert = function(m) {
        if (cert_has_reason(m, "boundary")) bmsg <<- bmsg + 1L
        if (inherits(m, "message")) invokeRestart("muffleMessage")
      }))
    expect_equal(fit$frame$re_blocks[[1]]$dim, 2L)

    # the boundary is said once: by the fit's message, which names the
    # block, or else by confint_varcorr()
    cw <- character(0)
    ci <- withCallingHandlers(confint_varcorr(fit), warning = function(w) {
      cw <<- c(cw, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    said <- grepl("No interval for 1 component on the boundary", cw,
                  fixed = TRUE)
    expect_equal(bmsg + sum(said), 1L)
    expect_length(cw[!said], 0L)
    cr <- ci[ci$type == "cor", ]
    expect_equal(nrow(cr), 1L)
    expect_equal(abs(cr$estimate), 1, tolerance = 1e-4)
    # the defect: lwr == upr == 0.9999, a zero-width interval at the clamp
    expect_true(is.na(cr$lwr))
    expect_true(is.na(cr$upr))
    # the sd rows are unaffected and keep real intervals
    sd_rows <- ci[ci$type == "sd", ]
    expect_equal(nrow(sd_rows), 2L)
    expect_true(all(is.finite(c(sd_rows$lwr, sd_rows$upr))))
    expect_true(all(sd_rows$lwr < sd_rows$estimate))
    expect_true(all(sd_rows$upr > sd_rows$estimate))

    # The check, asked at the fit's own point on either side, removes
    # the correlation alone and gives the sds the standard errors of the
    # rank-one model (to 1 percent; measured 1.3e-4)
    an <- se_fit_analysis(fit, force = TRUE)
    expect_identical(an$lost, c(theta_3 = "boundary"))
    th <- which(names(fit$opt$par) == "theta")
    se_fit <- sqrt(diag(an$shown))[th[1:2]]
    expect_lt(max(abs(se_fit / se1 - 1)), 1e-2)
  }
})

test_that("a lost correlation leaves the sd intervals of its block", {
  # y ~ x + (1 + x | g) with no slope variance: the correlation runs to
  # +/-1 and the check removes it alone (10 of 10 ulp-moved fits per
  # seed). 0.70.0 read the NaN row of the
  # correlation into both sd rows, so confint_varcorr() had no interval
  # where VarCorr() reported a standard error.
  for (s in c(2L, 7L, 8L)) {
    set.seed(s)
    g <- factor(rep(seq_len(20), each = 10))
    d <- data.frame(g = g, x = stats::rnorm(200))
    d$y <- 1 + 0.5 * d$x + stats::rnorm(20, 0, 0.7)[g] + stats::rnorm(200)
    fit <- allow_boundary(allow_warnings(
      frm(bf(y ~ x + (1 + x | g)), family = gaussian(), data = d),
      "did not report convergence"))
    lost <- sdr_of(fit)$se_lost
    ci <- allow_warnings(confint_varcorr(fit), "No interval for")
    sd_rows <- ci[ci$type == "sd", ]
    expect_true(all(is.finite(c(sd_rows$lwr, sd_rows$upr))))
    # the same delta method as VarCorr(), read on the log scale
    vc <- VarCorr(fit)$g$sd
    se_log <- vc[, "Est.Error"] / vc[, "Estimate"]
    expect_equal(sd_rows$upr,
                 vc[, "Estimate"] * exp(stats::qnorm(0.975) * se_log),
                 tolerance = 1e-6, ignore_attr = TRUE)
    if (length(lost)) {
      expect_identical(lost, c(theta_3 = "boundary"))
      expect_true(is.na(ci$lwr[ci$type == "cor"]))
      # Seeds 7 and 8 end with code 1 and |t| near 200, past the clamp:
      # the check then runs through se_boundary_stop(), with the
      # correlation pulled back (se_edge_cor()), and its boundary verdict
      # stands in for the convergence warning
      if (!isTRUE(fit$opt$convergence == 0)) {
        expect_true(isTRUE(fit$cache$se_boundary_stop))
      }
    }
  }
})

test_that("a block of dimension 3 is judged a row at a time", {
  # In a wider block one Cholesky parameter past 70.7 need not put a
  # correlation near +/-1. Here the x slope is a multiple of the
  # intercept, so theta_4 has a maximum near 95, and the z slope's row is
  # at its limit. From a start with theta_4 at 2000, 0.91.0 stopped 7.6e-3
  # short and lost every standard error but two, one of them 2.3 times
  # too small.
  set.seed(3)
  g <- factor(rep(seq_len(30), each = 10))
  d <- data.frame(g = g, x = stats::rnorm(300), z = stats::rnorm(300))
  uu <- stats::rnorm(30)
  vv <- stats::rnorm(30)
  d$y <- 1 + 0.5 * d$x - 0.3 * d$z + 0.8 * uu[g] + 0.4 * uu[g] * d$x +
    0.5 * vv[g] * d$z + stats::rnorm(300, 0, 0.5)
  # the fit from that start is the subject; the start check would leave it
  fit <- suppressWarnings(
    frm(bf(y ~ x + z + (1 + x + z | g)), family = gaussian(), data = d,
        start = list(theta = c(-0.2, -0.8, -0.7, 2000, 1, 1)),
        control = frmtmb_control(starts = 0)))
  # the maximum of the exact marginal likelihood of y, by nlminb()
  expect_equal(as.numeric(logLik(fit)), -296.999167, tolerance = 2e-5 / 297)
  np <- length(fit$opt$par)
  expect_gt(abs(fit$estimates$theta[4]), se_cor_clamp_theta())
  expect_identical(which(as.vector(se_edge_cor(fit, np))), c(9L, 10L))
  # the standard errors of the rank-two model, from the same likelihood:
  # the fixed effects, log(sigma) and the three log sds
  h <- fit_outer_hessian(fit)
  a <- cov_from_hessian(fit, h$H, h$E)
  expect_setequal(names(a$lost), c("theta_4", "theta_5", "theta_6"))
  expect_equal(sqrt(diag(a$shown))[1:7],
               c(0.147881, 0.085892, 0.088687, 0.045586,
                 0.134709, 0.149127, 0.150124),
               tolerance = 2e-2, ignore_attr = TRUE)
})

test_that("an ordinary correlation still gets a two-sided interval", {
  set.seed(62)
  n_g <- 30
  g <- factor(rep(seq_len(n_g), each = 8))
  U <- matrix(stats::rnorm(n_g * 2), n_g) %*%
    chol(matrix(c(0.64, 0.2, 0.2, 0.25), 2))
  dd <- data.frame(g = g, x = stats::rnorm(n_g * 8))
  dd$y <- 1 + 0.5 * dd$x + U[g, 1] + U[g, 2] * dd$x +
    stats::rnorm(n_g * 8, 0, 0.6)
  fit <- frm(bf(y ~ x + (x | g)) + gaussian(), data = dd)
  ci <- expect_silent(confint_varcorr(fit))
  cr <- ci[ci$type == "cor", ]
  expect_lt(cr$lwr, cr$estimate)
  expect_gt(cr$upr, cr$estimate)
})

test_that("blocks sharing a grouping factor are all reported, not the first twice", {
  # (1 | g) in mu and in sigma: two blocks on one factor. Both key the
  # factor "g" in ranef(), and their term labels differ only by the
  # sigma prefix, which is the repeated-key path the methods carry. The
  # guard used to be built on an animal model's (1 | gr(id, cov = A)) +
  # (1 | id), which is now refused as brms refuses it (its test is in
  # test-brms-formula-priors.R)
  set.seed(63)
  ng <- 26
  per <- 8
  dd <- data.frame(g = factor(rep(seq_len(ng), each = per)),
                   x = stats::rnorm(ng * per))
  u <- stats::rnorm(ng, 0, 0.8)
  v <- stats::rnorm(ng, 0, 0.4)
  dd$y <- 1 + 0.5 * dd$x + u[dd$g] +
    stats::rnorm(nrow(dd), 0, exp(-0.5 + v[dd$g]))
  fit <- frm(bf(y ~ x + (1 | g), sigma ~ 1 + (1 | g)) + gaussian(),
             data = dd)

  vc <- varcorr_matrices(fit)
  expect_length(vc, 2L)
  expect_identical(names(vc), c("1 | g", "sigma: 1 | g"))
  # the two blocks are different objects, not the first one twice
  expect_false(isTRUE(all.equal(vc[[1]], vc[[2]])))

  # the printed table carries BOTH blocks; the defect printed the first
  # one twice, so the two term rows came out identical
  out <- utils::capture.output(print(vc))
  rows <- grep("Intercept", out, value = TRUE)
  expect_length(rows, 2L)
  expect_false(identical(rows[1], rows[2]))
  expect_equal(sum(grepl("1 | g", out, fixed = TRUE)), 2L)

  vdf <- as.data.frame(vc)
  expect_equal(nrow(vdf), 2L)
  expect_equal(length(unique(vdf$sdcor)), 2L)

  # ranef() holds both blocks under the factor, one column each, as brms
  # does; it used to lose a block outright, because out[[label]] <- M
  # overwrites
  re <- ranef(fit)
  expect_length(re, 1L)
  expect_identical(names(re), "g")
  expect_identical(dimnames(re$g)[[3]], c("Intercept", "sigma_Intercept"))
  expect_false(isTRUE(all.equal(unname(re$g[, 1, 1]), unname(re$g[, 1, 2]))))
  expect_equal(nrow(as.data.frame(re)), 2L * ng)

  # confint_varcorr() reports both blocks as well
  expect_equal(nrow(suppressWarnings(confint_varcorr(fit))), 2L)
})


## |ID| guard before the gr() rewrite ----------------------------------
# The |ID| guard in parse_linpred() runs BEFORE the gr() rewrite turns
# cls from "us" into "gr_cov"/"gr_prec", so exactly those two slipped
# through; the merged block was then a us density that never read aux_A,
# and the relationship matrix vanished without a symptom. v0.29 refused
# the construct; v0.32 fits it, by building the merged block as one
# gr_cov/gr_prec Kronecker block of the total merged dimension. The
# equivalence with the long-format spelling lives in test-id-kron.R;
# what stays here is that the matrix is genuinely read and that the
# neighboring constructs are unchanged.

v29_mv_gr_data <- function(seed = 6, ng = 20, per = 6) {
  set.seed(seed)
  A <- v29_relmat(ng, pairs = 3L, rho = 0.8)
  u1 <- drop(crossprod(chol(A), stats::rnorm(ng))) * 0.8
  u2 <- drop(crossprod(chol(A), stats::rnorm(ng))) * 0.5
  dd <- data.frame(id = factor(rep(rownames(A), each = per),
                               levels = rownames(A)),
                   x = stats::rnorm(ng * per))
  dd$y1 <- 1 + 0.5 * dd$x + u1[as.integer(dd$id)] +
    stats::rnorm(nrow(dd), 0, 0.7)
  dd$y2 <- -1 + 0.2 * dd$x + u2[as.integer(dd$id)] +
    stats::rnorm(nrow(dd), 0, 0.5)
  list(dd = dd, A = A)
}

test_that("a SHARED |ID| key on a gr() term keeps the matrix", {
  d <- v29_mv_gr_data()
  A <- d$A
  # across responses
  f <- frm(mvbf(bf(y1 ~ x + (1 | q | gr(id, cov = A))) + gaussian(),
                bf(y2 ~ x + (1 | q | gr(id, cov = A))) + gaussian()),
           data = d$dd, data2 = list(A = A))
  expect_length(f$frame$re_blocks, 1L)
  expect_equal(f$frame$re_blocks[[1]]$covstruct, "gr_cov")
  expect_equal(f$frame$re_blocks[[1]]$dim, 2L)
  # the v0.29 symptom: fitting as a plain us block made the likelihood
  # bit-identical to cov = diag(n). It must not be.
  Imat <- diag(nrow(A))
  dimnames(Imat) <- dimnames(A)
  f_I <- frm(mvbf(bf(y1 ~ x + (1 | q | gr(id, cov = Imat))) + gaussian(),
                  bf(y2 ~ x + (1 | q | gr(id, cov = Imat))) + gaussian()),
             data = d$dd, data2 = list(Imat = Imat))
  expect_gt(abs(as.numeric(logLik(f)) - as.numeric(logLik(f_I))), 0.1)

  # across dpars of one response
  # the sigma component is barely identified here, so the merged
  # correlation runs to the boundary; the block structure is the point
  f_dp <- suppressWarnings(
    frm(bf(y1 ~ x + (1 | q | gr(id, cov = A)),
           sigma ~ (1 | q | gr(id, cov = A))) + gaussian(),
        data = d$dd, data2 = list(A = A)))
  expect_equal(f_dp$frame$re_blocks[[1]]$covstruct, "gr_cov")
  # the precision side is the same construct
  Q <- solve(A)
  dimnames(Q) <- dimnames(A)
  f_q <- frm(mvbf(bf(y1 ~ x + (1 | q | gr(id, prec = Q))) + gaussian(),
                  bf(y2 ~ x + (1 | q | gr(id, prec = Q))) + gaussian()),
             data = d$dd, data2 = list(Q = Q))
  expect_equal(f_q$frame$re_blocks[[1]]$covstruct, "gr_prec")
  expect_equal(as.numeric(logLik(f_q)), as.numeric(logLik(f)),
               tolerance = 1e-6)
  # and the compatibility table says so
  expect_equal(frm_compat("|ID|", "gr_cov")$status, "conditional")
  expect_equal(frm_compat("|ID|", "gr_prec")$status, "conditional")
})

test_that("one |ID| label over two grouping specifications is refused", {
  d <- v29_mv_gr_data()
  A <- d$A
  dd <- d$dd
  # a merged block has room for one structure; the key must not name a
  # plain factor in one formula and a relationship matrix in another
  expect_error(
    frm(mvbf(bf(y1 ~ x + (1 | q | id)) + gaussian(),
             bf(y2 ~ x + (1 | q | gr(id, cov = A))) + gaussian()),
        data = dd, data2 = list(A = A)),
    "more than one grouping specification"
  )
  # cov against prec is the same mistake
  Q <- solve(A)
  dimnames(Q) <- dimnames(A)
  expect_error(
    frm(mvbf(bf(y1 ~ x + (1 | q | gr(id, cov = A))) + gaussian(),
             bf(y2 ~ x + (1 | q | gr(id, prec = Q))) + gaussian()),
        data = dd, data2 = list(A = A, Q = Q)),
    "more than one grouping specification"
  )
  # and so is two different matrices
  B <- diag(nrow(A))
  dimnames(B) <- dimnames(A)
  expect_error(
    frm(mvbf(bf(y1 ~ x + (1 | q | gr(id, cov = A))) + gaussian(),
             bf(y2 ~ x + (1 | q | gr(id, cov = B))) + gaussian()),
        data = dd, data2 = list(A = A, B = B)),
    "more than one grouping specification"
  )
})

test_that("an UNSHARED |ID| key keeps its structure and still fits", {
  d <- v29_mv_gr_data()
  A <- d$A
  f_id <- frm(bf(y1 ~ x + (1 | q | gr(id, cov = A))) + gaussian(),
              data = d$dd, data2 = list(A = A))
  expect_equal(f_id$frame$re_blocks[[1]]$covstruct, "gr_cov")

  # a lone key is a no-op: identical to the same term without it
  f_plain <- frm(bf(y1 ~ x + (1 | gr(id, cov = A))) + gaussian(),
                 data = d$dd, data2 = list(A = A))
  expect_equal(as.numeric(logLik(f_id)), as.numeric(logLik(f_plain)),
               tolerance = 1e-10)
  # and the matrix is genuinely used: swapping in the identity moves the
  # likelihood, which is exactly what the merged-block path failed to do
  Imat <- diag(nrow(A))
  dimnames(Imat) <- dimnames(A)
  f_I <- frm(bf(y1 ~ x + (1 | q | gr(id, cov = Imat))) + gaussian(),
             data = d$dd, data2 = list(Imat = Imat))
  expect_gt(abs(as.numeric(logLik(f_id)) - as.numeric(logLik(f_I))), 0.1)
})

test_that("plain |ID| us terms are unaffected by the gr() merge", {
  d <- v29_mv_gr_data()
  f_us <- frm(mvbf(bf(y1 ~ x + (1 | q | id)) + gaussian(),
                   bf(y2 ~ x + (1 | q | id)) + gaussian()), data = d$dd)
  expect_length(f_us$frame$re_blocks, 1L)
  expect_equal(f_us$frame$re_blocks[[1]]$covstruct, "us")
  expect_equal(f_us$frame$re_blocks[[1]]$dim, 2L)
  expect_equal(frm_compat("|ID|", "us")$status, "works")
})

test_that("the long-format spelling fits through the same path", {
  d <- v29_mv_gr_data()
  A <- d$A
  ld <- data.frame(
    id = rep(d$dd$id, 2), x = rep(d$dd$x, 2),
    trait = factor(rep(c("y1", "y2"), each = nrow(d$dd))),
    value = c(d$dd$y1, d$dd$y2)
  )
  f_long <- frm(bf(value ~ 0 + trait + trait:x +
                     (0 + trait | gr(id, cov = A)), sigma ~ 0 + trait) +
                  gaussian(), data = ld, data2 = list(A = A))
  bk <- f_long$frame$re_blocks[[1]]
  # the d > 1 Kronecker path, which is the one that reads aux_A
  expect_equal(bk$covstruct, "gr_cov")
  expect_equal(bk$dim, 2L)
  expect_false(is.null(bk$aux_kron))
  V <- varcorr_matrices(f_long)[[1]]
  expect_equal(dim(V), c(2L, 2L))
  expect_true(all(diag(V) > 0))
})


## callers of frm_linpred() on the response scale ----------------------
# Three internal callers of frm_linpred() assumed a vector on the response
# scale.

test_that("get_predict keys ordinal categories with a group column", {
  skip_if_not_installed("marginaleffects")
  dd <- v29_ordinal_data(44)
  fit <- frm(bf(y ~ x) + cumulative(), data = dd)
  nd <- data.frame(x = c(-1, 0, 1))

  gp <- marginaleffects::get_predict(fit, newdata = nd)
  # the defect: 9 rows numbered 1..9, silently misaligned with newdata
  expect_equal(nrow(gp), 9L)
  expect_true("group" %in% names(gp))
  expect_equal(sort(unique(gp$rowid)), 1:3)
  expect_equal(sort(unique(gp$group)), levels(dd$y))
  expect_vector_equal(as.numeric(tapply(gp$estimate, gp$rowid, sum)),
                      rep(1, 3), tol = 1e-12)
  # the values are the prediction matrix, flattened the same way
  P <- frm_linpred(fit, newdata = nd, type = "response")
  expect_vector_equal(gp$estimate, as.vector(P), tol = 1e-12)

  # the link scale keeps the plain one-row-per-observation shape
  gl <- marginaleffects::get_predict(fit, newdata = nd, type = "link")
  expect_equal(nrow(gl), 3L)
  expect_false("group" %in% names(gl))
  expect_vector_equal(gl$estimate, frm_linpred(fit, newdata = nd), tol = 1e-12)

  # a scalar-response fit is untouched
  set.seed(45)
  gd <- data.frame(x = stats::rnorm(60))
  gd$y <- stats::rnorm(60, 1 + 0.5 * gd$x, 1)
  fg <- frm(bf(y ~ x) + gaussian(), data = gd)
  gg <- marginaleffects::get_predict(fg, newdata = gd[1:4, ])
  expect_equal(nrow(gg), 4L)
  expect_false("group" %in% names(gg))
})


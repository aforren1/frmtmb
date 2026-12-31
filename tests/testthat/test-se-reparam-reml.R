# REML on an ill-conditioned fixed design: beta is integrated with the
# group effects, so the objective is taped in the design's coordinates
# (beta_whitener()) and the joint covariance is held as a factor
# (sdr_unwhiten()).

reml_data <- function(seed, deg) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(200, 1, 2),
                  g = factor(rep(1:20, length.out = 200)))
  d$y <- sin(3 * d$x) + stats::rnorm(20, 0, 0.5)[d$g] +
    stats::rnorm(200, 0, 0.3)
  for (k in seq_len(deg)) d[[paste0("x", k)]] <- d$x^k
  d
}

# GLS at t = sd^2 / sigma^2: per group, I - a J whitens the rows, and the
# QR of the whitened design gives the estimate and the conditional
# covariance's factor, sigma R^-1
reml_gls <- function(X, y, g, t) {
  Xt <- X
  yt <- y
  for (ix in split(seq_along(y), g)) {
    ng <- length(ix)
    a <- (1 - 1 / sqrt(1 + ng * t)) / ng
    yt[ix] <- y[ix] - a * sum(y[ix])
    Xt[ix, ] <- X[ix, , drop = FALSE] -
      a * rep(colSums(X[ix, , drop = FALSE]), each = ng)
  }
  q <- qr(Xt, tol = 1e-12)
  stopifnot(q$rank == ncol(X))
  Ri <- matrix(0, ncol(X), ncol(X))
  Ri[q$pivot, ] <- backsolve(qr.R(q), diag(ncol(X)))
  list(beta = qr.coef(q, yt), Ri = Ri)
}

test_that("REML on a degree-7 raw polynomial gets the exact covariance", {
  # 0.71.0 stopped short with a convergence warning and coefficient SEs
  # 1.5 to 1.9 times the exact ones (degree 7, seeds 1 to 3); at degree
  # 8 every SE was NaN, and lme4 stops with "Downdated VtV is not
  # positive definite" (against a 256-bit reference)
  d <- reml_data(1, 7)
  fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
  w <- character()
  fit <- withCallingHandlers(frm(fo, data = d, REML = TRUE),
                             warning = function(x) {
                               w <<- c(w, conditionMessage(x))
                               invokeRestart("muffleWarning")
                             })
  expect_length(w, 0L)
  expect_false(is.null(sdr_of(fit)$joint_root))
  X <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, d)
  th <- fit$opt$par
  s2 <- exp(2 * th[["betad"]])
  lt <- 2 * (th[["theta"]] - th[["betad"]])
  gl <- reml_gls(X, d$y, d$g, exp(lt))
  # J: the estimate moves with log sd and against log sigma alike
  h <- 1e-4
  db <- (reml_gls(X, d$y, d$g, exp(lt + 2 * h))$beta -
           reml_gls(X, d$y, d$g, exp(lt - 2 * h))$beta) / (2 * h)
  J <- cbind(-db, db)
  Vt <- allow_warnings(vcov(fit, full = TRUE),
                       "a product such as a' V a")
  Vt <- Vt[nrow(Vt) - 1:0, nrow(Vt) - 1:0]
  # the variance of a' beta: conditional part through the factor, plus
  # what the variance parameters' uncertainty adds
  vref <- function(A) {
    s2 * rowSums((A %*% gl$Ri)^2) + rowSums((A %*% J %*% Vt) * (A %*% J))
  }
  V <- allow_warnings(vcov(fit), "a product such as a' V a")
  se <- unname(sqrt(diag(V)))
  expect_lt(max(abs(se / sqrt(vref(diag(ncol(X)))) - 1)), 1e-4)
  nd <- data.frame(x = c(1, 1.5, 2), g = d$g[1])
  for (k in 1:7) nd[[paste0("x", k)]] <- nd$x^k
  A <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, nd)
  fp <- fitted(fit, newdata = nd, re_formula = NA)
  expect_lt(max(abs(unname(fp[, "Est.Error"]) / sqrt(vref(A)) - 1)), 1e-4)
  # the estimates are the GLS ones at the REML variance parameters
  expect_lt(max(abs(fixef(fit)[, "Estimate"] - gl$beta) / se), 1e-3)
})

test_that("a whitened REML fit with a lost sd predicts through the factor", {
  skip_on_cran()
  # With no group effect the sd runs to 0 and is lost,
  # so the joint covariance is repaired (joint_cov_repair()), which
  # inverted the inner block in natural coordinates, where beta's block
  # has the design's condition number squared. vcov() kept its digits;
  # fitted(re_formula = NA) was 0.7 to 3.2 percent off at degree 7
  # (seeds 1 to 5). With the sd at 0 the GLS weights
  # are 1, so the conditional covariance is s2 (X'X)^-1, and the variance
  # parameters move the estimate by nothing
  set.seed(1)
  d <- data.frame(x = stats::runif(200, 1, 2),
                  g = factor(rep(1:20, length.out = 200)))
  y0 <- sin(3 * d$x) + stats::rnorm(200, 0, 0.3)
  for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
  fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
  X <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, d)
  nd <- data.frame(x = c(1, 1.25, 1.5, 1.75, 2), g = d$g[1])
  for (k in 1:7) nd[[paste0("x", k)]] <- nd$x^k
  A <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, nd)
  lost <- 0L
  for (k in 0:19) {
    d$y <- y0 * (1 + 2e-15 * k)
    fit <- frm(fo, data = d, REML = TRUE)
    expect_false(is.null(fit$beta_whiten))
    lost <- lost + identical(unname(sdr_of(fit)$se_lost), "boundary")
    th <- fit$opt$par
    gl <- reml_gls(X, d$y, d$g, exp(2 * (th[["theta"]] - th[["betad"]])))
    vref <- exp(2 * th[["betad"]]) * rowSums((A %*% gl$Ri)^2)
    fp <- fitted(fit, newdata = nd, re_formula = NA)
    expect_lt(max(abs(unname(fp[, "Est.Error"]) / sqrt(vref) - 1)), 1e-6)
  }
  expect_gt(lost, 0L)
})

test_that("a whitened REML fit above the size limit reads sparse solves", {
  skip_on_cran()
  # Above options(frmtmb.joint_root_max) no dense
  # factor is formed. Through 0.82.0 the natural inverse then gave
  # standard errors of exactly 0 or 7 percent high at 4510 joint
  # parameters, with no warning, and 0.83.0 made them NaN with a
  # warning. They now come from sparse solves in the design's
  # coordinates. The limit is lowered before the fit, which forms its
  # factor at its first standard error, so the fit stays small (30 joint
  # parameters). The sd runs to 0 and is lost, so the joint covariance
  # is repaired and the conditional covariance is the exact one
  set.seed(1)
  d <- data.frame(x = stats::runif(200, 1, 2),
                  g = factor(rep(1:20, length.out = 200)))
  y0 <- sin(3 * d$x) + stats::rnorm(200, 0, 0.3)
  for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
  fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
  X <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, d)
  nd <- data.frame(x = c(1, 1.25, 1.5, 1.75, 2), g = d$g[1])
  for (k in 1:7) nd[[paste0("x", k)]] <- nd$x^k
  A <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, nd)
  withr::local_options(frmtmb.joint_root_max = 20)
  lost <- 0L
  for (k in 0:19) {
    d$y <- y0 * (1 + 2e-15 * k)
    fit <- frm(fo, data = d, REML = TRUE)
    expect_false(is.null(fit$beta_whiten))
    lost <- lost + identical(unname(sdr_of(fit)$se_lost), "boundary")
    expect_true(inherits(get_joint_cov(fit)$V, "frm_joint_sparse"))
    expect_identical(attr(sdr_of(fit)$joint_root, "rows"),
                     which(rownames(sdr_of(fit)$jointPrecision) != "b"))
    th <- fit$opt$par
    gl <- reml_gls(X, d$y, d$g, exp(2 * (th[["theta"]] - th[["betad"]])))
    s2 <- exp(2 * th[["betad"]])
    vref <- s2 * rowSums((A %*% gl$Ri)^2)
    fp <- fitted(fit, newdata = nd, re_formula = NA)
    expect_lt(max(abs(unname(fp[, "Est.Error"]) / sqrt(vref) - 1)), 1e-6)
    V <- allow_warnings(vcov(fit), "a product such as a' V a")
    expect_lt(max(abs(sqrt(unname(diag(V))) /
                        sqrt(s2 * rowSums(gl$Ri^2)) - 1)), 1e-6)
  }
  expect_gt(lost, 0L)
})

test_that("the sparse route agrees with the dense one on every reader", {
  # One fit read twice: through the dense factor (the default limit) and
  # through sparse solves (the limit lowered before the fit). Both are the
  # same algebra, so they agree to the rounding of the factors: within
  # 5.6e-10 at 3510 joint parameters. The group
  # effect is real, so nothing is lost and the whole inverse is read
  d <- reml_data(1, 7)
  fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
  nd <- data.frame(x = seq(1, 2, by = 0.25), g = d$g[1:5])
  for (k in 1:7) nd[[paste0("x", k)]] <- nd$x^k
  lossy <- "a product such as a' V a"
  read <- function(lim) {
    withr::local_options(frmtmb.joint_root_max = lim)
    fit <- frm(fo, data = d, REML = TRUE)
    list(fit = fit,
         noRE = fitted(fit, newdata = nd, re_formula = NA)[, "Est.Error"],
         RE = fitted(fit, newdata = nd)[, "Est.Error"],
         rows = fitted(fit)[, "Est.Error"],
         lin = frm_linpred(fit, newdata = nd, se.fit = TRUE)$se.fit,
         V = allow_warnings(vcov(fit), lossy),
         Vf = allow_warnings(vcov(fit, full = TRUE), lossy),
         jc = allow_warnings(frm_joint_cov(fit)$V, lossy))
  }
  dn <- read(joint_root_max)
  sp <- read(20)
  expect_null(attr(sdr_of(dn$fit)$joint_root, "rows"))
  expect_false(is.null(attr(sdr_of(sp$fit)$joint_root, "rows")))
  expect_identical(dn$fit$opt$par, sp$fit$opt$par)
  expect_length(sdr_of(sp$fit)$se_lost, 0L)
  for (nm in c("noRE", "RE", "rows", "lin")) {
    expect_lt(max(abs(unname(sp[[nm]]) / unname(dn[[nm]]) - 1)), 1e-7,
              label = nm)
  }
  # matrices, against their largest entry
  for (nm in c("V", "Vf", "jc")) {
    a <- unname(as.matrix(sp[[nm]]))
    b <- unname(as.matrix(dn[[nm]]))
    expect_lt(max(abs(a - b)) / max(abs(b)), 1e-9, label = nm)
  }
})

test_that("the item's whole-route fit above 4000 parameters is exact", {
  skip_on_cran()
  # Seed 1: 4500 groups of 2 rows, 4510 joint
  # parameters, the default limit. The sd is not lost, so nothing is
  # repaired; vcov() and fitted() read the whole inverse, which 0.82.0
  # and 0.83.0 took in the natural coordinates: fitted(re_formula = NA)
  # at x = 1 read 0.023272941 against a conditional lower bound of
  # 0.024359899, 4.5 percent low, and vcov() the same, with no warning
  set.seed(1)
  ng <- 4500L
  n <- 2L * ng
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)),
                  f = factor(rep(c("a", "b"), length.out = n)))
  d$y <- sin(3 * d$x) + stats::rnorm(n, 0, 0.3)
  for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
  fit <- frm(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g), data = d,
             REML = TRUE)
  expect_gt(nrow(sdr_of(fit)$jointPrecision), joint_root_max)
  X <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, d)
  nd <- data.frame(x = c(1, 1.5, 2), g = d$g[1])
  for (k in 1:7) nd[[paste0("x", k)]] <- nd$x^k
  A <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7, nd)
  th <- fit$opt$par
  s2 <- exp(2 * th[["betad"]])
  lt <- 2 * (th[["theta"]] - th[["betad"]])
  gl <- reml_gls(X, d$y, d$g, exp(lt))
  vref <- s2 * rowSums((A %*% gl$Ri)^2)
  lossy <- "a product such as a' V a"
  if (!length(sdr_of(fit)$se_lost)) {
    # what the variance parameters' uncertainty adds, as in the first
    # test of this file; a rounding that loses the sd leaves the
    # conditional part alone
    h <- 1e-4
    db <- (reml_gls(X, d$y, d$g, exp(lt + 2 * h))$beta -
             reml_gls(X, d$y, d$g, exp(lt - 2 * h))$beta) / (2 * h)
    J <- cbind(-db, db)
    Vt <- allow_warnings(vcov(fit, full = TRUE), lossy)
    Vt <- Vt[nrow(Vt) - 1:0, nrow(Vt) - 1:0]
    vref <- vref + rowSums((A %*% J %*% Vt) * (A %*% J))
  }
  fp <- fitted(fit, newdata = nd, re_formula = NA)
  expect_lt(max(abs(unname(fp[, "Est.Error"]) / sqrt(vref) - 1)), 1e-4)
  # vcov() is formed from the sparse whole inverse (joint_cov_whole());
  # the rows of the factor sdr_unwhiten() keeps, which hypothesis(), the
  # draws and interop read, give the same standard errors and matrix
  root <- sdr_of(fit)$joint_root
  expect_false(is.null(attr(root, "rows")))
  jb <- which(rownames(sdr_of(fit)$jointPrecision) == "beta")
  expect_lt(max(abs(sqrt(rowSums((A %*% root[jb, ])^2)) / sqrt(vref) - 1)),
            1e-4)
  V <- allow_warnings(vcov(fit), lossy)
  expect_lt(max(abs(unname(V) - tcrossprod(root[jb, ]))) / max(abs(V)),
            1e-12)
})

# 30 groups of 10 rows, a group effect, a raw polynomial: a gaussian
# response and a three-category ordinal one
sparse_route_data <- function(seed) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(1:30, length.out = 300)),
                  f = factor(rep(c("a", "b"), length.out = 300)))
  for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
  eta <- sin(3 * d$x) + stats::rnorm(30, 0, 0.5)[d$g] + 0.3 * (d$f == "b")
  d$y <- eta + stats::rnorm(300, 0, 0.3)
  d$yc <- factor(cut(0.8 * eta + stats::rlogis(300), c(-Inf, 0, 0.8, Inf),
                     labels = c("lo", "mid", "hi")), ordered = TRUE)
  d
}

test_that("frm_curve() and frm_lp_basis()'s V_root read the sparse route", {
  # frm_lp_basis() gave no V_root on the
  # sparse route, so frm_curve() refused ("disagrees with
  # frm_linpred(se.fit = TRUE) by 0.00132 relative") and the documented
  # recipe through V_root was not there. With the factor taken in the
  # whitened coordinates both agree with the dense route to 7.6e-10
  d <- sparse_route_data(1)
  fo <- y ~ f + x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
  grid <- data.frame(x = seq(1, 2, by = 0.1), f = factor("a", c("a", "b")))
  for (k in 1:7) grid[[paste0("x", k)]] <- grid$x^k
  read <- function(lim) {
    withr::local_options(frmtmb.joint_root_max = lim)
    fit <- frm(fo, data = d, REML = TRUE)
    lb <- frm_lp_basis(fit, newdata = grid, re_formula = NA)
    list(fit = fit, lb = lb,
         se = frm_linpred(fit, newdata = grid, re_formula = NA,
                          se.fit = TRUE)$se.fit,
         cv = frm_curve(fit, newdata = grid, re_formula = NA,
                        simultaneous = FALSE)$.se)
  }
  dn <- read(joint_root_max)
  sp <- read(20)
  expect_true(inherits(get_joint_cov(sp$fit)$V, "frm_joint_sparse"))
  expect_false(is.null(sp$lb$V_root))
  rec <- sqrt(rowSums((sp$lb$A %*% sp$lb$V_root)^2) +
                rowSums((sp$lb$A %*% sp$lb$V_rest) * sp$lb$A))
  expect_lt(max(abs(rec / sp$se - 1)), 1e-7)
  expect_lt(max(abs(sp$cv / dn$cv - 1)), 1e-7)
  expect_lt(max(abs(sp$se / dn$se - 1)), 1e-7)
})

test_that("a cumulative fit's fitted() reads the sparse route", {
  # fit_fd_se() needs the factor's rows at
  # the group effects (fd_joint_root()); the sparse route had none, and
  # the per-parameter differences that took over lose every digit of
  # J V J' on a raw polynomial: Est.Error up to 7.39 for a probability,
  # 124 times the dense route's. The factor is now taken over the drawn
  # parameters in the whitened coordinates (jcs_fd_root()): within 4e-7
  # of the dense route
  d <- sparse_route_data(1)
  nd <- d[c(1:6, 151:156), ]
  read <- function(lim) {
    withr::local_options(frmtmb.joint_root_max = lim)
    fit <- frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
               family = cumulative(), REML = TRUE)
    list(fit = fit, new = fitted(fit, newdata = nd)[, "Est.Error", ],
         rows = fitted(fit)[, "Est.Error", ])
  }
  dn <- read(joint_root_max)
  sp <- read(20)
  expect_false(is.null(sp$fit$beta_whiten))
  expect_true(inherits(get_joint_cov(sp$fit)$V, "frm_joint_sparse"))
  expect_identical(dn$fit$opt$par, sp$fit$opt$par)
  for (nm in c("new", "rows")) {
    expect_lt(max(abs(sp[[nm]] / dn[[nm]] - 1)), 1e-5, label = nm)
  }
  expect_length(sdr_of(sp$fit)$se_lost, 0L)
  expect_lt(max(sp$rows), 0.5)
})

test_that("a cumulative REML fit with a lost sd predicts as one without it", {
  skip_on_cran()
  # At seed 2 the group log sd runs to -354.9 and its
  # Hessian row is not finite, so it is lost. The inverse of the joint
  # precision was then NaN, and fitted() differenced the raw polynomial's
  # natural coefficients: Est.Error up to 5.59, 141 times an independent
  # reference, with no warning. With the sd held
  # at its estimate the group effects stay at 0, so the fit predicts as
  # the model without the group term. The covariate is moved by a few
  # ulps per draw: a draw whose sd stops short of the loss predicts the
  # same way. Each fit takes its outer Hessian by differences, which are
  # up to 7.8e-4 off on a cumulative fit; the two
  # agreed within 5.3e-5 (fitted()) and 1.4e-4 (summary()) over these
  # draws
  d0 <- sparse_route_data(2)
  rows <- c(1:6, 151:156)
  lost <- 0L
  for (k in 0:19) {
    d <- d0
    d$x <- d0$x * (1 + 2e-15 * k)
    for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
    nd <- d[rows, ]
    fit <- allow_warnings(
      frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
          family = cumulative(), REML = TRUE),
      "Standard errors are not available")
    ref <- frm(yc ~ x1 + x2 + x3 + x4 + x5, data = d,
               family = cumulative(), REML = TRUE)
    lost <- lost + identical(names(sdr_of(fit)$se_lost), "theta_1")
    for (nd_k in list(NULL, nd)) {
      a <- fitted(fit, newdata = nd_k)[, "Est.Error", ]
      b <- fitted(ref, newdata = nd_k)[, "Est.Error", ]
      expect_lt(max(abs(a / b - 1)), 1e-3)
    }
    sa <- summary(fit)$fixed[, "Est.Error"]
    sb <- summary(ref)$fixed[, "Est.Error"]
    expect_lt(max(abs(sa / sb - 1)), 1e-3)
  }
  expect_gt(lost, 0L)
})

# A degree-7 cumulative design: x
# in [1, 2], so the constant is nearly in the span of x..x^7 and the
# first threshold trades off with the coefficients
cum7_data <- function(seed, k = 0L) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(1:30, length.out = 300)))
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  invisible(stats::rnorm(30, 0, 0.5))
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(300),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  d
}

# Its REML fit in RTMB, coefficients on an orthonormal basis of the design
# and group effects inner: the marginal SE of every coefficient and of
# every fitted probability, from solve() of sdreport()'s joint precision,
# at `at` = (a1, a2, theta), the package's outer estimates, where given:
# along the nearly flat threshold the optimizer can stop hundreds of units
# from the reference's optimum (-879.3 against -9.2e-5 under OpenBLAS
# 0.3.26), and the covariance there is what the
# package's fit reads
cum7_reference <- function(d, at = NULL) {
  X <- as.matrix(d[, paste0("x", 1:7)])
  qx <- qr(X)
  Qx <- qr.Q(qx)
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  I1 <- as.numeric(y == 1)
  I2 <- as.numeric(y == 2)
  I3 <- as.numeric(y == 3)
  nll <- function(p) {
    RTMB::getAll(p)
    eta <- drop(Qx %*% gamma) + b[gi]
    # in log space: at a threshold of 2e4 the inner start (gamma = 0) has
    # probabilities that round to 0
    z <- a1 - eta
    z2 <- z + exp(a2)
    lo <- function(x) RTMB::logspace_add(0 * x, -x)
    sum(I1 * lo(z) + I2 * (lo(z2) + lo(-z) - log(1 - exp(-exp(a2)))) +
          I3 * lo(-z2)) - sum(RTMB::dnorm(b, 0, exp(theta), log = TRUE))
  }
  obj <- RTMB::MakeADFun(nll, list(a1 = 0, a2 = 0, theta = log(0.4),
                                   gamma = rep(0, 7), b = rep(0, 30)),
                         random = c("gamma", "b"), silent = TRUE)
  if (is.null(at)) {
    at <- suppressWarnings(stats::nlminb(obj$par, obj$fn, obj$gr))$par
  }
  rp <- RTMB::sdreport(obj, par.fixed = at, getJointPrecision = TRUE)
  V <- as.matrix(solve(rp$jointPrecision))
  invisible(obj$fn(at))
  nm <- names(obj$env$last.par)
  pr <- obj$env$last.par
  ig <- which(nm == "gamma")
  ib <- which(nm == "b")
  Ri <- backsolve(qr.R(qx), diag(7))
  Vb <- matrix(0, 7, 7)
  Vb[qx$pivot, qx$pivot] <- Ri %*% V[ig, ig] %*% t(Ri)
  eta <- drop(Qx %*% pr[ig]) + pr[ib][gi]
  t1 <- pr[["a1"]]
  t2 <- t1 + exp(pr[["a2"]])
  fz <- function(z) stats::dlogis(z)
  se <- matrix(NA_real_, nrow(d), 3)
  for (k in 1:3) {
    G <- matrix(0, nrow(d), length(nm))
    de <- switch(k, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
    dt1 <- switch(k, fz(t1 - eta), -fz(t1 - eta), 0)
    dt2 <- switch(k, 0, fz(t2 - eta), -fz(t2 - eta))
    G[, ig] <- de * Qx
    G[cbind(seq_len(nrow(d)), ib[gi])] <- de
    G[, nm == "a1"] <- dt1 + dt2
    G[, nm == "a2"] <- dt2 * exp(pr[["a2"]])
    se[, k] <- sqrt(rowSums((G %*% V) * G))
  }
  list(coef = sqrt(diag(Vb)), fitted = se)
}

# One draw of the degree-7 cumulative design against the RTMB reference
# at the package's estimates: every coefficient SE and every fitted()
# entry is either NaN, with a fitted() warning naming a lost parameter
# when fitted() has one, or within 1e-2 (coefficients) and 5e-3 (fitted)
# of the reference's marginal SE. Returns the lost names, or NULL where
# the reference is not finite at the package's estimates (a stop far
# along the ridge can leave its joint precision indefinite there: one
# draw under OpenBLAS 0.3.26). `lost_only` checks a
# draw only where something was lost
cum7_check <- function(k, lost_only = FALSE) {
  d <- cum7_data(1, k)
  fo <- yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
  fit <- allow_warnings(frm(fo, data = d, family = cumulative(),
                            REML = TRUE),
                        "Standard errors are not available")
  nm <- names(sdr_of(fit)$se_lost)
  if (lost_only && !length(nm)) return(list(lost = nm, coef_finite = NA))
  th <- fit$opt$par
  ref <- cum7_reference(d, c(th[names(th) == "tau_raw"], th[["theta"]]))
  if (!all(is.finite(ref$fitted)) || !all(is.finite(ref$coef))) return(NULL)
  xs <- paste0("x", 1:7)
  quiet <- c("a product such as a' V a", "Some standard errors are not finite")
  se <- unname(allow_warnings(summary(fit), quiet)$fixed[xs, "Est.Error"])
  expect_true(all(is.nan(se) | abs(se / ref$coef - 1) < 1e-2))
  fv <- allow_warnings(vcov(fit), quiet)
  expect_identical(is.nan(unname(sqrt(diag(fv)[xs]))), is.nan(se))
  w <- character()
  fi <- withCallingHandlers(fitted(fit), warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })[, "Est.Error", ]
  expect_true(all(is.nan(fi) | abs(fi / ref$fitted - 1) < 5e-3))
  if (any(is.nan(fi))) expect_true(any(grepl(nm[1], w, fixed = TRUE)))
  expect_gt(sum(is.finite(fi)), 0L)
  list(lost = nm, coef_finite = sum(is.finite(se)))
}

test_that("a REML direction lost through the coefficients takes them", {
  skip_on_cran()
  # With the check's re-measurement of an
  # unresolved row (se_axis_remeasure()) taken out, the fit loses its
  # first threshold ("flat" or "concave"), and the coefficients' mode
  # moves with it through J = -Qrr^-1 Qrf. Held at the threshold alone,
  # summary() and vcov() gave x1 3256 where the marginal SE is 134940 (6
  # to 41 times too small) and fitted() was NaN in every entry once the
  # direction was tested, or 0.79 to 1.00 of the marginal held. Lifted
  # into the coefficients, every coefficient the direction moves is NaN,
  # and an estimable fitted value reads the marginal covariance, with the
  # curvature the objective measures along the direction
  # (joint_cov_marginal()): within 4.8e-4 of the reference over seeds 1
  # to 8. Every draw moves the covariate by a few
  # ulps; a draw that keeps the threshold reads the Hessian's noise there
  # without the re-measurement, which is the next test's case
  local_mocked_bindings(se_axis_remeasure = function(...) NULL,
                        .package = "frmtmb")
  lost <- 0L
  for (k in 0:19) {
    r <- cum7_check(k, lost_only = TRUE)
    lost <- lost + length(r$lost)
  }
  expect_gt(lost, 0L)
})

test_that("an unresolved REML threshold is measured by the objective", {
  skip_on_cran()
  # The first
  # threshold's diagonal in the fit-time Hessian is noise (-3.75e-7,
  # 5.96e-8, 9.77e-7 on draws 0, 2 and 7, against row noise of 4.3e-7,
  # 3.2e-7, 1.8e-7), where the objective's curvature along it is
  # 1.3069e-9. Through 0.84.0 the check lost it on
  # most draws and kept a covariance 750 times too narrow along it on the
  # rest, with coefficient standard errors 0.85 to 0.96 relative off and
  # fitted() 0.14, in silence. Measured by the
  # objective, nothing is lost and every coefficient gets the reference's
  # marginal SE: within 2.9e-3 over these draws, fitted() within 7.6e-4
  checked <- 0L
  finite <- 0L
  for (k in 0:19) {
    r <- cum7_check(k)
    if (is.null(r)) next
    checked <- checked + 1L
    finite <- finite + r$coef_finite
  }
  expect_gt(checked, 0L)
  expect_identical(finite, 7L * checked)
})

test_that("jcs_fd_root() factors drawn parameters whose sds differ by 1e9", {
  # The drawn block's factor has full column rank by
  # construction, but qr.solve()'s default rank tolerance of 1e-7 called
  # it singular at sd ratios of 1e8 and more with a correlation, and
  # fitted() stopped with "singular matrix 'a' in solve". One group effect and
  # three drawn
  # parameters, held as a sparse joint covariance with M the identity.
  # The group effect's variance given the drawn parameters is Qrr^-1 =
  # 0.25 whatever Vf is (V_bd = J Vf), so Vrest[b, b] is checked against
  # it: K K' + Vrest = V holds at that entry by construction and cannot
  # see an error there
  sparse_one <- function(Vf, J) {
    Qrr <- Matrix::forceSymmetric(Matrix::sparseMatrix(i = 1, j = 1, x = 4))
    structure(
      list(L = Matrix::Cholesky(Qrr, perm = TRUE, super = TRUE, LDL = FALSE),
           r = 1L, f = 2:4, J = J, Vf = Vf, p = 4L,
           names = c("b", "beta", "beta", "theta"),
           M = Matrix::sparseMatrix(i = 1:4, j = 1:4, x = 1), Rf = NULL),
      class = "frm_joint_sparse")
  }
  pos <- c(2L, 3L, 4L, 1L)
  s <- c(1, 2, 1e9)
  Cr <- matrix(0.5, 3, 3)
  diag(Cr) <- 1
  S <- sparse_one(Cr * outer(s, s), matrix(c(0.3, 0.2, 0.1) / s, 1, 3))
  out <- jcs_fd_root(S, pos, 3L)
  V <- jcs_block(S, pos, pos)
  # against each entry's own scale: the sds span nine orders, and the
  # error grows with their ratio, 1.1e-9 at 1e7 and 9.9e-9 at 1e9
  err <- abs(tcrossprod(out$K) + out$Vrest - V) /
    sqrt(outer(diag(V), diag(V)))
  expect_lt(max(err), 1e-6)
  expect_lt(abs(out$Vrest[4, 4] / 0.25 - 1), 1e-6)
  # A drawn covariance of rank 2 of 3 whose correlation chol() takes on
  # rounding (a lost direction that mixes parameters leaves
  # cov_fixed_prop so): the factor of that chol() gave Vrest[b, b] off
  # by up to 4e12 or below 0, and
  # takes the eigen route now (jcs_psd_factor())
  set.seed(11)
  took <- 0L
  for (i in 1:200) {
    A <- matrix(stats::rnorm(6), 3, 2)
    s <- exp(stats::rnorm(3, 0, 8))
    Vf <- (A %*% t(A)) * outer(s, s)
    C <- Vf / sqrt(outer(diag(Vf), diag(Vf)))
    if (is.null(tryCatch(chol(C), error = function(e) NULL))) next
    took <- took + 1L
    out <- jcs_fd_root(sparse_one(Vf, matrix(stats::rnorm(3) / s, 1, 3)),
                       pos, 3L)
    expect_lt(abs(out$Vrest[4, 4] / 0.25 - 1), 1e-6)
  }
  expect_gt(took, 0L)
})

test_that("emmeans() of a whitened REML fit reads the joint factor", {
  # emm_basis()'s test for a covariance held as a
  # factor read `cov_fixed_root` only, so a whitened REML fit took the
  # design route, where emmeans forms X V X' from the natural matrix:
  # 1.6e-4 off frm_linpred() on the dense route and 1.5e-5 on the sparse
  # one. The response is moved by a few ulps
  # per draw
  skip_if_not_installed("emmeans")
  skip_on_cran()
  d <- sparse_route_data(1)
  y0 <- d$y
  fo <- y ~ f + x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
  grid <- data.frame(f = factor(c("a", "b")))
  for (k in 1:7) grid[[paste0("x", k)]] <- mean(d[[paste0("x", k)]])
  for (k in 0:19) {
    d$y <- y0 * (1 + 2e-15 * k)
    for (lim in c(joint_root_max, 20)) {
      withr::local_options(frmtmb.joint_root_max = lim)
      fit <- frm(fo, data = d, REML = TRUE)
      expect_false(is.null(sdr_of(fit)$joint_root))
      em <- as.data.frame(emmeans::emmeans(fit, ~ f))
      lp <- frm_linpred(fit, newdata = grid, re_formula = NA, se.fit = TRUE)
      expect_lt(max(abs(em$SE / lp$se.fit - 1)), 1e-7)
    }
  }
})

test_that("a REML fit shows a lost parameter as NaN and reads it held", {
  skip_on_cran()
  # The `(1 + x1 | g)` fit's
  # correlation runs to its boundary and is lost. vcov(full = TRUE) read
  # the inverse of the joint precision, whose row of the correlation is
  # no covariance: a variance of -1.7e5, beside sds whose variances
  # (0.018) were not the ones summary() reads (0.242, 0.046). summary()
  # gave the coefficients the standard errors of the whitened
  # coordinates, 0.029 for x1 where vcov() gave 372 (z value 4752).
  # The response is moved by a few ulps per draw;
  # a draw whose correlation stops short of the boundary loses nothing
  set.seed(2)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(1:30, length.out = 300)),
                  h = factor(sample(rep(1:12, length.out = 300))),
                  f = factor(rep(c("a", "b"), length.out = 300)))
  for (k in 1:5) d[[paste0("x", k)]] <- d$x^k
  ug <- stats::rnorm(30, 0, 0.5)
  sg <- stats::rnorm(30, 0, 0.4)
  invisible(stats::rnorm(12, 0, 0.3))
  y0 <- sin(3 * d$x) + ug[d$g] + 0.3 * (d$f == "b") + sg[d$g] * d$x +
    stats::rnorm(300, 0, 0.3)
  X <- stats::model.matrix(~ x1 + x2 + x3 + x4 + x5, d)
  lossy <- "a product such as a' V a"
  lost <- 0L
  for (k in 0:19) {
    d$y <- y0 * (1 + 2e-15 * k)
    fit <- allow_boundary(frm(y ~ x1 + x2 + x3 + x4 + x5 + (1 + x1 | g),
                              data = d, REML = TRUE))
    sdr <- sdr_of(fit)
    Vf <- allow_warnings(vcov(fit, full = TRUE), lossy)
    j <- match(names(sdr$se_lost), rownames(Vf))
    expect_false(anyNA(j))
    lost <- lost + length(j)
    # shown NaN where lost; elsewhere the covariance summary() reads
    expect_true(all(is.nan(Vf[j, ])) && all(is.nan(Vf[, j])))
    if (length(j)) {
      keep <- setdiff(seq_len(nrow(Vf)), j)
      expect_identical(unname(Vf[keep, keep]),
                       unname(sdr$cov_fixed_prop[keep, keep]))
    }
    V <- allow_warnings(vcov(fit), lossy)
    se <- unname(sqrt(diag(V)))
    expect_lt(max(abs(unname(summary(fit)$fixed[, "Est.Error"]) / se - 1)),
              1e-9)
    # GLS at the estimates holds the variance parameters, so it is a lower
    # bound; through the QR of the whitened design, as reml_gls() does
    sdg <- summary(fit)$random$g[, "Estimate"]
    sig <- exp(fit$opt$par[["betad"]])
    G <- matrix(c(sdg[1]^2, sdg[3] * sdg[1] * sdg[2],
                  sdg[3] * sdg[1] * sdg[2], sdg[2]^2), 2)
    S <- diag(sig^2, 300)
    for (ix in split(seq_len(300), d$g)) {
      Zi <- cbind(1, d$x1[ix])
      S[ix, ix] <- S[ix, ix] + Zi %*% G %*% t(Zi)
    }
    q <- qr(forwardsolve(t(chol(S)), X), tol = 1e-12)
    Ri <- matrix(0, ncol(X), ncol(X))
    Ri[q$pivot, ] <- backsolve(qr.R(q), diag(ncol(X)))
    gls <- sqrt(rowSums(Ri^2))
    expect_gt(min(se / gls), 1 - 1e-6)
  }
  expect_gt(lost, 0L)
})

test_that("a whitened REML fit whose sparse route fails keeps NaN SEs", {
  # The sparse route fails only where the inner block of the whitened
  # precision does not factor; the natural inverse is then no answer,
  # and the coefficients' standard errors stay NaN with a warning, as in
  # 0.83.0. Mocked here: the block of a fit at a maximum factors
  set.seed(1)
  d <- data.frame(x = stats::runif(200, 1, 2),
                  g = factor(rep(1:20, length.out = 200)))
  d$y <- sin(3 * d$x) + stats::rnorm(200, 0, 0.3)
  for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
  withr::local_options(frmtmb.joint_root_max = 20)
  fit <- frm(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g), data = d,
             REML = TRUE)
  expect_identical(unname(sdr_of(fit)$se_lost), "boundary")
  local_mocked_bindings(jcs_joint_cov = function(...) NULL, .package = "frmtmb")
  nd <- data.frame(x = c(1, 1.5, 2), g = d$g[1])
  for (k in 1:7) nd[[paste0("x", k)]] <- nd$x^k
  fp <- allow_warnings(fitted(fit, newdata = nd, re_formula = NA),
                       "does not factor",
                       require = "above 20 joint parameters")
  expect_true(all(is.nan(fp[, "Est.Error"])))
  expect_true(all(is.finite(fp[, "Estimate"])))
})

test_that("a well-conditioned REML fit keeps its natural coordinates", {
  # the guard's absent case: degree 2 is far below the condition number
  # at which the design's coordinates are taken
  d <- reml_data(1, 2)
  fit <- frm(y ~ x1 + x2 + (1 | g), data = d, REML = TRUE)
  expect_null(fit$beta_whiten)
  expect_null(sdr_of(fit)$joint_root)
  expect_null(frmtmb:::beta_whitener(fit$frame))
})

# the restricted log-likelihood at (log sigma, log sd) = th, in double
# through the whitened QR: -2 l = (n - p) log(2 pi) + log|V| +
# log|X' V^-1 X| + r' V^-1 r
reml_loglik <- function(X, y, g, th) {
  s2 <- exp(2 * th[1])
  t <- exp(2 * (th[2] - th[1]))
  Xt <- X
  yt <- y
  ld <- 0
  for (ix in split(seq_along(y), g)) {
    ng <- length(ix)
    a <- (1 - 1 / sqrt(1 + ng * t)) / ng
    yt[ix] <- y[ix] - a * sum(y[ix])
    Xt[ix, ] <- X[ix, , drop = FALSE] -
      a * rep(colSums(X[ix, , drop = FALSE]), each = ng)
    ld <- ld + log(1 + ng * t)
  }
  q <- qr(Xt, tol = 1e-12)
  n <- length(y)
  p <- ncol(X)
  rss <- sum(qr.resid(q, yt)^2)
  -((n - p) * log(2 * pi) + n * log(s2) + ld +
      2 * sum(log(abs(diag(qr.R(q))))) - p * log(s2) + rss / s2) / 2
}

test_that("REML logLik of a whitened fit is the restricted likelihood", {
  # Laplace over gamma integrated over beta / |det T|: a development
  # build after 0.71.0 put logLik 13.5, 20.3 and 28.4 below lme4's at
  # degrees 4 to 6. Against the
  # restricted log-likelihood in double (whitened QR) at the fit's own
  # estimates, and lme4's where lme4 keeps its digits (degree 4 and 5;
  # at degree 6 lme4's own criterion is 1.6e-4 off)
  skip_if_not_installed("lme4")
  for (deg in 4:6) {
    d <- reml_data(1, deg)
    xn <- paste0("x", seq_len(deg))
    fo <- stats::as.formula(paste("y ~", paste(xn, collapse = " + "),
                                  "+ (1 | g)"))
    fit <- frm(fo, data = d, REML = TRUE)
    expect_false(is.null(fit$beta_whiten))
    X <- stats::model.matrix(stats::as.formula(paste("~",
                                       paste(xn, collapse = " + "))), d)
    ll <- as.numeric(stats::logLik(fit))
    ref <- reml_loglik(X, d$y, d$g, unname(fit$opt$par))
    expect_lt(abs(ll / ref - 1), 1e-9)
    if (deg <= 5) {
      l <- suppressWarnings(lme4::lmer(fo, data = d, REML = TRUE))
      expect_lt(abs(ll / as.numeric(stats::logLik(l)) - 1), 1e-7)
    }
  }
})

test_that("a shifted covariate leaves the REML logLik where it was", {
  # the restricted likelihood does not depend on a shift of a covariate;
  # `Days + 1e5` takes the whitener and `Days` does not, and they gave
  # -587.808 and -586.742 for one model
  skip_if_not_installed("lme4")
  d <- lme4::sleepstudy
  d$s <- d$Days + 1e5
  f0 <- frm(Reaction ~ Days + (1 | Subject), data = d, REML = TRUE)
  f1 <- frm(Reaction ~ s + (1 | Subject), data = d, REML = TRUE)
  expect_null(f0$beta_whiten)
  expect_false(is.null(f1$beta_whiten))
  l0 <- as.numeric(stats::logLik(f0))
  expect_lt(abs(as.numeric(stats::logLik(f1)) / l0 - 1), 1e-9)
})

test_that("a whitened REML fit keeps no whole joint covariance after vcov()", {
  # vcov(), summary() and hypothesis() of such a fit read blocks of the
  # joint covariance, whose dense factor the sdreport keeps. The whole
  # product of that factor was memoized on the fit: 186 MB in its saveRDS()
  # at 3508 joint parameters, against 50 MB without it, and 19.5 s to the
  # first vcov() against 12.6
  d <- reml_data(1, 5)
  fit <- frm(y ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d, REML = TRUE)
  root <- sdr_joint_of(fit)$joint_root
  expect_false(is.null(root))
  V <- allow_warnings(vcov(fit, full = TRUE), "a product such as a' V a")
  allow_warnings(summary(fit), "a product such as a' V a")
  expect_null(fit$cache$Vinverse)
  jw <- joint_cov_inverse(fit)
  expect_s3_class(jw$V, "frm_joint_root")
  # a block is the whole product's block, and the whole is the product
  W <- tcrossprod(root)
  dimnames(W) <- dimnames(joint_precision(fit))
  expect_identical(as.matrix(jw$V), W)
  jb <- which(rownames(W) == "beta")
  expect_equal(jw$V[jb, jb, drop = FALSE], W[jb, jb, drop = FALSE],
               tolerance = 1e-14)
})

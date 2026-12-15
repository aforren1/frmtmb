# sar(), brms's spatial simultaneous autoregressive term, registered
# through frmtmb_register_autocor(). The references are dense
# multivariate densities written here; the brms rows at the end compare
# with brms 2.23.0's own Stan program.

sar_lattice <- function(k, queen = FALSE) {
  g <- expand.grid(r = seq_len(k), c = seq_len(k))
  n <- nrow(g)
  outer(seq_len(n), seq_len(n), function(i, j) {
    dr <- abs(g$r[i] - g$r[j])
    dc <- abs(g$c[i] - g$c[j])
    as.numeric(if (queen) pmax(dr, dc) == 1 else dr + dc == 1)
  })
}

sar_data <- function(k = 7, rho = 0.5, seed = 2, queen = FALSE) {
  set.seed(seed)
  A <- sar_lattice(k, queen)
  W <- A / rowSums(A)
  n <- nrow(W)
  d <- data.frame(x = rnorm(n))
  IA <- diag(n) - rho * W
  d$ylag <- as.vector(solve(IA, 1 + 0.5 * d$x + rnorm(n, 0, 0.7)))
  d$yerr <- 1 + 0.5 * d$x + as.vector(solve(IA, rnorm(n, 0, 0.7)))
  list(d = d, W = W, A = A, n = n)
}

dense_mvn <- function(y, m, S) {
  R <- chol(S)
  z <- backsolve(R, y - m, transpose = TRUE)
  -0.5 * length(y) * log(2 * pi) - sum(log(diag(R))) - 0.5 * sum(z^2)
}

sar_rho_of <- function(fit) {
  ac <- fit$frame[["autocor"]][[1L]]
  unname(frmtmb:::autocor_natural(
    fit$estimates[["thetaac"]][ac[["theta_idx"]]], ac))
}

test_that("the lag SAR is the dense gaussian of A y - mu, with mean
           A^-1 mu", {
  s <- sar_data()
  d <- s$d
  W <- s$W
  fit <- frm(ylag ~ x + sar(W), data = d, data2 = list(W = W))
  rho <- sar_rho_of(fit)
  A <- diag(s$n) - rho * W
  eta <- frm_linpred(fit)
  m <- as.vector(solve(A, eta))
  S <- sigma(fit)^2 * solve(crossprod(A))
  ll <- as.numeric(logLik(fit))
  # an identity at the estimates, so rounding only
  expect_equal(ll, dense_mvn(d$ylag, m, S), tolerance = 1e-10)
  # and a maximum: the same density in its change-of-variables form,
  # log|A| from a dense determinant, optimized on its own
  X <- cbind(1, d$x)
  ev <- eigen(W, only.values = TRUE)$values
  lo <- 1 / min(Re(ev))
  hi <- 1 / max(Re(ev))
  nll <- function(p) {
    r <- lo + (hi - lo) / (1 + exp(-p[4]))
    Ap <- diag(s$n) - r * W
    e <- as.vector(Ap %*% d$ylag - X %*% p[1:2])
    -(sum(stats::dnorm(e, 0, exp(p[3]), log = TRUE)) +
        as.numeric(determinant(Ap)$modulus))
  }
  op <- stats::optim(c(0, 0, 0, 0), nll, method = "BFGS",
                     control = list(reltol = 1e-12, maxit = 1000))
  expect_lte(-op$value, ll + 1e-7 * abs(ll))
  # brms's posterior_epred(): the mean of the response
  expect_equal(unname(fitted(fit)[, "Estimate"]), m, tolerance = 1e-10)
  r <- residuals(fit)[, "Estimate"]
  expect_equal(unname(r), d$ylag - m, tolerance = 1e-10)
  rp <- residuals(fit, type = "pearson")[, "Estimate"]
  expect_equal(unname(rp), (d$ylag - m) / sqrt(diag(S)), tolerance = 1e-9)
  expect_equal(unname(autocor_matrix(fit)), solve(crossprod(A)),
               tolerance = 1e-9)
  # brms's names
  expect_true("lagsar" %in% variables(fit))
  cv <- confint_varcorr(fit)
  expect_identical(cv$term, "lagsar")
  expect_equal(cv$estimate, rho)
  expect_true(cv$lwr < rho && rho < cv$upr)
})

test_that("the error SAR is the dense gaussian of A (y - mu), with mean
           mu", {
  s <- sar_data()
  d <- s$d
  W <- s$W
  fit <- frm(yerr ~ x + sar(W, type = "error"), data = d,
             data2 = list(W = W))
  rho <- sar_rho_of(fit)
  A <- diag(s$n) - rho * W
  eta <- frm_linpred(fit)
  expect_equal(as.numeric(logLik(fit)),
               dense_mvn(d$yerr, eta, sigma(fit)^2 * solve(crossprod(A))),
               tolerance = 1e-10)
  expect_equal(unname(fitted(fit)[, "Estimate"]), unname(eta),
               tolerance = 1e-12)
  expect_true("errorsar" %in% variables(fit))
  # brms reads a unique abbreviation of the type
  f2 <- frm(yerr ~ x + sar(W, type = "e"), data = d, data2 = list(W = W))
  expect_identical(as.numeric(logLik(f2)), as.numeric(logLik(fit)))
})

test_that("sar() under student() is the multivariate t of the
           innovations", {
  s <- sar_data(seed = 3)
  d <- s$d
  W <- s$W
  fit <- frm(ylag ~ x + sar(W), family = student(), data = d,
             data2 = list(W = W))
  # one response is one multivariate-t draw, so nu is checked at a
  # point: nu = 5, rho = 0.3 (nu's link is log(nu - 1))
  p <- fit$obj$env$last.par.best
  bd <- which(names(p) == "betad")
  p[bd[2L]] <- log(5 - 1)
  aux <- fit$frame[["autocor"]][[1L]][["aux"]]
  p[names(p) == "thetaac"] <- stats::qlogis((0.3 - aux$lo) /
                                              (aux$hi - aux$lo))
  b <- p[names(p) == "beta"]
  sg <- exp(p[bd[1L]])
  A <- diag(s$n) - 0.3 * W
  r <- as.vector(A %*% d$ylag - cbind(1, d$x) %*% b)
  n <- s$n
  nu <- 5
  ref <- lgamma((nu + n) / 2) - lgamma(nu / 2) - n / 2 * log(nu * pi) -
    n * log(sg) + as.numeric(determinant(A)$modulus) -
    (nu + n) / 2 * log1p(sum(r^2) / (sg^2 * nu))
  expect_equal(-fit$obj$fn(p), unname(ref), tolerance = 1e-10)
})

test_that("rho lives on (1 / min eigenvalue, 1 / max eigenvalue)", {
  # a queen lattice, whose row-standardized W has its smallest
  # eigenvalue well above -1: brms's interval (min, max eigenvalue)
  # cuts off rho below it, and the data are drawn there
  s <- sar_data(k = 8, rho = -0.8, seed = 7, queen = TRUE)
  W <- s$W
  ev <- range(Re(eigen(W, only.values = TRUE)$values))
  expect_gt(ev[1L], -0.8)
  fit <- frm(ylag ~ x + sar(W), data = s$d, data2 = list(W = W))
  rho <- sar_rho_of(fit)
  expect_lt(rho, ev[1L])
  expect_gt(rho, 1 / ev[1L])
  aux <- fit$frame[["autocor"]][[1L]][["aux"]]
  expect_equal(c(aux$lo, aux$hi), 1 / ev, tolerance = 1e-10)
  # an unstandardized W: the interval is (1 / min, 1 / max) of ITS
  # eigenvalues, so rho * max eigenvalue stays below 1
  A <- s$A
  fa <- frm(ylag ~ x + sar(A), data = s$d, data2 = list(A = A))
  ra <- sar_rho_of(fa)
  expect_lt(ra * max(eigen(A, only.values = TRUE)$values), 1)
})

test_that("sar() takes a sparse Matrix, an nb and a listw object, and
           drops the rows the model drops", {
  s <- sar_data()
  d <- s$d
  W <- s$W
  f0 <- frm(ylag ~ x + sar(W), data = d, data2 = list(W = W))
  fs <- frm(ylag ~ x + sar(Ws), data = d,
            data2 = list(Ws = Matrix::Matrix(W, sparse = TRUE)))
  expect_equal(as.numeric(logLik(fs)), as.numeric(logLik(f0)),
               tolerance = 1e-12)
  # spdep's classes, built by hand: an nb object is a list of neighbor
  # indices, and nb2mat() row-standardizes it, which brms relies on
  nb <- structure(lapply(seq_len(s$n), function(i) which(s$A[i, ] > 0)),
                  class = "nb")
  fn <- frm(ylag ~ x + sar(nb), data = d, data2 = list(nb = nb))
  expect_equal(as.numeric(logLik(fn)), as.numeric(logLik(f0)),
               tolerance = 1e-12)
  lw <- structure(list(neighbours = nb,
                       weights = lapply(nb, function(v) {
                         rep(1 / length(v), length(v))
                       })), class = c("listw", "nb"))
  fl <- frm(ylag ~ x + sar(lw), data = d, data2 = list(lw = lw))
  expect_equal(as.numeric(logLik(fl)), as.numeric(logLik(f0)),
               tolerance = 1e-12)
  nb0 <- nb
  nb0[[3]] <- 0L
  expect_error(frm(ylag ~ x + sar(nb0), data = d, data2 = list(nb0 = nb0)),
               "without neighbors", class = "frmtmb_error")
  # brms drops the rows of W the model drops, and does not
  # re-standardize
  dn <- d
  dn$x[c(4, 30)] <- NA
  fna <- suppressMessages(frm(ylag ~ x + sar(W), data = dn,
                              data2 = list(W = W)))
  keep <- setdiff(seq_len(s$n), c(4, 30))
  fk <- frm(ylag ~ x + sar(Wk), data = d[keep, ],
            data2 = list(Wk = W[keep, keep]))
  expect_equal(as.numeric(logLik(fna)), as.numeric(logLik(fk)),
               tolerance = 1e-12)
})

test_that("sar() draws carry the fitted covariance, and newdata on the
           fitted rows is a counterfactual", {
  s <- sar_data(k = 4)
  d <- s$d
  W <- s$W
  fit <- frm(ylag ~ x + sar(W), data = d, data2 = list(W = W))
  A <- diag(s$n) - sar_rho_of(fit) * W
  S <- sigma(fit)^2 * solve(crossprod(A))
  m <- as.vector(solve(A, frm_linpred(fit)))
  sims <- as.matrix(simulate(fit, nsim = 4000, seed = 9))
  # moment checks against the sampling error at 4000 draws
  expect_lt(max(abs(rowMeans(sims) - m)), 6 * sqrt(max(diag(S)) / 4000))
  expect_lt(max(abs(stats::cov(t(sims)) - S)) / max(diag(S)),
            6 * sqrt(2 / 4000))
  # newdata on the fitted rows, with x moved: the mean is
  # A^-1 X_new b, as brms's posterior_epred() gives it, and the draws
  # carry the same covariance
  nd <- d
  nd$x <- nd$x + 1
  eta <- frm_linpred(fit, newdata = nd)
  mn <- as.vector(solve(A, eta))
  expect_equal(unname(fitted(fit, newdata = nd)[, "Estimate"]), mn,
               tolerance = 1e-10)
  sn <- as.matrix(simulate(fit, newdata = nd, nsim = 4000, seed = 9))
  expect_lt(max(abs(rowMeans(sn) - mn)), 6 * sqrt(max(diag(S)) / 4000))
  expect_identical(dim(predict(fit, newdata = nd)), c(s$n, 4L))
  # the error SAR moves no row's mean
  fe <- frm(yerr ~ x + sar(W, type = "error"), data = d,
            data2 = list(W = W))
  expect_equal(unname(fitted(fe, newdata = nd)[, "Estimate"]),
               unname(frm_linpred(fe, newdata = nd)), tolerance = 1e-12)
  # rows that differ from the fitted ones are refused, as brms refuses
  # them without newdata2
  n3 <- d[1:3, ]
  expect_error(fitted(fit, newdata = n3), "newdata2",
               class = "frmtmb_error")
  expect_error(simulate(fit, newdata = n3), "newdata2",
               class = "frmtmb_error")
  expect_error(predict(fit, newdata = n3), "one row per row of the term",
               class = "frmtmb_error")
  expect_equal(unname(frm_linpred(fit, newdata = n3)),
               unname(frm_linpred(fit)[1:3]), tolerance = 1e-12)
})

test_that("after rows are dropped, newdata covers every row of W, as in
           brms", {
  # brms reads newdata against W from data2, so it takes nrow(W) rows,
  # the two the fit dropped among them, and refuses the kept rows alone
  s <- sar_data(k = 5)
  d <- s$d
  W <- s$W
  d$x[c(4, 17)] <- NA
  fit <- suppressMessages(frm(ylag ~ x + sar(W), data = d,
                              data2 = list(W = W)))
  keep <- setdiff(seq_len(s$n), c(4, 17))
  nd <- d
  nd$x <- ifelse(is.na(nd$x), 0, nd$x) + 1
  rho <- sar_rho_of(fit)
  b <- unname(coef(fit))
  # the mean over all 25 rows of W, at the fitted rho
  want <- as.vector(solve(diag(s$n) - rho * W, b[1L] + b[2L] * nd$x))
  expect_equal(unname(fitted(fit, newdata = nd)[, "Estimate"]), want,
               tolerance = 1e-10)
  expect_identical(dim(predict(fit, newdata = nd)), c(as.integer(s$n), 4L))
  expect_identical(dim(as.matrix(simulate(fit, newdata = nd, nsim = 2,
                                          seed = 1))),
                   c(as.integer(s$n), 2L))
  # a missing predictor gives NA, which the lag spreads to every row,
  # as in brms
  expect_true(all(is.na(fitted(fit, newdata = transform(nd, x = d$x + 1))[
    , "Estimate"])))
  # the kept rows alone are refused, as brms refuses them
  expect_error(fitted(fit, newdata = nd[keep, ]),
               "one row per row of the term's matrix: 25 rows",
               fixed = TRUE, class = "frmtmb_error")
  expect_error(simulate(fit, newdata = nd[keep, ]), "dropped 2 of those",
               class = "frmtmb_error")
  # the absent case: without newdata, the fitted rows, as in brms
  expect_length(fitted(fit)[, "Estimate"], length(keep))
})

test_that("sar() is refused where brms refuses it, and where W gives no
           log-determinant", {
  s <- sar_data()
  d <- s$d
  W <- s$W
  d$cnt <- stats::rpois(s$n, 3)
  d$w <- 1.5
  fe <- function(...) expect_error(..., class = "frmtmb_error")
  fe(frm(cnt ~ x + sar(W), family = poisson(), data = d,
         data2 = list(W = W)), "SAR terms are not implemented")
  fe(frm(bf(ylag ~ x + sar(W), sigma ~ x), data = d, data2 = list(W = W)),
     "SAR models are not implemented when predicting")
  fe(frm(bf(ylag ~ x + sar(W), nu ~ x), family = student(), data = d,
         data2 = list(W = W)), "constant nu")
  fe(frm(ylag | weights(w) ~ x + sar(W), data = d, data2 = list(W = W)),
     "weights[(][)] cannot be combined")
  fe(frm(ylag ~ x + sar(W) + fcor(V), data = d,
         data2 = list(W = W, V = diag(s$n))), "residual correlation terms")
  fe(frm(ylag ~ x + sar(W, type = "mixed"), data = d, data2 = list(W = W)),
     "type must be")
  fe(frm(ylag ~ x + sar(Wb), data = d, data2 = list(Wb = diag(3))),
     "must be equal to the number of observations")
  fe(frm(ylag ~ x + sar(Wd), data = d,
         data2 = list(Wd = as.data.frame(W))), "must be of class")
  fe(frm(ylag ~ x + sar(I), data = d, data2 = list(I = diag(s$n))),
     "needs a negative and a positive real eigenvalue")
  # the absent case: a row-standardized W, whose eigen() values carry a
  # rounding imaginary part, is not refused, and sar()'s map passes
  # core's check of whiten() against unwhiten() at the frame, dense or
  # sparse, lag or error
  expect_true(is.complex(eigen(W, only.values = TRUE)$values))
  expect_s3_class(frm(ylag ~ x + sar(W), data = d, data2 = list(W = W)),
                  "frmtmb_fit")
  Wm <- Matrix::Matrix(W, sparse = TRUE)
  expect_s3_class(frm(yerr ~ x + sar(Wm, type = "error"), data = d,
                      data2 = list(Wm = Wm)), "frmtmb_fit")
})

test_that("a W with complex eigenvalues takes log|1 - rho lambda| over
           them", {
  # a row-standardized nearest-neighbor graph on scattered points is
  # directed (i's nearest need not have i as its nearest), so its
  # eigenvalues come in complex pairs; and a directed cycle, whose
  # determinant |I - rho C| = 1 - rho^n is known in closed form
  set.seed(21)
  n <- 40
  xy <- cbind(stats::runif(n), stats::runif(n))
  D <- as.matrix(stats::dist(xy))
  diag(D) <- Inf
  K <- t(apply(D, 1, function(r) as.numeric(rank(r) <= 3)))
  W <- K / rowSums(K)
  ev <- eigen(W, only.values = TRUE)$values
  expect_gt(max(abs(Im(ev))), 0.01)
  d <- data.frame(x = stats::rnorm(n))
  A0 <- diag(n) - 0.4 * W
  d$ylag <- as.vector(solve(A0, 1 + 0.5 * d$x + stats::rnorm(n, 0, 0.7)))
  d$yerr <- 1 + 0.5 * d$x + as.vector(solve(A0, stats::rnorm(n, 0, 0.7)))
  for (ty in c("lag", "error")) {
    yv <- if (ty == "lag") d$ylag else d$yerr
    fit <- frm(stats::as.formula(paste0(if (ty == "lag") "ylag" else "yerr",
                                        " ~ x + sar(W, type = '", ty, "')")),
               data = d, data2 = list(W = W))
    expect_identical(fit$opt$convergence, 0L)
    rho <- sar_rho_of(fit)
    # the interval is read off the real eigenvalues, as spatialreg reads it
    evr <- Re(ev[abs(Im(ev)) <= 1e-8 * max(Mod(ev))])
    expect_gt(rho, 1 / min(evr))
    expect_lt(rho, 1 / max(evr))
    A <- diag(n) - rho * W
    eta <- frm_linpred(fit)
    m <- if (ty == "lag") as.vector(solve(A, eta)) else eta
    S <- sigma(fit)^2 * solve(crossprod(A))
    ll <- as.numeric(logLik(fit))
    expect_lt(abs(ll - dense_mvn(yv, m, S)) / abs(ll), 1e-10)
  }
  # on a cycle of 6, where rho^6 is not lost to rounding; the scale of
  # the sum is that of its terms, each log|1 - rho lambda|
  nc <- 6L
  Cc <- matrix(0, nc, nc)
  Cc[cbind(seq_len(nc), c(2:nc, 1))] <- 1
  aux <- frmtmb.spatial:::sar_build(list(M = quote(Cc), type = "lag"),
                                    seq_len(nc), nc, function(e, w) Cc)
  evc <- eigen(Cc, only.values = TRUE)$values
  for (rho in c(-0.7, 0.3, 0.95)) {
    scale <- sum(abs(log(Mod(1 - rho * evc))))
    expect_lt(abs(as.numeric(frmtmb.spatial:::sar_logdet(rho, aux)) -
                    log1p(-rho^nc)) / scale, 1e-12)
  }
  # spatialreg's interval, 1 / range of the REAL eigenvalues, where a
  # complex real part is more extreme than every real eigenvalue: a
  # directed 3-cycle (1, -0.5 +/- 0.87i) beside 0.2 times an edge
  # (+/- 0.2) gives (-5, 1), where the real parts would give (-2, 1)
  blk <- matrix(0, 5, 5)
  blk[cbind(1:3, c(2, 3, 1))] <- 1
  blk[4, 5] <- blk[5, 4] <- 0.2
  Wb <- kronecker(diag(4), blk)
  nb <- nrow(Wb)
  ab <- frmtmb.spatial:::sar_build(list(M = quote(Wb), type = "lag"),
                                   seq_len(nb), nb, function(e, w) Wb)
  expect_lt(abs(ab$lo - (-5)) / 5, 1e-12)
  expect_lt(abs(ab$hi - 1), 1e-12)
  evb <- eigen(Wb, only.values = TRUE)$values
  for (rho in c(ab$lo * (1 - 1e-6), -4, -1, 0.5, ab$hi * (1 - 1e-6))) {
    dt <- determinant(diag(nb) - rho * Wb)
    expect_identical(as.numeric(dt$sign), 1)
    scale <- sum(abs(log(Mod(1 - rho * evb))))
    expect_lt(abs(as.numeric(frmtmb.spatial:::sar_logdet(rho, ab)) -
                    as.numeric(dt$modulus)) / scale, 1e-10)
  }
})

test_that("mi() beside sar() integrates the missing values out", {
  s <- sar_data(seed = 6)
  d <- s$d
  W <- s$W
  miss <- c(5, 18, 31, 44)
  for (ty in c("lag", "error")) {
    dm <- d
    yn <- if (ty == "lag") "ylag" else "yerr"
    dm[[yn]][miss] <- NA
    fit <- frm(stats::as.formula(paste0(yn, " | mi() ~ x + sar(W, type = '",
                                        ty, "')")),
               data = dm, data2 = list(W = W))
    # no other density reads them, so they leave the fit, which takes the
    # margin of the observed rows: the dense normal whose covariance is
    # the observed block of sigma^2 (A'A)^-1
    expect_setequal(fit$frame$mi_map[[1L]]$unread, miss)
    expect_length(fit$estimates$miss, 0L)
    rho <- sar_rho_of(fit)
    A <- diag(s$n) - rho * W
    eta <- frm_linpred(fit)
    m <- if (ty == "lag") as.vector(solve(A, eta)) else eta
    S <- sigma(fit)^2 * solve(crossprod(A))
    ok <- -miss
    ref <- dense_mvn(dm[[yn]][ok], m[ok], S[ok, ok])
    ll <- as.numeric(logLik(fit))
    expect_lt(abs(ll - ref) / abs(ref), 1e-7)
  }
})

test_that("mi() beside sar() on student() integrates out exactly", {
  # the dense multivariate t, written here as dense_mvn() is
  dense_mvt <- function(y, m, S, nu) {
    R <- chol(S)
    z <- backsolve(R, y - m, transpose = TRUE)
    k <- length(y)
    lgamma((nu + k) / 2) - lgamma(nu / 2) - 0.5 * k * log(nu * pi) -
      sum(log(diag(R))) - 0.5 * (nu + k) * log1p(sum(z^2) / nu)
  }
  # nu held, every other parameter at its maximum: one t vector does not
  # pin nu, which runs off under ML
  held <- function(nu) {
    function(par, fn, gr, lower, upper, control) {
      inu <- which(names(par) == "betad")[2L]
      fx <- function(q) {
        p <- numeric(length(par))
        p[-inu] <- q
        p[inu] <- log(nu - 1)
        p
      }
      r <- stats::nlminb(par[-inu], function(q) fn(fx(q)),
                         function(q) gr(fx(q))[-inu])
      p <- par
      p[] <- fx(r$par)
      list(par = p, objective = fn(p), convergence = 0L, message = "held")
    }
  }
  s <- sar_data(seed = 6)
  W <- s$W
  n <- s$n
  set.seed(8)
  tsc <- sqrt(4 / stats::rchisq(1, 4))
  for (ty in c("lag", "error")) {
    yn <- if (ty == "lag") "ylag" else "yerr"
    for (m in c(3, 10, 20)) {
      dm <- s$d
      dm[[yn]] <- dm$x + (dm[[yn]] - dm$x) * tsc
      miss <- sort(sample(n, m))
      dm[[yn]][miss] <- NA
      ok <- -miss
      fo <- stats::as.formula(paste0(yn, " | mi() ~ x + sar(W, type = '",
                                     ty, "')"))
      for (nu in c(3, 10)) {
        # nu held off its maximum leaves its gradient, which frm() reports
        fit <- allow_warnings(
          frm(fo, family = student(), data = dm, data2 = list(W = W),
              control = frmtmb_control(optimizer = held(nu), restarts = 0,
                                       check_se = "ignore")),
          "Large maximum absolute gradient")
        dp <- frmtmb::eval_dpars(fit)[[1L]]
        expect_lt(abs(dp$nu[1] - nu) / nu, 1e-12)
        rho <- sar_rho_of(fit)
        A <- diag(n) - rho * W
        eta <- frm_linpred(fit)
        mu <- if (ty == "lag") as.vector(solve(A, eta)) else eta
        S <- dp$sigma[1]^2 * solve(crossprod(A))
        ref <- dense_mvt(dm[[yn]][ok], mu[ok], S[ok, ok], nu)
        expect_lt(abs(as.numeric(logLik(fit)) - ref) / abs(ref), 1e-9)
      }
    }
  }
})

test_that("mi() beside sar() on student() with a random effect is the
           observed rows' margin", {
  # With (1 | h) the joint t's Laplace error over the missing values is
  # not a constant, and the objective was 0.64 to 0.88 nats low, in
  # silence. The reference: the dense t margin of the observed rows, mean
  # (B (X beta + Z b))_o and scale sigma^2 [(A'A)^-1]_oo with B = A^-1
  # (lag) or I (error), b integrated by RTMB's Laplace approximation, as
  # frm() integrates it
  s <- sar_data(seed = 7)
  W <- s$W
  n <- s$n
  set.seed(7)
  d <- s$d
  d$h <- factor(rep(1:7, length.out = n))
  u <- stats::rnorm(7)[d$h]
  tsc <- sqrt(4 / stats::rchisq(1, 4))
  d$ylag <- d$ylag + as.vector(solve(diag(n) - 0.5 * W, u))
  d$yerr <- d$yerr + u
  for (yn in c("ylag", "yerr")) {
    d[[yn]] <- d$x + (d[[yn]] - d$x) * tsc
  }
  miss <- sort(sample(n, 12))
  ok <- !(seq_len(n) %in% miss)
  X <- cbind(1, d$x)
  Z <- stats::model.matrix(~ 0 + h, d)
  ref <- function(p, rho, y, lag) {
    A <- diag(n) - rho * W
    B <- if (lag) solve(A) else diag(n)
    Bo <- B[ok, , drop = FALSE]
    So <- solve(crossprod(A))[ok, ok]
    Soi <- solve(So)
    ldS <- as.numeric(determinant(So)$modulus)
    yo <- y[ok]
    k <- sum(ok)
    f <- function(q) {
      sig <- exp(q$lsig)
      nu <- 1 + exp(q$lnu)
      r <- yo - as.vector(Bo %*% (X %*% q$beta + Z %*% q$b))
      Q <- sum(r * as.vector(Soi %*% r)) / sig^2
      -(lgamma((nu + k) / 2) - lgamma(nu / 2) - 0.5 * k * log(nu * pi) -
          0.5 * (ldS + 2 * k * log(sig)) - 0.5 * (nu + k) * log1p(Q / nu) +
          sum(RTMB::dnorm(q$b, 0, exp(q$lsd), log = TRUE)))
    }
    q0 <- list(beta = p[1:2], lsig = p[[3]], lnu = p[[4]], lsd = p[[5]],
               b = numeric(ncol(Z)))
    obj <- RTMB::MakeADFun(f, q0, random = "b", silent = TRUE)
    obj$fn(p[1:5])
  }
  for (ty in c("lag", "error")) {
    yn <- if (ty == "lag") "ylag" else "yerr"
    dm <- d
    dm[[yn]][miss] <- NA
    fo <- stats::as.formula(paste0(yn, " | mi() ~ x + (1 | h) + sar(W, ",
                                   "type = '", ty, "')"))
    fit <- frm(fo, family = student(), data = dm, data2 = list(W = W))
    ac <- fit$frame[["autocor"]][[1L]]
    iac <- which(names(fit$opt$par) == "thetaac")
    inu <- which(names(fit$opt$par) == "betad")[2L]
    # nu at 3, 6 and 21, where the missing values' Laplace error is large
    for (k in 0:2) {
      p <- fit$opt$par + 0.05 * k * seq_along(fit$opt$par) /
        length(fit$opt$par)
      p[inu] <- log(c(2, 5, 20)[k + 1L])
      rho <- unname(frmtmb:::autocor_natural(p[iac], ac))
      a <- fit$obj$fn(p)
      b <- ref(unname(p[-iac]), rho, dm[[yn]], ty == "lag")
      expect_lt(abs(a - b) / abs(b), 1e-10)
    }
  }
})

test_that("a margin slot right only for a symmetric W is refused", {
  # writing W_mm + W_mm' as 2 W_mm is right for a symmetric W only; on a
  # row-standardized W it fitted 0.011 nats off when the slot was checked
  # at two columns. The check now covers every entry of G and v
  frmtmb::frmtmb_local_registries()
  sp <- asNamespace("frmtmb.spatial")
  W <- sar_lattice(7)
  W <- W / rowSums(W)
  n <- nrow(W)
  set.seed(21)
  d <- data.frame(x = stats::rnorm(n))
  d$y <- as.vector(solve(diag(n) - 0.6 * W, 1 + 0.5 * d$x +
                           stats::rnorm(n)))
  d$y[c(1, 2, 8, 9, 17, 24, 25, 49)] <- NA
  sym_only <- function(rows, aux) {
    Wa <- aux[["W"]]
    m <- length(rows)
    Wm <- Wa[, rows, drop = FALSE]
    I <- as.vector(diag(m))
    S1 <- as.vector(2 * as.matrix(Wa[rows, rows, drop = FALSE]))
    S2 <- as.vector(as.matrix(Matrix::crossprod(Wm)))
    WmT <- Matrix::t(Wm)
    function(u, sigma, theta) {
      rho <- sp$sar_rho(theta, aux)
      G <- RTMB::matrix((I - rho * S1 + rho^2 * S2) / sigma^2, m, m)
      list(G = G, v = (u[rows] - rho * as.vector(WmT %*% u)) / sigma)
    }
  }
  reg <- function(margin) {
    frmtmb_register_autocor(
      "sar", args = c("M", "type"), parse = sp$sar_parse,
      build = sp$sar_build, whiten = sp$sar_whiten,
      unwhiten = sp$sar_unwhiten, jacobian = sp$sar_jacobian,
      margin = margin, npar = 1L, start = sp$sar_start,
      natural = sp$sar_natural, sigma_varies = FALSE, bounds = sp$sar_bounds,
      usage = "sar(M, type = \"lag\")", compat_note = sp$sar_compat_note,
      replace = TRUE, package = "frmtmb.spatial")
  }
  reg(sym_only)
  expect_error(frm(y | mi() ~ x + sar(W, type = "error"), data = d,
                   data2 = list(W = W)),
               "margin() slot is wrong", fixed = TRUE)
  # the absent case: frmtmb.spatial's own slot is accepted
  reg(sp$sar_margin)
  expect_s3_class(frm(y | mi() ~ x + sar(W, type = "error"), data = d,
                      data2 = list(W = W)), "frmtmb_fit")
})

test_that("rho's interval is the raw Wald interval held inside its range", {
  # The raw-scale delta-method interval's upper end passed 1, where
  # |I - rho W| changes sign: 13 of 20 seeds of this design on frmtmb
  # 0.82.0, 1.0398 on seed 3. Its ends are now held inside (lo, hi); the
  # Wald interval on the logit of (lo, hi) stayed inside too, but covered
  # 0.665 at rho = 0.9 on this lattice against the raw one's 0.935
  s <- sar_data(k = 5, rho = 0.9, seed = 3)
  z <- stats::qnorm(0.975)
  for (seed in c(3, 1)) {
    set.seed(seed)
    d <- data.frame(x = stats::rnorm(s$n))
    d$y <- as.vector(solve(diag(s$n) - 0.9 * s$W, 1 + 0.5 * d$x +
                             stats::rnorm(s$n)))
    fit <- frm(y ~ x + sar(W), data = d, data2 = list(W = s$W))
    ac <- fit$frame[["autocor"]][[1L]]
    lo <- ac$aux$lo
    hi <- ac$aux$hi
    V <- frmtmb:::sdr_of(fit)$cov.fixed
    i <- which(rownames(V) == "thetaac")
    th <- fit$estimates$thetaac[ac$theta_idx]
    p <- stats::plogis(th)
    rho <- lo + (hi - lo) * p
    # the delta method on rho, with its ends held inside (lo, hi)
    se <- (hi - lo) * p * (1 - p) * sqrt(V[i, i])
    raw <- rho + c(-1, 1) * z * se
    want <- pmin(pmax(raw, lo), hi)
    cv <- confint_varcorr(fit)
    expect_identical(cv$type, "clamped")
    expect_lt(max(abs(c(cv$lwr, cv$upr) - want) / (hi - lo)), 1e-8)
    cp <- summary(fit)$cor_pars
    expect_lt(max(abs(unlist(cp[1, 3:4]) - want) / (hi - lo)), 1e-8)
    expect_lt(abs(cp[1, "Est.Error"] / se - 1), 1e-8)
    if (seed == 3) {
      # past the end, held at it
      expect_gt(raw[2L], hi)
      expect_identical(cv$upr, hi)
    } else {
      # the absent case: inside, the raw interval as it was
      expect_lt(raw[2L], hi)
      expect_gt(raw[1L], lo)
    }
  }
})

test_that("a sar() model warns at an end of rho only when its likelihood
           has no maximum there", {
  # the complete graph: eigenvalues 1 and -1 / 8, 8 times, so
  # I - rho W keeps only the constant direction at rho = -8. The lag
  # innovations A y - X b can vanish there when X spans the constant;
  # the error innovations A (y - X b) when a column of X sums to other
  # than 0
  set.seed(4)
  K <- (matrix(1, 9, 9) - diag(9)) / 8
  dk0 <- data.frame(x = stats::rnorm(9), y = stats::rnorm(9))
  dk0$xc <- dk0$x - mean(dk0$x)
  msg <- "has no maximum there"
  others <- c(msg, "Standard errors are not available",
              "did not report convergence", "Large maximum absolute gradient",
              "stopped short")
  for (k in 0:19) {
    dk <- dk0
    dk$y <- dk0$y * (1 + 2e-15 * k)
    fk <- allow_warnings(
      frm(y ~ x + sar(K), data = dk, data2 = list(K = K)),
      others, require = msg)
    expect_s3_class(fk, "frmtmb_fit")
    allow_warnings(
      frm(y ~ 0 + x + sar(K, type = "error"), data = dk,
          data2 = list(K = K)),
      others, require = msg)
    # the absent cases: a lag mean without the constant, and an error
    # mean whose column sums to 0, keep a maximum inside the interval
    fl <- expect_no_warning(frm(y ~ 0 + x + sar(K), data = dk,
                                data2 = list(K = K)))
    expect_identical(fl$cert$level, "certified", info = paste(k))
    expect_no_warning(frm(y ~ 0 + xc + sar(K, type = "error"), data = dk,
                          data2 = list(K = K)))
  }
  # a lattice W does not warn
  s <- sar_data(k = 4)
  expect_no_warning(frm(ylag ~ x + sar(W), data = s$d,
                        data2 = list(W = s$W)))
})

test_that("sar() works with a random effect beside it", {
  s <- sar_data(seed = 8)
  d <- s$d
  W <- s$W
  d$g <- factor(rep(seq_len(7), length.out = s$n))
  d$ylag <- d$ylag + rnorm(7, 0, 1.5)[d$g]
  fit <- frm(ylag ~ x + (1 | g) + sar(W), data = d, data2 = list(W = W))
  A <- diag(s$n) - sar_rho_of(fit) * W
  tau <- VarCorr(fit)$g$sd[1, "Estimate"]
  Z <- stats::model.matrix(~ 0 + g, d)
  # y = A^-1 (X b + Z u + e): the marginal of the lag model
  Ai <- solve(A)
  S <- Ai %*% (sigma(fit)^2 * diag(s$n) + tau^2 * tcrossprod(Z)) %*% t(Ai)
  m <- as.vector(Ai %*% frm_linpred(fit, re_formula = NA))
  expect_equal(as.numeric(logLik(fit)), dense_mvn(d$ylag, m, S),
               tolerance = 1e-8)
})

test_that("frm_compat() describes sar()", {
  expect_identical(frm_compat("sar()", "gaussian")$status, "works")
  expect_identical(frm_compat("sar()", "poisson")$status, "refused")
  expect_identical(frm_compat("sar()", "rescor")$status, "refused")
  expect_identical(frm_compat("sar()", "fitted")$status, "conditional")
})

# brms 2.23.0's Stan program at frmtmb's estimates (helper-brms.R,
# brms_lp_check()). brms's normal_lagsar_lpdf and normal_errorsar_lpdf
# leave out -N/2 log(2 pi), and student_t_lagsar_lpdf leaves out
# -N/2 log(pi), so those are the constants. brms passes eigen()'s values
# to Stan as they come, and a row-standardized W gives them a rounding
# imaginary part that rstan does not take, so the rows use the
# symmetric normalization D^-1/2 A D^-1/2, whose eigenvalues are real.
test_that("brms row: sar() log density equals brms's Stan program", {
  skip_unless_brms_fit()
  s <- sar_data()
  dg <- 1 / sqrt(rowSums(s$A))
  Ws <- s$A * outer(dg, dg)
  d <- s$d
  n <- s$n
  fl <- frm(ylag ~ x + sar(Ws), data = d, data2 = list(Ws = Ws))
  brms_lp_check(brms::bf(ylag ~ x + sar(Ws)), gaussian(), d, fl,
                const = 0.5 * n * log(2 * pi), data2 = list(Ws = Ws))
  fe <- frm(yerr ~ x + sar(Ws, type = "error"), data = d,
            data2 = list(Ws = Ws))
  brms_lp_check(brms::bf(yerr ~ x + sar(Ws, type = "error")), gaussian(),
                d, fe, const = 0.5 * n * log(2 * pi),
                data2 = list(Ws = Ws))
})

# brms's Stan program under student() at hand-set parameters, nu = 5:
# one response is one multivariate-t draw, so nu runs off at the
# estimates, and the density there is close to the gaussian one
sar_brms_lp_at <- function(bform, fit, data, data2, pn, nu) {
  fam <- brms::student()
  prior <- brms_flat_prior(bform, data = data, family = fam, data2 = data2)
  code <- brms::make_stancode(bform, data = data, family = fam,
                              prior = prior, data2 = data2)
  sdat <- brms_standata(bform, data = data, family = fam, prior = prior,
                        data2 = data2)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code), data = sdat,
                                         chains = 0))
  b0 <- 0.8
  b1 <- 0.4
  sg <- 0.9
  rho <- 0.35
  pars <- list(b = array(b1, 1), Intercept = b0 + b1 * mean(data$x),
               sigma = sg, nu = nu)
  pars[[pn]] <- rho
  lp <- rstan::log_prob(sf, rstan::unconstrain_pars(sf, pars),
                        adjust_transform = FALSE, gradient = FALSE)
  p <- fit$obj$env$last.par.best
  p[names(p) == "beta"] <- c(b0, b1)
  bd <- which(names(p) == "betad")
  p[bd[1L]] <- log(sg)
  p[bd[2L]] <- log(nu - 1)
  aux <- fit$frame[["autocor"]][[1L]][["aux"]]
  p[names(p) == "thetaac"] <- stats::qlogis((rho - aux$lo) /
                                              (aux$hi - aux$lo))
  c(brms = lp, frmtmb = -fit$obj$fn(p))
}

test_that("brms row: sar() under student() equals brms's Stan program at
           nu = 5", {
  skip_unless_brms_fit()
  s <- sar_data()
  dg <- 1 / sqrt(rowSums(s$A))
  Ws <- s$A * outer(dg, dg)
  d <- s$d
  # student_t_lagsar_lpdf and student_t_errorsar_lpdf leave out
  # -N/2 log(pi)
  cst <- 0.5 * s$n * log(pi)
  for (type in c("lag", "error")) {
    y <- if (type == "lag") "ylag" else "yerr"
    fo <- paste0(y, " ~ x + sar(Ws, type = '", type, "')")
    ft <- frm(stats::as.formula(fo), family = student(), data = d,
              data2 = list(Ws = Ws))
    v <- sar_brms_lp_at(brms::bf(stats::as.formula(fo)), ft, d,
                        list(Ws = Ws), paste0(type, "sar"), 5)
    expect_lt(abs(v[["brms"]] - v[["frmtmb"]] - cst) / abs(v[["frmtmb"]]),
              1e-10)
  }
})

test_that("brms row: fitted() on the fitted rows with new x is brms's
           posterior_epred()", {
  skip_unless_brms_fit()
  # brms's draws held at frmtmb's estimates (Stan's Fixed_param), so a
  # difference is a difference in the method. The lag SAR only: brms
  # 2.23.0's posterior_epred() fails on every error SAR fit
  s <- sar_data()
  dg <- 1 / sqrt(rowSums(s$A))
  Ws <- s$A * outer(dg, dg)
  d <- s$d
  fit <- frm(ylag ~ x + sar(Ws), data = d, data2 = list(Ws = Ws))
  b <- unname(coef(fit))
  pars <- list(b = array(b[2L], 1), Intercept = b[1L] + b[2L] * mean(d$x),
               sigma = sigma(fit), lagsar = sar_rho_of(fit))
  bform <- brms::bf(ylag ~ x + sar(Ws))
  fam <- stats::gaussian()
  prior <- brms_flat_prior(bform, data = d, family = fam,
                           data2 = list(Ws = Ws))
  code <- brms::make_stancode(bform, data = d, family = fam, prior = prior,
                              data2 = list(Ws = Ws))
  sdat <- brms_standata(bform, data = d, family = fam, prior = prior,
                        data2 = list(Ws = Ws))
  bfit <- suppressMessages(brms::brm(bform, data = d, family = fam,
                                     prior = prior, data2 = list(Ws = Ws),
                                     empty = TRUE))
  bfit$fit <- suppressMessages(rstan::sampling(
    brms_stan_model(code), data = sdat, chains = 1, iter = 2, warmup = 0,
    algorithm = "Fixed_param", init = list(pars), refresh = 0, seed = 1))
  bfit <- brms::rename_pars(bfit)
  nd <- d
  nd$x <- nd$x + 1
  be <- brms::posterior_epred(bfit, newdata = nd)[1L, ]
  fe <- unname(fitted(fit, newdata = nd)[, "Estimate"])
  expect_lt(max(abs(be - fe)) / max(abs(fe)), 1e-10)
  # and brms refuses rows that differ, as frmtmb does
  expect_error(brms::posterior_epred(bfit, newdata = nd[1:5, ]))
  # after the fit drops rows: brms takes newdata over every row of W and
  # refuses the kept rows alone, and so does frmtmb
  dd <- d
  dd$x[c(5, 20)] <- NA
  keep <- setdiff(seq_len(s$n), c(5, 20))
  fd <- suppressMessages(frm(ylag ~ x + sar(Ws), data = dd,
                             data2 = list(Ws = Ws)))
  b <- unname(coef(fd))
  pd <- list(b = array(b[2L], 1),
             Intercept = b[1L] + b[2L] * mean(dd$x[keep]),
             sigma = sigma(fd), lagsar = sar_rho_of(fd))
  # brms says so each time it drops the two rows
  na_note <- "Rows containing NAs were excluded from the model"
  prior <- allow_warnings(brms_flat_prior(bform, data = dd, family = fam,
                                          data2 = list(Ws = Ws)), na_note)
  code <- allow_warnings(brms::make_stancode(bform, data = dd,
                                             family = fam, prior = prior,
                                             data2 = list(Ws = Ws)),
                         na_note)
  sdat <- allow_warnings(brms_standata(bform, data = dd, family = fam,
                                       prior = prior,
                                       data2 = list(Ws = Ws)), na_note)
  bd <- allow_warnings(suppressMessages(
    brms::brm(bform, data = dd, family = fam, prior = prior,
              data2 = list(Ws = Ws), empty = TRUE)), na_note)
  bd$fit <- suppressMessages(rstan::sampling(
    brms_stan_model(code), data = sdat, chains = 1, iter = 2, warmup = 0,
    algorithm = "Fixed_param", init = list(pd), refresh = 0, seed = 1))
  bd <- brms::rename_pars(bd)
  nf <- dd
  nf$x <- ifelse(is.na(nf$x), 0, nf$x) + 1
  be <- brms::posterior_epred(bd, newdata = nf)[1L, ]
  fe <- unname(fitted(fd, newdata = nf)[, "Estimate"])
  expect_length(be, s$n)
  expect_lt(max(abs(be - fe)) / max(abs(fe)), 1e-10)
  expect_error(brms::posterior_epred(bd, newdata = nf[keep, ]),
               "must be equal to the number of observations")
  expect_error(fitted(fd, newdata = nf[keep, ]), "one row per row",
               class = "frmtmb_error")
})

test_that("one sar() parameter has one prior slot, under its brms class", {
  # default_prior() listed lagsar
  # and its internal parameter, and a prior on each was applied
  s <- sar_data(k = 5)
  dd <- s$d
  d2 <- list(W = s$W)
  dp <- default_prior(ylag ~ x + sar(W), data = dd, data2 = d2)
  expect_true("lagsar" %in% dp$class)
  expect_false(any(dp$class == "thetacov"))
  for (type in c("lag", "error")) {
    fo <- stats::as.formula(paste0("y", if (type == "lag") "lag" else
                                   "err", " ~ x + sar(W, type = '", type,
                                   "')"))
    e <- tryCatch(validate_prior(set_prior("normal(0, 0.5)",
                                           class = "thetacov",
                                           coef = "thetaac_1"),
                                 fo, data = dd, data2 = d2),
                  error = identity)
    expect_s3_class(e, "frmtmb_error")
    expect_match(conditionMessage(e), paste0("internal parameter of ",
                                             type, "sar"), fixed = TRUE)
    expect_match(conditionMessage(e), paste0("class = \"", type, "sar\""),
                 fixed = TRUE)
  }
  # the guard absent: the class itself takes a prior
  vp <- validate_prior(set_prior("normal(0.3, 0.2)", class = "lagsar"),
                       ylag ~ x + sar(W), data = dd, data2 = d2)
  expect_true("normal(0.3, 0.2)" %in% vp$prior[vp$class == "lagsar"])
  # and by the same rule as core's ar(), which lists no internal row
  # either
  da <- data.frame(t = 1:30, y = stats::rnorm(30))
  dpa <- default_prior(y ~ ar(time = t), data = da)
  expect_false(any(dpa$class == "thetacov"))
  # the table, lagsar's lb and ub at the ends of its interval, passes
  # back as prior = (through 0.75.0 frm() refused its own lb)
  fl <- frm(ylag ~ x + sar(W), data = dd, data2 = d2)
  fp <- frm(ylag ~ x + sar(W), data = dd, data2 = d2, prior = dp)
  expect_equal(as.numeric(logLik(fp)), as.numeric(logLik(fl)))
})

test_that("class = 'lagsar' on an error SAR names the model's errorsar", {
  s <- sar_data(k = 5)
  e <- tryCatch(validate_prior(set_prior("normal(0, 0.5)", class = "lagsar"),
                               yerr ~ x + sar(W, type = "error"),
                               data = s$d, data2 = list(W = s$W)),
                error = identity)
  expect_s3_class(e, "frmtmb_error")
  expect_match(conditionMessage(e), paste0("Its residual correlation ",
                                           "terms take class = \"errorsar\""),
               fixed = TRUE)
  # the guard absent: a model with no residual term says nothing of one
  e2 <- tryCatch(validate_prior(set_prior("normal(0, 0.5)", class = "lagsar"),
                                yerr ~ x, data = s$d), error = identity)
  expect_s3_class(e2, "frmtmb_error")
  expect_no_match(conditionMessage(e2), "residual correlation terms take",
                  fixed = TRUE)
})

test_that("frmtmb_covstruct_info() says sar() is a residual term", {
  # with frmtmb.spatial loaded
  e <- tryCatch(frmtmb_covstruct_info("sar"), error = identity)
  expect_s3_class(e, "frmtmb_error")
  expect_false(inherits(e, "frmtmb_extension_missing"))
  expect_match(conditionMessage(e), "'sar' is a residual correlation term",
               fixed = TRUE)
  # the guard absent: car(), a structure of this package, answers
  expect_true(frmtmb_covstruct_info("car")$field)
})

# The pointwise log-density, brms's leave-one-out conditional of each
# row given the others (frmtmb::autocor_row_loglik(), which
# frmtmb.sample's log_lik() reads per draw), at parameters set by hand:
# a model assembled for sampling, read as frmtmb.sample reads one draw.
sar_at <- function(fo, family, d, d2, b, sg, rho, nu = NULL) {
  fit <- frm(fo, family = family, data = d, data2 = d2,
             dry_run = "objective")
  class(fit) <- setdiff(class(fit), "frmtmb_unfitted")
  aux <- fit$frame[["autocor"]][[1L]][["aux"]]
  fit$estimates$beta[] <- b
  fit$estimates$betad[] <- c(log(sg), if (!is.null(nu)) log(nu - 1))
  fit$estimates$thetaac[] <- stats::qlogis((rho - aux$lo) /
                                             (aux$hi - aux$lo))
  fit
}

sar_dense_cond <- function(y, m, S, nu = NULL) {
  n <- length(y)
  vapply(seq_len(n), function(i) {
    o <- seq_len(n)[-i]
    A <- solve(S[o, o])
    r <- y[o] - m[o]
    cm <- m[i] + as.numeric(S[i, o] %*% A %*% r)
    cv <- S[i, i] - as.numeric(S[i, o] %*% A %*% S[o, i])
    if (is.null(nu)) return(stats::dnorm(y[i], cm, sqrt(cv), log = TRUE))
    df <- nu + n - 1
    sc <- sqrt((nu + as.numeric(t(r) %*% A %*% r)) / df * cv)
    stats::dt((y[i] - cm) / sc, df, log = TRUE) - log(sc)
  }, 0)
}

test_that("the pointwise log-density of sar() is the dense conditional,
           both types, gaussian and student", {
  s <- sar_data(k = 5)
  d <- s$d
  W <- s$W
  n <- s$n
  for (type in c("lag", "error")) {
    for (nu in list(NULL, 4)) {
      y <- if (type == "lag") "ylag" else "yerr"
      fo <- stats::as.formula(paste0(y, " ~ x + sar(W, type = '", type,
                                     "')"))
      fam <- if (is.null(nu)) gaussian() else student()
      fit <- sar_at(fo, fam, d, list(W = W), c(0.8, 0.4), 0.9, 0.35, nu)
      ll <- frmtmb::autocor_row_loglik(fit, frmtmb::eval_dpars(fit), y)
      A <- diag(n) - 0.35 * W
      eta <- 0.8 + 0.4 * d$x
      m <- if (type == "lag") as.vector(solve(A, eta)) else eta
      ref <- sar_dense_cond(d[[y]], m, 0.81 * solve(crossprod(A)), nu)
      expect_lt(max(abs(ll - ref)), 1e-10 * max(abs(ref)))
      # the row sum is not the log-likelihood: each row conditions on
      # the others
      expect_gt(abs(sum(ll) + fit$obj$fn(unlist(fit$estimates[c(
        "beta", "betad", "thetaac")]))), 1e-3 * abs(sum(ll)))
    }
  }
})

test_that("brms row: the pointwise log-density of sar() is brms's
           log_lik()", {
  skip_unless_brms_fit()
  s <- sar_data(k = 5)
  dg <- 1 / sqrt(rowSums(s$A))
  Ws <- s$A * outer(dg, dg)
  d <- s$d
  rho <- c(0.35, -0.4, 0.6)
  sg <- c(0.9, 1.3, 0.7)
  b <- list(c(0.8, 0.4), c(1.1, 0.2), c(0.5, 0.7))
  for (type in c("lag", "error")) {
    for (fam in c("gaussian", "student")) {
      y <- if (type == "lag") "ylag" else "yerr"
      fo <- stats::as.formula(paste0(y, " ~ x + sar(Ws, type = '", type,
                                     "')"))
      nus <- if (fam == "student") c(5, 12, 3.5)
      ours <- t(vapply(1:3, function(k) {
        fit <- sar_at(fo, get(fam)(), d, list(Ws = Ws), b[[k]], sg[k],
                      rho[k], nus[k])
        frmtmb::autocor_row_loglik(fit, frmtmb::eval_dpars(fit), y)
      }, numeric(s$n)))
      bform <- brms::bf(fo)
      bfam <- brms::brmsfamily(fam)
      prior <- brms_flat_prior(bform, data = d, family = bfam,
                               data2 = list(Ws = Ws))
      code <- brms::make_stancode(bform, data = d, family = bfam,
                                  prior = prior, data2 = list(Ws = Ws))
      sdat <- brms_standata(bform, data = d, family = bfam, prior = prior,
                            data2 = list(Ws = Ws))
      bfit <- suppressMessages(brms::brm(bform, data = d, family = bfam,
                                         prior = prior,
                                         data2 = list(Ws = Ws),
                                         empty = TRUE))
      inits <- lapply(1:3, function(k) {
        p <- list(b = array(b[[k]][2L], 1),
                  Intercept = b[[k]][1L] + b[[k]][2L] * mean(d$x),
                  sigma = sg[k])
        p[[paste0(type, "sar")]] <- rho[k]
        if (fam == "student") p$nu <- nus[k]
        p
      })
      # one Fixed_param chain per parameter vector
      bfit$fit <- suppressMessages(rstan::sampling(
        brms_stan_model(code), data = sdat, chains = 3, iter = 1,
        warmup = 0, algorithm = "Fixed_param", init = inits, refresh = 0,
        seed = 1))
      llb <- brms::log_lik(brms::rename_pars(bfit))
      expect_equal(dim(llb), dim(ours))
      expect_lt(max(abs(ours - llb)), 1e-10 * max(abs(llb)))
    }
  }
})

test_that("sar() reads its precision off its sparse jacobian slot, not the
           dense fallback", {
  # the values of the slot and of the fallback agree to 7e-15, so only
  # the route tells them apart: the slot gives a sparse matrix, and a
  # sar() above core's dense-route threshold raises no warning where the
  # same map without the slot warns that it inverts a dense matrix. The
  # threshold is core's option, set low so that a small lattice is above
  # it, and the lattice is built from it, so a change to it cannot turn
  # this into a case below it
  old <- options(frmtmb.autocor_dense_max = 60L)
  on.exit(options(old), add = TRUE)
  lim <- getOption("frmtmb.autocor_dense_max")
  s <- sar_data(k = ceiling(sqrt(lim + 1)))
  expect_gt(s$n, lim)
  aux <- sar_build(list(M = quote(W), type = "lag"), seq_len(s$n), s$n,
                   function(expr, what) s$W)
  expect_s4_class(sar_jacobian(0.9, 0.3, aux), "sparseMatrix")
  fit <- sar_at(ylag ~ x + sar(W), gaussian(), s$d, list(W = s$W),
                c(1, 0.5), 0.7, 0.4)
  expect_no_warning(frmtmb::autocor_row_loglik(
    fit, frmtmb::eval_dpars(fit), "ylag"))
  frmtmb::frmtmb_local_registries()
  frmtmb::frmtmb_register_autocor(
    "sarnoslot", args = c("M", "type"), parse = sar_parse,
    build = sar_build, whiten = sar_whiten, unwhiten = sar_unwhiten,
    npar = 1L, start = sar_start, natural = sar_natural,
    sigma_varies = FALSE, bounds = sar_bounds)
  f0 <- sar_at(ylag ~ x + sarnoslot(W), gaussian(), s$d, list(W = s$W),
               c(1, 0.5), 0.7, 0.4)
  w <- tryCatch(frmtmb::autocor_row_loglik(f0, frmtmb::eval_dpars(f0),
                                           "ylag"),
                warning = identity)
  expect_s3_class(w, "frmtmb_autocor_dense_fallback")
})

test_that("a bound typed at a computed end of the interval is that end", {
  # a ring of 20 with chords,
  # row-standardized, has its largest eigenvalue at 1, and 1 / it
  # computes to 0.999999999999998 or to 1 by how LAPACK rounds; ub = 1
  # was refused on the first, as "outside ... (-1.72756, 1)"
  n <- 20
  A <- matrix(0, n, n)
  for (i in 1:n) {
    j <- i %% n + 1
    A[i, j] <- A[j, i] <- 1
    j <- (i + 1) %% n + 1
    A[i, j] <- A[j, i] <- 1
  }
  A[1, 10] <- A[10, 1] <- 1
  W <- A / rowSums(A)
  set.seed(3)
  d <- data.frame(x = stats::rnorm(n))
  d$y <- as.vector(solve(diag(n) - 0.4 * W, 1 + 0.5 * d$x +
                           stats::rnorm(n, 0, 0.7)))
  d2 <- list(W = W)
  for (type in c("lag", "error")) {
    fo <- stats::as.formula(paste0("y ~ x + sar(W, type = '", type, "')"))
    cl <- paste0(type, "sar")
    f0 <- frm(fo, data = d, data2 = d2)
    dp <- default_prior(fo, data = d, data2 = d2)
    hi <- dp$ub[dp$class == cl]
    # the end the table lists is the computed one: 1 within its ulps
    expect_lt(abs(hi - 1), 64 * .Machine$double.eps)
    p1 <- set_prior("", class = cl, ub = 1)
    vp <- validate_prior(p1, fo, data = d, data2 = d2)
    expect_true(cl %in% vp$class)
    f1 <- frm(fo, data = d, data2 = d2, prior = p1)
    expect_equal(as.numeric(logLik(f1)), as.numeric(logLik(f0)))
    # the guard absent: past the end by more than the ulps an end
    # carries, the bound is refused, and the message prints the end
    e <- tryCatch(frm(fo, data = d, data2 = d2,
                      prior = set_prior("", class = cl, ub = 1 + 1e-9)),
                  error = identity)
    expect_s3_class(e, "frmtmb_error")
    expect_match(conditionMessage(e), "is outside the interval of sar(W",
                 fixed = TRUE)
    expect_match(conditionMessage(e), format(hi, digits = 15), fixed = TRUE)
  }
})

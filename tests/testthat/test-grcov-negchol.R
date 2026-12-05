# gr(cov = A) with correlated coefficients when chol(A) has negative
# entries. brms before 2.24.0 skipped every Cholesky entry below 1e-10,
# negative ones included, when it built the effects of such a term
# (brms #1939), so it fitted A+ = L+ L+' instead of A. frmtmb builds the
# block as the Kronecker product of A and the term's covariance. These
# check its likelihood against a dense gaussian one written out here,
# and against brms 2.24.0's log_prob (gated).

negchol_A <- function(k = 12, seed = 1939) {
  set.seed(seed)
  lv <- sprintf("L%02d", seq_len(k))
  W <- matrix(stats::rnorm(2 * k * k), 2 * k, k)
  A <- stats::cov2cor(crossprod(W) / (2 * k) + diag(0.3, k))
  dimnames(A) <- list(lv, lv)
  A
}

# brms 2.23.0's matrix: the Cholesky factor without its negative entries
negchol_dropped <- function(A) {
  L <- t(chol(A))
  L[L <= 1e-10] <- 0
  B <- L %*% t(L)
  dimnames(B) <- dimnames(A)
  B
}

negchol_data <- function(A, n = 240, seed = 2) {
  set.seed(seed)
  lv <- rownames(A)
  k <- length(lv)
  d <- data.frame(g = factor(sample(lv, n, TRUE), levels = lv),
                  x = stats::rnorm(n))
  S <- matrix(c(0.64, 0.2, 0.2, 0.25), 2)
  u <- t(chol(A)) %*% matrix(stats::rnorm(2 * k), k, 2) %*% chol(S)
  gi <- as.integer(d$g)
  d$y1 <- 1 + 0.4 * d$x + u[gi, 1] + u[gi, 2] * d$x +
    stats::rnorm(n, 0, 0.6)
  d$y2 <- -0.5 + u[gi, 2] + stats::rnorm(n, 0, 0.5)
  d
}

# log density of y under N(m, V), through a Cholesky factor
negchol_ldmvn <- function(y, m, V) {
  R <- chol(V)
  z <- backsolve(R, y - m, transpose = TRUE)
  -0.5 * sum(z^2) - sum(log(diag(R))) - 0.5 * length(y) * log(2 * pi)
}

negchol_cov <- function(fit, grp) {
  vc <- VarCorr(fit)[[grp]]$cov
  vc[, "Estimate", ]
}

test_that("the construction has negative Cholesky entries to drop", {
  A <- negchol_A()
  L <- t(chol(A))
  expect_gt(sum(L < -1e-10), 10)
  # and dropping them changes the matrix: the case brms 2.23.0 got wrong
  B <- negchol_dropped(A)
  expect_gt(max(abs(B - A)), 0.1)
})

test_that("random slopes over gr(cov = A) are the dense gaussian model", {
  A <- negchol_A()
  d <- negchol_data(A)
  fit <- frm(bf(y1 ~ x + (1 + x | gr(g, cov = A))), data = d,
             data2 = list(A = A))
  ll <- as.numeric(logLik(fit))
  b <- fixef(fit)[, "Estimate"]
  S <- negchol_cov(fit, "g")
  sig <- VarCorr(fit)$residual__$sd[1, "Estimate"]
  Z <- cbind(1, d$x)
  gi <- as.integer(d$g)
  dense <- function(Am) {
    V <- Am[gi, gi] * (Z %*% S %*% t(Z)) + diag(sig^2, nrow(d))
    negchol_ldmvn(d$y1, drop(cbind(1, d$x) %*% b), V)
  }
  expect_lt(abs(dense(A) - ll) / abs(ll), 1e-8)
  # the same check sees brms 2.23.0's matrix as another model
  expect_gt(abs(dense(negchol_dropped(A)) - ll) / abs(ll), 1e-3)
})

test_that("a bivariate |q| term over gr(cov = A) is the dense model", {
  A <- negchol_A()
  d <- negchol_data(A)
  fit <- frm(mvbf(bf(y1 ~ 1 + (1 | q | gr(g, cov = A))),
                  bf(y2 ~ 1 + (1 | q | gr(g, cov = A))), rescor = FALSE),
             data = d, data2 = list(A = A))
  ll <- as.numeric(logLik(fit))
  b <- fixef(fit)[, "Estimate"]
  S <- negchol_cov(fit, "g")
  rs <- VarCorr(fit)$residual__$sd[, "Estimate"]
  n <- nrow(d)
  gi <- as.integer(d$g)
  dense <- function(Am) {
    V <- kronecker(S, Am[gi, gi]) + diag(rep(rs^2, each = n))
    negchol_ldmvn(c(d$y1, d$y2), rep(b, each = n), V)
  }
  expect_lt(abs(dense(A) - ll) / abs(ll), 1e-8)
  expect_gt(abs(dense(negchol_dropped(A)) - ll) / abs(ll), 1e-3)
})

test_that("random slopes over gr(cov = A) are brms's model", {
  skip_unless_brms_fit()
  # brms 2.23.0's program is the model of negchol_dropped(A)
  skip_if_not_installed("brms", minimum_version = "2.24.0")
  A <- negchol_A()
  d <- negchol_data(A)
  fit <- frm(bf(y1 ~ x + (1 + x | gr(g, cov = A))), data = d,
             data2 = list(A = A))
  brms_lp_check(brms::bf(y1 ~ x + (1 + x | gr(g, cov = A))),
                stats::gaussian(), d, fit, joint = TRUE,
                data2 = list(A = A))
})

# The standard error of a predicted mixing weight, fitted(dpar =
# "theta<k>"). The weight is a softmax over every theta predictor, so
# the delta method runs through all of them with their joint covariance.
# Through 0.86.0 it ran through theta<k>'s own
# predictor alone: exact for two components with a reference, 4 to 10
# percent off for three, and 24 to 30 times too large under
# mixture(refcat = NA) with a prior, where the predictors are almost
# perfectly correlated along their common shift. Two references: the
# delta method written out here from vcov(), and the reference-category
# fit of the same model, whose weights are the same functions.

mwse_data <- function(K, seed) {
  set.seed(seed)
  n <- 400
  x <- stats::rnorm(n)
  eta <- cbind(0, 0.5 + 0.8 * x, if (K == 3) -0.2 - 0.6 * x)
  P <- exp(eta) / rowSums(exp(eta))
  k <- apply(P, 1, function(p) sample.int(K, 1L, prob = p))
  data.frame(x = x, y = stats::rnorm(n, c(-3, 0, 3)[seq_len(K)][k], 0.8))
}

mwse_nd <- data.frame(x = c(-1, 0, 1))

# the weight of component k at mwse_nd, and its delta-method SE from
# vcov(): `pred` are the components whose theta has the predictor
# 1 + x, every other theta is held at 0
mwse_direct <- function(fit, K, pred, k) {
  fe <- fixef(fit)[, "Estimate"]
  V <- vcov(fit)
  pos <- function(nm) {
    i <- match(c(nm, sub("_Intercept$", "_(Intercept)", nm)), rownames(V))
    i[!is.na(i)][1L]
  }
  X <- cbind(1, mwse_nd$x)
  eta <- matrix(0, nrow(X), K)
  for (j in pred) {
    eta[, j] <- X %*% fe[paste0("theta", j, c("_Intercept", "_x"))]
  }
  P <- exp(eta) / rowSums(exp(eta))
  G <- NULL
  idx <- integer(0)
  for (j in pred) {
    g <- P[, k] * (as.numeric(j == k) - P[, j])
    G <- cbind(G, g * X)
    idx <- c(idx, pos(paste0("theta", j, "_Intercept")),
             pos(paste0("theta", j, "_x")))
  }
  list(p = P[, k], se = sqrt(rowSums((G %*% V[idx, idx]) * G)))
}

mwse_prior <- function(K) {
  do.call(c, lapply(seq_len(K), function(j) {
    c(set_prior("normal(0, 5)", class = "Intercept",
                dpar = paste0("theta", j)),
      set_prior("normal(0, 5)", class = "b", dpar = paste0("theta", j)))
  }))
}

mwse_check <- function(fit, K, pred, k) {
  ref <- mwse_direct(fit, K, pred, k)
  got <- fitted(fit, dpar = paste0("theta", k), newdata = mwse_nd)
  expect_lt(max(abs(got[, "Estimate"] / ref$p - 1)), 1e-8)
  expect_lt(max(abs(got[, "Est.Error"] / ref$se - 1)), 1e-6)
  got
}

test_that("summary() gives the weights fitted()'s SE and interval", {
  # theta1 and theta2 printed with Est.Error and both bounds NA, where
  # brms reports them and vcov(full = TRUE) has the log odds' variance
  for (K in 2:3) {
    d <- mwse_data(K, if (K == 2) 1450 else 3)
    fit <- frm(bf(y ~ 1), family = do.call(mixture, rep(list(gaussian()), K)),
               data = d)
    sp <- summary(fit)$spec_pars
    expect_true(all(is.finite(as.matrix(sp[paste0("theta", seq_len(K)), ]))))
    # fitted() names every weight but the reference one
    for (k in seq_len(K - 1L)) {
      row <- unlist(sp[paste0("theta", k), ])
      got <- fitted(fit, dpar = paste0("theta", k))[1L, ]
      # both are the delta method; summary's derivative is a central
      # difference, about 1e-10 of the value
      expect_lt(max(abs(row / got - 1)), 1e-6, label = paste(K, k))
    }
    if (K == 2L) {
      # the reference weight is one minus the other, so its interval is
      # the other's mirrored
      r1 <- unlist(sp["theta1", ])
      r2 <- unlist(sp["theta2", ])
      expect_lt(max(abs(r2 / c(1 - r1[1L], r1[2L], 1 - r1[4L], 1 - r1[3L]) -
                          1)), 1e-6)
    }
  }
})

test_that("a weight's SE is the full delta method, with a reference", {
  d2 <- mwse_data(2, 1450)
  f2 <- frm(bf(y ~ 1, theta2 ~ x), family = mixture(gaussian(), gaussian()),
            data = d2)
  mwse_check(f2, 2, 2, 2)
  d3 <- mwse_data(3, 3)
  f3 <- frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
            family = mixture(gaussian(), gaussian(), gaussian()), data = d3)
  for (k in 1:2) mwse_check(f3, 3, 1:2, k)
})

test_that("under refcat = NA with a prior it is the reference fit's SE", {
  for (K in 2:3) {
    d <- mwse_data(K, if (K == 2) 1450 else 3)
    comps <- rep(list(gaussian()), K)
    th <- lapply(seq_len(K), function(j) {
      stats::as.formula(paste0("theta", j, " ~ x"))
    })
    fp <- frm(do.call(bf, c(list(y ~ 1), th)),
              family = do.call(mixture, c(comps, list(refcat = NA))),
              data = d, prior = mwse_prior(K))
    # the reference fit holds the last component at 0
    f0 <- frm(do.call(bf, c(list(y ~ 1), th[-K])),
              family = do.call(mixture, comps), data = d)
    for (k in seq_len(K - 1L)) {
      g <- mwse_check(fp, K, seq_len(K), k)
      r <- fitted(f0, dpar = paste0("theta", k), newdata = mwse_nd)
      # a weak prior moves the MAP a little off the ML point
      expect_lt(max(abs(g[, "Est.Error"] / r[, "Est.Error"] - 1)), 0.02)
      expect_true(all(g[, "Est.Error"] < 0.1))
    }
  }
})

test_that("without a prior a refcat = NA weight has the reference SE", {
  # the weight does not move along the flat direction, so its gradient
  # loads none of the lost directions and its SE is the one the
  # reference-category fit gives; the theta coefficients have none
  for (K in 2:3) {
    d <- mwse_data(K, if (K == 2) 1450 else 3)
    comps <- rep(list(gaussian()), K)
    th <- lapply(seq_len(K), function(j) {
      stats::as.formula(paste0("theta", j, " ~ x"))
    })
    f <- allow_warnings(
      frm(do.call(bf, c(list(y ~ 1), th)),
          family = do.call(mixture, c(comps, list(refcat = NA))), data = d),
      "Standard errors are not available",
      require = "Standard errors are not available")
    f0 <- frm(do.call(bf, c(list(y ~ 1), th[-K])),
              family = do.call(mixture, comps), data = d)
    expect_true(all(is.nan(fixef(f)[grepl("^theta", rownames(fixef(f))),
                                    "Est.Error"])))
    for (k in seq_len(K - 1L)) {
      g <- fitted(f, dpar = paste0("theta", k), newdata = mwse_nd)
      r <- fitted(f0, dpar = paste0("theta", k), newdata = mwse_nd)
      expect_lt(max(abs(g[, "Est.Error"] / r[, "Est.Error"] - 1)), 1e-3)
    }
  }
})

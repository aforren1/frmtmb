# ranef() and coef() of a fit in brms's shape: levels x statistics x
# coefficients, with a conditional Wald summary in brms's columns (backlog
# item 7103). The dimnames below are what brms 2.23.0 returns on the same
# formulas (dev/parity3-brms-ranef.R, dev/parity3-findings.md).

rbs_data <- function(seed = 20261122) {
  set.seed(seed)
  n <- 160
  g <- factor(rep(sprintf("g%02d", 1:16), each = n / 16))
  x <- stats::rnorm(n)
  z <- stats::rnorm(n)
  u <- stats::rnorm(16, 0, 0.8)[g]
  s <- stats::rnorm(16, 0, 0.5)[g]
  y <- 1 + 0.5 * x + u + s * x + stats::rnorm(n, 0, exp(-0.2 + 0.3 * z))
  lat <- 0.8 * x + u + stats::rlogis(n)
  data.frame(y = y, x = x, z = z, g = g,
             ord = factor(cut(lat, c(-Inf, -1, 0.5, 2, Inf),
                              labels = FALSE), ordered = TRUE))
}

rbs_stats <- c("Estimate", "Est.Error", "Q2.5", "Q97.5")

# sqrt(g' V g) over the joint covariance, one row of `G` per value
rbs_hand_sd <- function(jc, G) sqrt(rowSums((G %*% jc$V) * G))

test_that("ranef() and coef() are levels x statistics x coefficients", {
  d <- rbs_data()
  fit <- frm(bf(y ~ x + (1 + x | g)), family = gaussian(), data = d)
  re <- ranef(fit)
  cf <- coef(fit)
  lv <- levels(d$g)
  expect_identical(dimnames(re$g), list(lv, rbs_stats, c("Intercept", "x")))
  expect_identical(dimnames(cf$g), list(lv, rbs_stats, c("Intercept", "x")))
  # brms's probs: the columns are named and placed as brms's
  expect_identical(dimnames(ranef(fit, probs = c(0.1, 0.5, 0.9))$g)[[2]],
                   c("Estimate", "Est.Error", "Q10", "Q50", "Q90"))
  expect_identical(dimnames(coef(fit, probs = 0.9)$g)[[2]],
                   c("Estimate", "Est.Error", "Q90"))
  # the quantiles are the Wald ends at those probabilities
  r3 <- ranef(fit, probs = c(0.1, 0.9))$g
  expect_equal(r3[, "Q10", ],
               r3[, "Estimate", ] + stats::qnorm(0.1) * r3[, "Est.Error", ])
  # brms's draws arguments stay refused by name
  expect_error(ranef(fit, summary = FALSE), "summary = FALSE")
  expect_error(coef(fit, robust = TRUE), "robust = TRUE")
  # the long form carries the conditional SD in condsd
  df <- as.data.frame(re)
  expect_named(df, c("grp", "term", "level", "condval", "condsd"))
  expect_equal(df$condsd[df$term == "x"], unname(re$g[, "Est.Error", "x"]))
})

test_that("ranef()'s Est.Error is the joint covariance of the modes", {
  d <- rbs_data()
  fit <- frm(bf(y ~ x + (1 + x | g)), family = gaussian(), data = d)
  re <- ranef(fit)$g
  jc <- frmtmb:::get_joint_cov(fit)
  b <- which(jc$names == "b")
  # b is level-major: Intercept and x of g01, then of g02, ...
  sd_b <- sqrt(diag(jc$V)[b])
  expect_equal(unname(as.vector(t(re[, "Est.Error", ]))), unname(sd_b),
               tolerance = 1e-12)
  # and sdreport()'s own conditional variances on a fit that lost nothing
  sdr <- frmtmb:::sdr_of(fit)
  dcr <- sdr$diag.cov.random[names(sdr$par.random) == "b"]
  expect_equal(unname(as.vector(t(re[, "Est.Error", ]))),
               unname(sqrt(dcr)), tolerance = 1e-8)
  expect_true(all(re[, "Est.Error", ] > 0))
})

test_that("coef()'s Est.Error is the SD of the sum, with its covariance", {
  d <- rbs_data()
  fit <- frm(bf(y ~ x + (1 + x | g), sigma ~ z), family = gaussian(),
             data = d)
  cf <- coef(fit)$g
  re <- ranef(fit)$g
  fx <- fixef(fit)
  expect_identical(dimnames(cf)[[3]], c("Intercept", "x", "sigma_Intercept",
                                        "sigma_z"))
  expect_equal(unname(cf[, "Estimate", "x"]),
               unname(fx["x", "Estimate"] + re[, "Estimate", "x"]))
  jc <- frmtmb:::get_joint_cov(fit)
  P <- length(jc$names)
  beta <- which(jc$names == "beta")
  b <- which(jc$names == "b")
  for (k in 1:2) {
    cn <- c("Intercept", "x")[k]
    G <- matrix(0, nlevels(d$g), P)
    G[, beta[k]] <- 1
    G[cbind(seq_len(nlevels(d$g)), b[seq(k, by = 2, length.out = 16)])] <- 1
    hand <- rbs_hand_sd(jc, G)
    expect_equal(unname(cf[, "Est.Error", cn]), hand, tolerance = 1e-10,
                 label = cn)
    # neither of the two forms that leave the covariance out: the fixed
    # effect and a mode covary negatively, so the sum's SD is below both
    sdf <- fx[cn, "Est.Error"]
    sdr <- re[, "Est.Error", cn]
    expect_true(all(cf[, "Est.Error", cn] < sqrt(sdf^2 + sdr^2)),
                label = cn)
  }
  # a coefficient the group does not vary has the fixed effect's error
  expect_equal(unname(cf[, "Est.Error", "sigma_z"]),
               rep(unname(fx["sigma_z", "Est.Error"]), 16))
})

test_that("an ordinal threshold moves with its mode, error included", {
  d <- rbs_data()
  fit <- frm(bf(ord ~ x + (1 | g)), family = cumulative(), data = d)
  cf <- coef(fit)$g
  expect_identical(dimnames(cf)[[3]], c("Intercept[1]", "Intercept[2]",
                                        "Intercept[3]", "x"))
  re <- ranef(fit)$g
  fx <- fixef(fit)
  # cumulative is brms's thres_minus_eta: threshold minus the mode
  expect_equal(unname(cf[, "Estimate", "Intercept[2]"]),
               unname(fx["Intercept[2]", "Estimate"] -
                        re[, "Estimate", "Intercept"]))
  # the first threshold is the first internal value, so its gradient is
  # one there and minus one at the mode
  jc <- frmtmb:::get_joint_cov(fit)
  G <- matrix(0, 16, length(jc$names))
  G[, which(jc$names == "tau_raw")[1]] <- 1
  G[cbind(1:16, which(jc$names == "b"))] <- -1
  expect_equal(unname(cf[, "Est.Error", "Intercept[1]"]),
               rbs_hand_sd(jc, G), tolerance = 1e-8)
})

test_that("brms's names hold on an interaction group and a dpar block", {
  d <- rbs_data()
  d$h <- factor(rep(c("a", "b"), 80))
  fit <- frm(bf(y ~ x + (1 | g:h)), family = gaussian(), data = d)
  re <- ranef(fit)
  expect_named(re, "g:h")
  expect_identical(dimnames(re[["g:h"]])[[1]][1:2], c("g01_a", "g01_b"))
  fd <- frm(bf(y ~ x + (1 | g), sigma ~ z + (1 | g)), family = gaussian(),
            data = d)
  expect_identical(dimnames(ranef(fd)$g)[[3]],
                   c("Intercept", "sigma_Intercept"))
  expect_identical(dimnames(coef(fd)$g)[[3]],
                   c("Intercept", "sigma_Intercept", "x", "sigma_z"))
  # brms's pars drops the dpar prefix: "Intercept" keeps both
  expect_identical(dimnames(ranef(fd, pars = "Intercept")$g)[[3]],
                   c("Intercept", "sigma_Intercept"))
  # a block label still reaches its own coefficients, all statistics
  s <- ranef(fd)[["sigma: 1 | g"]]
  expect_identical(dim(s), c(16L, 4L, 1L))
  expect_identical(unname(s[, , 1]),
                   unname(ranef(fd)$g[, , "sigma_Intercept"]))
})

test_that("ranef() and coef() leave no dense joint covariance in the fit", {
  # review of lane parity3, R1: the dense joint covariance of a group of
  # 10000 levels took 1.7 to 2.4 GB, and stayed in the fit's cache, so
  # saveRDS() of a fit grew from 2.5 to 194 MB at 5000 levels
  set.seed(7)
  n <- 3000
  d <- data.frame(g = factor(rep(seq_len(n), each = 3)),
                  x = stats::rnorm(3 * n))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(n)[d$g] + stats::rnorm(3 * n)
  fit <- frm(y ~ x + (1 | g), data = d)
  re <- ranef(fit)$g
  cf <- coef(fit)$g
  expect_null(fit$cache$Vjoint)
  expect_true(all(is.finite(re[, "Est.Error", ]) & re[, "Est.Error", ] > 0))
  expect_true(all(is.finite(cf[, "Est.Error", ]) & cf[, "Est.Error", ] > 0))
})

test_that("ranef(condVar = TRUE) names the column that replaced it", {
  d <- rbs_data()
  fit <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d)
  expect_error(ranef(fit, condVar = TRUE), class = "frmtmb_ranef_condvar")
  expect_error(ranef(fit, condVar = TRUE), "Est.Error", fixed = TRUE)
})

test_that("coef() on a whitened REML design reads the factor's covariance", {
  # short check of lane parity3, S1: a REML fit of a degree-9 raw
  # polynomial keeps its covariance as a factor (sdr_unwhiten()); solving
  # the natural joint precision instead put coef()'s Est.Error 1.2e-4 off
  # the prediction path's, with no warning
  set.seed(77)
  n <- 200
  g <- factor(rep(1:20, each = 10))
  x <- stats::runif(n, 0, 100)
  y <- 1 + 0.3 * x / 100 - 0.2 * (x / 100)^2 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(n, 0, 0.4)
  d <- data.frame(x, y, g)
  fit <- suppressMessages(frm(y ~ poly(x, 9, raw = TRUE) + (1 | g),
                              data = d, REML = TRUE))
  cf <- coef(fit)$g
  nd <- data.frame(x = 0, g = factor(levels(g), levels(g)))
  fv <- fitted(fit, newdata = nd, scale = "linear")
  expect_equal(unname(cf[, "Est.Error", "Intercept"]),
               unname(fv[, "Est.Error"]), tolerance = 1e-10)
})

test_that("ranef() and coef() read a whitened fit's factor, not V", {
  # second short check of lane parity3, T1: below joint_root_limit() the
  # route formed V = root root' on every call (7.9 s of tcrossprod() at
  # 3990 levels), which nothing on that route reads. A structural check:
  # with the sdreport formed, neither method reaches joint_cov_whole()
  set.seed(77)
  n <- 200
  g <- factor(rep(1:20, each = 10))
  x <- stats::runif(n, 0, 100)
  y <- 1 + 0.3 * x / 100 - 0.2 * (x / 100)^2 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(n, 0, 0.4)
  d <- data.frame(x, y, g)
  fit <- suppressMessages(frm(y ~ poly(x, 9, raw = TRUE) + (1 | g),
                              data = d, REML = TRUE))
  sdr <- frmtmb:::sdr_of(fit)
  expect_false(is.null(sdr$joint_root))
  nd <- data.frame(x = 0, g = factor(levels(g), levels(g)))
  fv <- fitted(fit, newdata = nd, scale = "linear")
  fit$cache$Vjoint <- NULL
  local_mocked_bindings(joint_cov_whole = function(...) {
    stop("joint_cov_whole() was reached")
  }, .package = "frmtmb")
  re <- ranef(fit)$g
  cf <- coef(fit)$g
  expect_true(all(is.finite(re[, "Est.Error", ])))
  expect_equal(unname(cf[, "Est.Error", "Intercept"]),
               unname(fv[, "Est.Error"]), tolerance = 1e-10)
})

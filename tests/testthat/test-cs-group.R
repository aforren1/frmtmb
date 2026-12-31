# Group-level category-specific effects, (cs(x) | g): one coefficient per
# threshold for each level, as brms fits them.

cs_group_data <- function(G = 12, m = 15, seed = 5) {
  set.seed(seed)
  u <- matrix(rnorm(3 * G), G) %*% chol(matrix(c(1, .5, .2, .5, .8, .1,
                                                 .2, .1, .6), 3))
  d <- data.frame(g = factor(rep(seq_len(G), each = m)), x = rnorm(G * m),
                  z = rnorm(G * m))
  y <- rep(4L, G * m)
  for (k in 3:1) {
    y[runif(G * m) < plogis(c(-1, 0, 0.8)[k] - 0.5 * d$x - u[d$g, k])] <- k
  }
  d$y <- factor(y, ordered = TRUE)
  d
}

# sratio()'s category probabilities at the predictors `eta` (n x 3)
sratio_p <- function(tau, eta) {
  h <- plogis(rep(tau, each = nrow(eta)) - eta)
  cbind(h[, 1], (1 - h[, 1]) * h[, 2], (1 - h[, 1]) * (1 - h[, 2]) * h[, 3],
        (1 - h[, 1]) * (1 - h[, 2]) * (1 - h[, 3]))
}

d <- cs_group_data()
fit <- suppressWarnings(frm(y ~ x + (cs(1) | g), data = d,
                            family = sratio()))
# the correlation of twelve levels' effects lies at its limit, and
# VarCorr() says so
vc <- suppressWarnings(VarCorr(fit)$g)

test_that("the likelihood is the stage-wise binary model's", {
  # sratio() is a product of binary trials, one per threshold reached, so
  # the same model is a bernoulli() fit with a random effect per threshold
  L <- do.call(rbind, lapply(1:3, function(k) {
    s <- d[as.integer(d$y) >= k, ]
    s$stop <- as.integer(as.integer(s$y) == k)
    s$k <- factor(k, levels = 1:3)
    s
  }))
  bin <- suppressWarnings(frm(stop ~ 0 + k + x + (0 + k | g), data = L,
                              family = bernoulli()))
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(bin)),
               tolerance = 1e-5)
  expect_equal(unname(vc$sd[, "Estimate"]),
               unname(suppressWarnings(VarCorr(bin))$g$sd[, "Estimate"]),
               tolerance = 1e-2)
  # the first trial's probability is P(Y = 1), so its standard error too
  one <- L$k == "1"
  se_bin <- suppressWarnings(fitted(bin))[one, "Est.Error"]
  se_ord <- suppressWarnings(fitted(fit))[, "Est.Error", 1]
  expect_equal(unname(se_ord), unname(se_bin), tolerance = 1e-2)
})

test_that("names, order and number of coefficients are brms's", {
  nm <- paste0("Intercept[", 1:3, "]")
  expect_identical(dimnames(ranef(fit)$g)[[3L]], nm)
  expect_identical(rownames(vc$sd), nm)
  expect_true(all(paste0("sd_g__", nm) %in% variables(fit)))
  gp <- as.data.frame(default_prior(y ~ x + (cs(z) || g), data = d,
                                    family = acat()))
  # the coefficient is the slow index
  expect_identical(gp$coef[gp$class == "sd" & nzchar(gp$coef)],
                   c(nm, paste0("z[", 1:3, "]")))
  expect_false(any(nzchar(gp$dpar)))
  expect_false("cor" %in% gp$class)
})

test_that("every reader takes the thresholds' own effects", {
  tau <- fixef(fit)[1:3, 1]
  b <- fixef(fit)["x", 1]
  r <- ranef(fit)$g[, "Estimate", ]
  P <- sratio_p(tau, b * d$x + r[d$g, ])
  expect_equal(unname(fitted(fit)[, "Estimate", ]), unname(P),
               tolerance = 1e-10)
  expect_equal(unname(fitted(fit, re_formula = NA)[, "Estimate", ]),
               unname(sratio_p(tau, matrix(b * d$x, nrow(d), 3))),
               tolerance = 1e-10)
  nd <- d[c(3, 40, 150), c("x", "g")]
  expect_equal(unname(fitted(fit, newdata = nd)[, "Estimate", ]),
               unname(P[c(3, 40, 150), ]), tolerance = 1e-10)
  s <- simulate(fit, nsim = 200, seed = 1)
  freq <- vapply(1:4, function(k) mean(as.matrix(s) == k), 0)
  expect_equal(freq, unname(colMeans(P)), tolerance = 0.02)
  # brms's coef(): the threshold less the level's effect
  cf <- coef(fit)$g[, "Estimate", ]
  expect_equal(unname(cf[, 1:3]),
               unname(rep(tau, each = nrow(r)) - r), tolerance = 1e-10)
  ce <- conditional_effects(fit, "x", categorical = TRUE)[[1L]]
  x1 <- ce$x[1L]
  expect_equal(ce$estimate__[ce$x == x1],
               c(sratio_p(tau, matrix(b * x1, 1, 3))), tolerance = 1e-8)
})

test_that("a new level's effects are integrated jointly", {
  nn <- data.frame(x = 0.3, g = "new")
  S <- vc$cov[, "Estimate", ]
  gh <- as.matrix(expand.grid(rep(list(seq(-6, 6, by = 0.4)), 3)))
  w <- exp(-0.5 * rowSums(gh^2))
  e <- eigen(S, symmetric = TRUE)
  u <- gh %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
  P <- sratio_p(fixef(fit)[1:3, 1], fixef(fit)["x", 1] * 0.3 + u)
  expect_equal(unname(fitted(fit, newdata = nn,
                             allow_new_levels = TRUE)[1, "Estimate", ]),
               unname(colSums(P * w) / sum(w)), tolerance = 1e-3)
  # a row at a known level beside it does not read as an unsettled rule
  nn <- rbind(nn, data.frame(x = 0.3, g = "3"))
  expect_no_warning(fitted(fit, newdata = nn, allow_new_levels = TRUE),
                    class = "frmtmb_draw_rule")
})

test_that("cs(x) has its own intercept, and spans an |ID| block", {
  sdc <- function(form) {
    gp <- as.data.frame(default_prior(form, data = d, family = sratio()))
    gp$coef[gp$class == "sd" & nzchar(gp$coef)]
  }
  full <- c(paste0("Intercept[", 1:3, "]"), paste0("x[", 1:3, "]"))
  expect_identical(sdc(y ~ z + (cs(x) | g)), full)
  expect_identical(sdc(y ~ z + (1 + cs(x) | g)), full)
  expect_identical(sdc(y ~ z + (cs(0 + x) | g)), full[4:6])
  expect_setequal(sdc(y ~ z + (1 | i | g) + (cs(1) | i | g)),
                  c("Intercept", full[1:3]))
})

test_that("coef() has one slope per threshold where either part has", {
  # a group's slope moves every threshold's coefficient of a population
  # cs(x), as brms's coef() reports it
  f1 <- suppressMessages(suppressWarnings(
    frm(y ~ cs(x) + (x || g), data = d, family = acat())))
  cf <- coef(f1)$g[, "Estimate", ]
  expect_setequal(colnames(cf), c(paste0("Intercept[", 1:3, "]"),
                                  paste0("x[", 1:3, "]")))
  expect_equal(unname(cf[, "x[2]"]),
               unname(fixef(f1)["x[2]", 1] +
                        ranef(f1)$g[, "Estimate", "x"]), tolerance = 1e-10)
  # and a group's cs(x) splits the population's one slope
  f2 <- suppressMessages(suppressWarnings(
    frm(y ~ x + (cs(0 + x) || g), data = d, family = acat())))
  cf <- coef(f2)$g[, "Estimate", ]
  expect_false("x" %in% colnames(cf))
  expect_equal(unname(cf[, "x[3]"]),
               unname(fixef(f2)["x", 1] +
                        ranef(f2)$g[, "Estimate", "x[3]"]),
               tolerance = 1e-10)
})

test_that("the density is brms's at any effects", {
  skip_if_not_installed("brms")
  dacat <- utils::getFromNamespace("dacat", "brms")
  obj <- frm(y ~ x + cs(z) + (cs(1) | g), data = d, family = acat(),
             dry_run = "objective")$obj
  p <- obj$env$par
  set.seed(3)
  p[] <- rnorm(length(p), 0, 0.3)
  joint <- function(b) {
    p[names(p) == "b"] <- b
    obj$env$f(p)
  }
  nb <- sum(names(p) == "b")
  u <- matrix(rnorm(nb, 0, 0.5), 3)
  tau <- p[names(p) == "tau_raw"]
  eta <- p[names(p) == "beta"] * d$x
  bcs <- p[!names(p) %in% c("b", "theta", "beta", "tau_raw")]
  ll <- function(u) {
    th <- rep(tau, each = nrow(d)) - outer(d$z, bcs) - t(u)[d$g, ]
    P <- dacat(1:4, eta = eta, thres = th)
    sum(log(P[cbind(seq_len(nrow(d)), as.integer(d$y))]))
  }
  # the prior density of the effects cancels between u and a permutation
  # of the levels
  u2 <- u[, rev(seq_len(ncol(u)))]
  expect_equal(joint(u) - joint(u2), ll(u2) - ll(u), tolerance = 1e-8)
})

test_that("what brms refuses or cannot compile is refused", {
  d$h <- factor(rep(1:3, length.out = nrow(d)))
  expect_error(frm(y ~ x + (cs(1) | mm(g, h)), data = d, family = sratio()),
               "not supported with mm()", fixed = TRUE)
  expect_error(frm(y ~ x + (cs(1) | gr(g, by = h)), data = d,
                   family = sratio()),
               "not supported with gr(by = )", fixed = TRUE)
  expect_error(frm(z ~ x + (cs(1) | g), data = d),
               "Category specific effects are not supported for this family",
               fixed = TRUE)
  expect_error(frm(bf(y ~ x, disc ~ (cs(1) | g)), data = d, family = acat()),
               "only supported for the main parameter 'mu'", fixed = TRUE)
  expect_error(frm(y ~ x + (cs(1) || g), data = d, family = sratio(),
                   importance = 50L), "cannot correct a cs() term",
               fixed = TRUE)
})

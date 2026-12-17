# Pins vignette("reinforcement-learning"). The family under test is the
# one the vignette shows, read from inst/rl/rw-delta.R by helper-rl.R,
# so a change to the vignette's code has to keep these passing.

# starts = 0 on every fit (frm_no_starts()): the start check reaches the same
# maximum on the vignette's fits, at several times the cost
frm <- frm_no_starts

# One dataset, built once: the fits below are the slow part and the
# design is the same for all of them.
rl_fixture <- local({
  cache <- new.env(parent = emptyenv())
  function(n_subj = 20L, n_trial = 60L, seed = 42L, drop = FALSE) {
    key <- paste(n_subj, n_trial, seed, drop, sep = "-")
    if (!is.null(cache[[key]])) return(cache[[key]])
    set.seed(seed)
    dd <- rl_simulate(rl_bandit_design(n_subj, n_trial), nsim = 1,
                      seed = seed)[[1L]]
    if (drop) {
      # unequal trial counts, so the block pads and the mask is exercised
      keep <- unlist(lapply(split(seq_len(nrow(dd)), dd$id), function(r) {
        r[seq_len(sample(seq(n_trial %/% 2L, n_trial), 1L))]
      }))
      dd <- dd[sort(keep), ]
    }
    fit <- suppressWarnings(
      frm(rl_bform, family = rl_family(), data = dd))
    cache[[key]] <- list(data = dd, fit = fit)
    cache[[key]]
  }
})

# The recursion written the way the model is stated, one subject and one
# trial at a time, over quantities rebuilt from the public accessors.
# Nothing here shares a line with the taped version.
rl_reference <- function(fit, data) {
  u <- re_est(ranef(fit)[[1L]])
  sid <- match(as.character(data$id), rownames(u))
  xa <- unname(stats::model.matrix(~ condition, data))
  a <- stats::plogis(as.vector(xa %*% unname(fixef_by_dpar(fit)$alpha)) + u[sid,
                                                                            1L])
  b <- exp(unname(fixef_by_dpar(fit)$beta)[[1L]] + u[sid, 2L])
  ll <- 0
  for (s in unique(sid)) {
    r <- which(sid == s)
    r <- r[order(data$trial[r])]
    q <- c(0, 0)
    for (i in r) {
      p <- stats::plogis(b[i] * (q[1L] - q[2L]))
      ll <- ll + stats::dbinom(data$choice[i], 1L, p, log = TRUE)
      k <- if (data$choice[i] == 1) 1L else 2L
      pay <- if (k == 1L) data$pay1[i] else data$pay2[i]
      q[k] <- q[k] + a[i] * (pay - q[k])
    }
  }
  # the subject effects' own density, so the total is the JOINT one the
  # objective holds at the modes
  sig <- unname(varcorr_matrices(fit)[[1L]])
  si <- solve(sig)
  ldet <- as.numeric(determinant(sig, logarithm = TRUE)$modulus)
  re <- sum(vapply(seq_len(nrow(u)), function(k) {
    v <- as.numeric(u[k, ])
    -0.5 * (2 * log(2 * pi) + ldet + sum(v * (si %*% v)))
  }, 0))
  list(data = ll, joint = ll + re)
}

test_that("the block turns a long data frame into subject by trial", {
  skip_unless_rl()
  fx <- rl_fixture(drop = TRUE)
  blk <- frame_block_of(fx$fit$frame, "choice")
  expect_identical(dim(blk[["idx"]]), dim(blk[["mask"]]))
  expect_identical(blk[["n_subj"]], nlevels(fx$data$id))
  expect_identical(blk[["n_trial"]], max(blk[["len"]]))
  # one cell per real trial, and every real cell points at its own row
  expect_equal(sum(blk[["mask"]]), nrow(fx$data))
  expect_true(any(blk[["mask"]] == 0))
  real <- blk[["idx"]][blk[["mask"]] == 1]
  expect_setequal(real, seq_len(nrow(fx$data)))
  # each row of idx is that subject's rows in trial order
  for (s in seq_len(blk[["n_subj"]])) {
    r <- blk[["idx"]][s, seq_len(blk[["len"]][s])]
    expect_false(is.unsorted(fx$data$trial[r]))
    expect_equal(unique(as.character(fx$data$id[r])), blk[["levels"]][s])
  }
})

test_that("one trial per subject keeps the subjects apart", {
  skip_unless_rl()
  # The regression this pins: `vapply()` drops to a plain vector when
  # the longest subject has one trial, and `t()` of a vector is
  # 1-by-n_subj, so the block came back transposed and the recursion
  # read six subjects as one learner with six trials, carrying Q across
  # subject boundaries. It fitted without complaint and gave a wrong
  # likelihood.
  set.seed(3)
  dd <- rl_simulate(rl_bandit_design(6, 1), nsim = 1, seed = 3)[[1L]]
  fr <- frm(rl_bform, family = rl_family(), data = dd, dry_run = "frame")
  blk <- frame_block_of(fr, "choice")
  expect_identical(dim(blk[["idx"]]), c(6L, 1L))
  expect_identical(dim(blk[["mask"]]), c(6L, 1L))
  # Every subject's FIRST trial starts from Q1 = Q2 = 0, so its choice
  # probability is exactly one half whatever alpha and beta are. That
  # makes the log-likelihood 6 * log(0.5) for ANY parameter value, and
  # a transposed block cannot produce it.
  ll <- rw_loglik(fr[["y"]][["choice"]], list(alpha = 0.3, beta = 2),
                  fr[["aterm_values"]][["choice"]], 1, blk, NULL)
  expect_equal(as.numeric(ll), 6 * log(0.5), tolerance = 1e-12)
})

test_that("the taped recursion equals an independent scalar reference", {
  skip_unless_rl()
  for (drop in c(FALSE, TRUE)) {
    fx <- rl_fixture(drop = drop)
    ref <- rl_reference(fx$fit, fx$data)
    joint <- -fx$fit$obj$env$f(fx$fit$obj$env$last.par.best)
    expect_equal(joint, ref$joint, tolerance = 1e-8)
  }
})

test_that("fitted() is the per-trial choice probability", {
  skip_unless_rl()
  fx <- rl_fixture(drop = TRUE)
  p <- fitted(fx$fit)[, "Estimate"]
  expect_length(p, nrow(fx$data))
  expect_true(all(p > 0 & p < 1))
  # the data log-likelihood the reference computes is the one these
  # probabilities imply, so fitted() and the tape agree row by row
  ref <- rl_reference(fx$fit, fx$data)
  expect_equal(sum(stats::dbinom(fx$data$choice, 1L, p, log = TRUE)),
               ref$data, tolerance = 1e-8)
  expect_equal(unname(frm_linpred(fx$fit, type = "response")), unname(p),
               tolerance = 1e-10)
  expect_equal(unname(residuals(fx$fit, type = "response")[, "Estimate"]),
               fx$data$choice - unname(p), tolerance = 1e-10)
  # pearson divides by the binomial variance of that probability
  expect_equal(unname(residuals(fx$fit, type = "pearson")[, "Estimate"]),
               (fx$data$choice - unname(p)) / sqrt(p * (1 - p)),
               tolerance = 1e-8)
})

test_that("the structured simulator draws whole sequences", {
  skip_unless_rl()
  fx <- rl_fixture()
  sm <- simulate(fx$fit, nsim = 20, seed = 7)
  expect_identical(dim(sm), c(nrow(fx$data), 20L))
  expect_true(all(as.matrix(sm) %in% c(0, 1)))
  # the fit reproduces its own choice rate: 20 draws of 1200 trials put
  # the observed rate well inside the simulated spread
  rate <- colMeans(as.matrix(sm))
  expect_lt(abs(mean(rate) - mean(fx$data$choice)),
            4 * stats::sd(rate) + 0.02)
  # frm_simulate() reaches the same slot with no fit in hand
  sim2 <- rl_simulate(rl_bandit_design(6, 30), nsim = 2, seed = 3)
  expect_length(sim2, 2L)
  expect_true(all(sim2[[1L]]$choice %in% c(0, 1)))
  expect_false(identical(sim2[[1L]]$choice, sim2[[2L]]$choice))
})

test_that("a rw_delta() fit refuses what its structure declares", {
  skip_unless_rl()
  fx <- rl_fixture()
  expect_error(conditional_effects(fx$fit), "whole trial history")
  expect_error(residuals(fx$fit, type = "osa"), "registered observation")
  # deviance residuals are NOT refused any more: the family declares
  # its per-trial factors, and a Bernoulli factor saturates at zero,
  # so the unit deviance is defined. Their own test is below.
  expect_error(frm_linpred(fx$fit, newdata = fx$data, type = "response"),
               "carries no block to replay")
  expect_error(
    frm(rl_bform, family = rl_family(), data = fx$data, REML = TRUE),
    "REML")
  # the addition terms the recursion cannot honor, refused in the
  # family's own words rather than through a missing CDF
  wform <- bf(choice | reward(pay1, pay2) + weights(w) ~ condition,
              beta ~ 1)
  dw <- fx$data
  dw$w <- 1
  expect_error(frm(wform, family = rl_family(), data = dw),
               "conditional on every earlier trial")
  # loo() refuses one step earlier than the structure would: an elpd is
  # a posterior quantity and this is a maximum-likelihood fit. The
  # structure's `unit` string is read by frmtmb.sample's loo(), which is
  # where a sampled rw_delta() fit would meet the pointwise gap.
  expect_error(loo(fx$fit), "maximum-likelihood fit")
})

test_that("the response and its data are checked before the tape", {
  skip_unless_rl()
  fx <- rl_fixture()
  d2 <- fx$data
  d2$choice[1L] <- 2
  expect_error(frm(rl_bform, family = rl_family(), data = d2),
               "the arm chosen on each trial")
  d3 <- fx$data
  d3$trial[d3$id == levels(d3$id)[1L]][2L] <- 1
  expect_error(frm(rl_bform, family = rl_family(), data = d3),
               "unique within a subject")
  # reward() is not optional: the recursion has nothing to learn from
  expect_error(frm(bf(choice ~ condition, beta ~ 1),
                   family = rl_family(), data = fx$data),
               "reward")
})

test_that("the fixed effects recover their simulated values", {
  skip_unless_rl()
  skip_on_cran()
  set.seed(19)
  dd <- rl_simulate(rl_bandit_design(60, 150), nsim = 1, seed = 19)[[1L]]
  fit <- suppressWarnings(frm(rl_bform, family = rl_family(), data = dd))
  ci <- confint(fit)
  truth <- c(`alpha_(Intercept)` = rl_truth$b_alpha_Intercept,
             alpha_conditiontrt = rl_truth$b_alpha_conditiontrt,
             `beta_(Intercept)` = rl_truth$b_beta_Intercept)
  for (nm in names(truth)) {
    expect_gte(truth[[nm]], ci[nm, "lwr"])
    expect_lte(truth[[nm]], ci[nm, "upr"])
  }
})

# --- the Stan tier ----------------------------------------------------

test_that("the taped joint density equals a Stan program's log_prob", {
  skip_unless_rl_stan()
  fx <- rl_fixture(n_subj = 30L, n_trial = 100L, seed = 5L)
  # the reshape the map relies on: `b` is level-major, so a subject's
  # two coefficients are contiguous
  pars <- rl_stan_pars(fx$fit$obj$env$last.par.best)
  # ranef() carries a term attribute since 0.52.0, so compare the values
  expect_equal(as.vector(pars$u), as.vector(re_est(ranef(fx$fit)[[1L]])),
               tolerance = 1e-10)
  out <- rl_lp_check(fx$fit, fx$data)
  expect_lt(abs(out$const), 1e-6)
})

test_that("the Stan identity holds away from the optimum too", {
  skip_unless_rl_stan()
  fx <- rl_fixture(n_subj = 30L, n_trial = 100L, seed = 5L)
  par <- fx$fit$obj$env$last.par.best
  # a point that is nobody's optimum, so the agreement cannot be an
  # accident of both sides being stationary. The covariance parameters
  # are left alone: they ride into Stan as data.
  move <- names(par) %in% c("beta", "betad", "b")
  par[move] <- par[move] + 0.25 * cos(seq_len(sum(move)))
  rl_lp_check(fx$fit, fx$data, par = par, check_grad = FALSE)
})

# ---------------------------------------------------------------------
# The two factorization slots, and what they buy.
#
# The family's likelihood does not factorize over ROWS in the protocol's
# sense - a trial's factor reads its subject's whole history - but it
# does factorize, into one factor per trial and one product per subject.
# `loglik` used to be the only way to say so and threw the factors away.
# ---------------------------------------------------------------------

test_that("the pieces add up to the total, at three granularities", {
  skip_unless_rl()
  fx <- rl_fixture()
  fit <- fx$fit
  st <- fit$spec$responses[[1L]]$family[["structure"]]
  blk <- frame_block_of(fit$frame, "choice")
  dp <- eval_dpars(fit)[["choice"]]
  av <- fit$frame[["aterm_values"]][["choice"]]
  y <- fit$frame[["y"]][["choice"]]
  tot <- st[["loglik"]](y, dp, av, 1, blk, NULL)
  rw <- st[["loglik_row"]](y, dp, av, 1, blk, NULL)
  gp <- st[["loglik_group"]](y, dp, av, 1, blk, NULL)
  expect_length(rw, nrow(fx$data))
  expect_length(gp, nlevels(factor(fx$data$id)))
  expect_equal(sum(rw), as.numeric(tot), tolerance = 1e-12)
  expect_equal(sum(gp), as.numeric(tot), tolerance = 1e-12)
  # a group's value is its own rows' values and no others, which is the
  # property the importance correction sums on
  expect_equal(as.numeric(tapply(as.numeric(rw), blk[["group"]], sum)),
               as.numeric(gp), tolerance = 1e-12)
  # and the per-row values are the log-densities fitted() implies
  expect_equal(sum(stats::dbinom(fx$data$choice, 1L, fitted(fit)[, "Estimate"],
                                 log = TRUE)),
               sum(rw), tolerance = 1e-8)
})

test_that("the slots honor the stacking the correction imposes", {
  skip_unless_rl()
  fx <- rl_fixture()
  fit <- fx$fit
  st <- fit$spec$responses[[1L]]$family[["structure"]]
  blk <- frame_block_of(fit$frame, "choice")
  dp <- eval_dpars(fit)[["choice"]]
  av <- fit$frame[["aterm_values"]][["choice"]]
  y <- fit$frame[["y"]][["choice"]]
  gp <- as.numeric(st[["loglik_group"]](y, dp, av, 1, blk, NULL))
  rw <- as.numeric(st[["loglik_row"]](y, dp, av, 1, blk, NULL))
  # the design stacked twice is two independent copies of it, so every
  # value has to repeat rather than run one recursion over both
  rep2 <- function(v) if (length(v) == 1L) v else rep(v, 2L)
  y2 <- rep(y, 2L)
  g2 <- as.numeric(st[["loglik_group"]](y2, lapply(dp, rep2),
                                        lapply(av, rep2), 1, blk, NULL))
  r2 <- as.numeric(st[["loglik_row"]](y2, lapply(dp, rep2),
                                      lapply(av, rep2), 1, blk, NULL))
  expect_length(g2, 2L * length(gp))
  expect_equal(g2, c(gp, gp), tolerance = 1e-12)
  expect_length(r2, 2L * length(rw))
  expect_equal(r2, c(rw, rw), tolerance = 1e-12)
})

test_that("deviance residuals are the per-trial factors", {
  skip_unless_rl()
  fx <- rl_fixture()
  d <- residuals(fx$fit, type = "deviance")[, "Estimate"]
  p <- fitted(fx$fit)[, "Estimate"]
  expect_length(d, nrow(fx$data))
  # a Bernoulli trial's saturated log-density is zero, so the unit
  # deviance is -2 log p and the residuals square to the total
  expect_equal(sum(d^2), -2 * rl_reference(fx$fit, fx$data)$data,
               tolerance = 1e-8)
  expect_equal(unname(d),
               sign(fx$data$choice - p) *
                 sqrt(-2 * stats::dbinom(fx$data$choice, 1L, p, log = TRUE)),
               tolerance = 1e-8)
})

test_that("frm(importance =) corrects this family now", {
  skip_unless_rl()
  skip_on_cran()
  fx <- rl_fixture()
  # The correction verifies its own per-group pieces against the plain
  # objective at the first freeze, per group and in total, so a fit
  # that RETURNS is a fit whose stacked recursion reproduced the
  # likelihood group by group.
  fit <- suppressWarnings(
    frm(rl_bform, family = rl_family(), data = fx$data, importance = 32L))
  expect_s3_class(fit, "frmtmb_fit")
  expect_equal(fit$importance$draws, 32L)
  expect_true(is.finite(as.numeric(logLik(fit))))
  expect_true(all(fit$importance$ess > 0))
  # the grouping the family factorizes on has to be the model's own
  bad <- bf(choice | reward(pay1, pay2) ~ condition + (1 | trial),
            beta ~ 1)
  expect_error(
    frm(bad, family = rl_family(), data = fx$data, importance = 32L),
    "same partition of the rows")
})

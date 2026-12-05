# Log-density identity against brms.
#
# The claim is that frmtmb's objective is the same function of the
# parameters as the Stan program brms generates with flat priors. It is
# checked at a point, never through the two optimizers and never against
# posterior summaries: the estimand differs and any tolerance loose
# enough to pass would also hide a real divergence.
#
# Three checks, all in brms_lp_check() in helper-brms.R:
#
#   A  log_prob(sf, upars, adjust_transform = FALSE) at frmtmb's
#      estimates equals logLik(fit) plus a known constant, to
#      1e-6 * max(1, |logLik|). The only admitted constants are the flat
#      Dirichlet brms keeps on a mo() simplex and on mixture weights.
#      Any other nonzero constant is a finding, not a tolerance.
#   B  grad_log_prob at that same point has max absolute entry below
#      1e-3. This is what catches a wrong parameter map: a mistranslated
#      parameter lands off brms's optimum even when the value happens to
#      look plausible.
#   C  for random-effect models brms has no marginal likelihood, so A
#      and B run on the joint density at frmtmb's outer estimates plus
#      its conditional modes, against minus RTMB's inner objective plus
#      the map's log-Jacobian, and B is asserted on the z block only.
#
# There is no known-divergence list for numeric mismatches. The only
# admissible exemption is a design choice frmtmb states in its own
# source, recorded here with its reason, and every one is recorded by
# asserting the structural difference rather than by skipping the row.
# That list held one entry, row 3's `mo(inc) * z`, until every mo()
# TERM was given its own simplex; that row is now an identity. Four
# entries remained, over three rows: the exact `gp()` nugget (row 10a),
# brms's `ar(cov = FALSE)` likelihood (row 18d), and the esicar and
# bym2 CAR parameterizations (row 19c). esicar left that list when it
# was given the exact sum-to-zero constraint brms imposes and became
# row 19c-esicar, an identity. Row 18d left it when frmtmb implemented
# brms's cov = FALSE form and became an identity too. Row 10a left it
# when frmtmb non-centered the exact field at a relative nugget; one
# entry remains, bym2, what is left of row 19c.
#
# Stan compiles here. The whole file is opt-in, and skip_unless_brms()
# calls skip_on_cran(), so outside R CMD check BOTH are needed:
#   Sys.setenv(FRMTMB_BRMS_FIT_TESTS = "true", NOT_CRAN = "true")
# Compiled programs are cached under FRMTMB_STAN_CACHE, keyed by the
# hash of the Stan code and the rstan version, so only the first run of
# a shape pays for it. See dev/brms-likelihood-tests.md.

# ---------------------------------------------------------------------
# The translator, tested on its own before any density is compared.
# ---------------------------------------------------------------------

test_that("the translator round-trips through Stan's constraints", {
  skip_unless_brms_fit()

  set.seed(11)
  n <- 150
  dd <- data.frame(x = rnorm(n), z = rnorm(n))
  dd$y <- 1 + 0.8 * dd$x - 0.4 * dd$z +
    rnorm(n, 0, exp(0.2 + 0.3 * dd$x))
  bform <- brms::bf(y ~ x + z, sigma ~ x)
  fit <- frm(bf(y ~ x + z, sigma ~ x) + gaussian(), data = dd)

  prior <- brms_flat_prior(bform, data = dd, family = gaussian())
  code <- brms::make_stancode(bform, data = dd, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = dd, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code)

  # every parameter brms declares got a rule, and no others
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  # brms centers X inside the Stan program, so its Intercept is not the
  # intercept frmtmb reports; the generated quantity is
  #   b_Intercept = Intercept - dot_product(means_X, b)
  fe <- fixef_by_dpar(fit)
  expect_lt(abs(pars[["Intercept"]] -
                  sum(colMeans(sdat$X)[-1] * pars[["b"]]) -
                  fe$mu[["(Intercept)"]]), 1e-10)
  expect_lt(abs(pars[["Intercept_sigma"]] -
                  sum(colMeans(sdat$X_sigma)[-1] * pars[["b_sigma"]]) -
                  fe$sigma[["(Intercept)"]]), 1e-10)
})

test_that("the simplex and group-level rules round-trip", {
  skip_unless_brms_fit()
  skip_if_not_installed("lme4")

  set.seed(3)
  dm <- data.frame(inc = sample(0:3, 300, TRUE), z = rnorm(300))
  dm$y <- 1 + c(0, 1, 1.6, 2)[dm$inc + 1] + 0.3 * dm$z + rnorm(300)
  bform <- brms::bf(y ~ mo(inc) + z)
  fit <- frm(bf(y ~ mo(inc) + z) + gaussian(), data = dm)
  prior <- brms_flat_prior(bform, data = dm, family = gaussian())
  code <- brms::make_stancode(bform, data = dm, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = dm, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code)
  expect_par_roundtrip(sf, pars)
  # the simplex is frmtmb's zeta through mo_simplex()
  expect_lt(abs(sum(pars[["simo_1"]]) - 1), 1e-12)
  expect_length(pars[["simo_1"]], sdat$Jmo[[1]])
  # sigma has no linear predictor, so brms declares it on the natural
  # scale while frmtmb estimates it through the log link
  sg <- fixef_by_dpar(fit)$sigma[["(Intercept)"]]
  expect_lt(abs(log(pars[["sigma"]]) - sg),
            1e-12)

  data(sleepstudy, package = "lme4", envir = environment())
  bform2 <- brms::bf(Reaction ~ Days + (Days | Subject), sigma ~ Days)
  fit2 <- frm(bf(Reaction ~ Days + (Days | Subject), sigma ~ Days) +
                gaussian(), data = sleepstudy)
  prior2 <- brms_flat_prior(bform2, data = sleepstudy,
                            family = gaussian())
  code2 <- brms::make_stancode(bform2, data = sleepstudy,
                               family = gaussian(), prior = prior2)
  sdat2 <- brms_standata(bform2, data = sleepstudy, family = gaussian(),
                         prior = prior2)
  sf2 <- suppressMessages(rstan::sampling(brms_stan_model(code2),
                                          data = sdat2, chains = 0))
  rtab2 <- brms_ranef_table(bform2, sleepstudy, gaussian(), prior2)
  pars2 <- stan_pars_from_fit(fit2, sdat2, code2, rtab2)
  expect_par_roundtrip(sf2, pars2)

  # sd and L reproduce frmtmb's covariance, and z inverts brms's
  # r = (diag(sd) L z)^T against ranef() rather than the raw b vector,
  # whose order follows frmtmb's Zt and is not brms's
  sigma_hat <- diag(pars2[["sd_1"]]) %*% tcrossprod(pars2[["L_1"]]) %*%
    diag(pars2[["sd_1"]])
  expect_lt(max(abs(sigma_hat - unclass(varcorr_matrices(fit2))[[1]])), 1e-8)
  r <- t(diag(pars2[["sd_1"]]) %*% pars2[["L_1"]] %*% pars2[["z_1"]])
  info <- brms_group_info(rtab2, 1)
  expect_lt(max(abs(r - re_est(ranef(fit2)[[1]])[info$labels, ])), 1e-8)
  # brms's coefficient order inside a group is Intercept then Days,
  # matching standata's Z_1_1 then Z_1_2. get_prior() sorts its rows
  # alphabetically instead, which is why the order is not read there.
  expect_identical(info$coefs, c("Intercept", "Days"))
})

# ---------------------------------------------------------------------
# The model matrix. One call per row.
# ---------------------------------------------------------------------

test_that("row 1: distributional gaussian, y ~ x + z with sigma ~ x", {
  skip_unless_brms_fit()

  set.seed(11)
  n <- 150
  dd <- data.frame(x = rnorm(n), z = rnorm(n))
  dd$y <- 1 + 0.8 * dd$x - 0.4 * dd$z +
    rnorm(n, 0, exp(0.2 + 0.3 * dd$x))
  fit <- frm(bf(y ~ x + z, sigma ~ x) + gaussian(), data = dd)
  brms_lp_check(brms::bf(y ~ x + z, sigma ~ x), gaussian(), dd, fit)
})

test_that("row 2: monotonic effects, y ~ mo(inc) + z", {
  skip_unless_brms_fit()

  set.seed(3)
  dm <- data.frame(inc = sample(0:3, 300, TRUE), z = rnorm(300))
  dm$y <- 1 + c(0, 1, 1.6, 2)[dm$inc + 1] + 0.3 * dm$z + rnorm(300)
  fit <- frm(bf(y ~ mo(inc) + z) + gaussian(), data = dm)
  # the one prior the empty string cannot remove is the flat Dirichlet
  # on the simplex, whose normalizing constant is lgamma(D)
  brms_lp_check(brms::bf(y ~ mo(inc) + z), gaussian(), dm, fit,
                const = lgamma(3))
})

test_that("row 3: monotonic interaction, y ~ mo(inc):z", {
  skip_unless_brms_fit()

  set.seed(3)
  dm <- data.frame(inc = sample(0:3, 300, TRUE), z = rnorm(300))
  dm$y <- 1 + c(0, 1, 1.6, 2)[dm$inc + 1] + 0.3 * dm$z + rnorm(300)
  fit <- frm(bf(y ~ mo(inc):z) + gaussian(), data = dm)
  brms_lp_check(brms::bf(y ~ mo(inc):z), gaussian(), dm, fit,
                const = lgamma(3))
})

test_that("row 3: mo(inc) * z is the same model in both packages", {
  skip_unless_brms_fit()

  # This row used to hold the file's only exemption. frmtmb keyed the
  # simplex on the mo() VARIABLE, so mo(inc) and mo(inc):z shared one
  # shape, its model had two fewer free parameters than brms's, and no
  # parameter map could join them; the difference was asserted rather
  # than skipped. Every mo() TERM now has its own simplex, so the row
  # is an identity like every other and the exemption list is empty.
  set.seed(3)
  dm <- data.frame(inc = sample(0:3, 300, TRUE), z = rnorm(300))
  dm$y <- 1 + c(0, 1, 1.6, 2)[dm$inc + 1] + 0.3 * dm$z + rnorm(300)

  sdat <- brms_standata(brms::bf(y ~ mo(inc) * z), data = dm,
                        family = gaussian())
  expect_identical(as.integer(sdat$Imo), 2L)
  expect_identical(as.integer(sdat$Jmo), c(3L, 3L))

  fit <- frm(bf(y ~ mo(inc) * z) + gaussian(), data = dm)
  # zeta<j> is simo_<j>: two simplexes, in brms's special-term order
  expect_identical(grep("^zeta", names(fit$estimates), value = TRUE),
                   c("zeta1", "zeta2"))
  expect_true(all(c("moinc", "moinc:z") %in% names(fixef_by_dpar(fit)$mu)))
  # the admitted constant is the flat Dirichlet on EACH simplex
  brms_lp_check(brms::bf(y ~ mo(inc) * z), gaussian(), dm, fit,
                const = 2 * lgamma(3))
})

test_that("row 5: nonlinear, y ~ a * exp(-b * x) with a + b ~ 1", {
  skip_unless_brms_fit()

  set.seed(7)
  n <- 120
  dn <- data.frame(x = runif(n, 0, 3))
  dn$y <- 2.5 * exp(-0.8 * dn$x) + rnorm(n, 0, 0.15)
  fit <- frm(bf(y ~ a * exp(-b * x), a + b ~ 1, nl = TRUE) + gaussian(),
             data = dn)
  # nlpar predictors are not centered, so every column of X_a and X_b
  # belongs to b_a and b_b and there is no Intercept_a to translate
  brms_lp_check(brms::bf(y ~ a * exp(-b * x), a + b ~ 1, nl = TRUE),
                gaussian(), dn, fit)
})

test_that("row 12: ordinal families, cumulative sratio cratio acat", {
  skip_unless_brms_fit()

  # Ordinal is the one shape where the centering sign flips. brms puts
  # no intercept column in X (Kc == K), declares Intercept as the
  # ordered threshold vector, and its generated quantity is
  #   b_Intercept = Intercept + dot_product(means_X, b)
  # because the thresholds are compared to mu rather than added to it.
  #
  # It is also the one shape where frmtmb's own storage differs between
  # families: cumulative holds (tau_1, log increments) while sratio,
  # cratio and acat hold the thresholds themselves. brms_ord_thresholds()
  # carries that distinction, and these four rows are what pin it down.
  set.seed(5)
  n <- 300
  do <- data.frame(x = rnorm(n))
  do$y <- ordered(cut(0.9 * do$x + rlogis(n),
                      breaks = c(-Inf, -1, 0.5, Inf), labels = 1:3))

  brms_lp_check(brms::bf(y ~ x), brms::cumulative(), do,
                frm(bf(y ~ x) + cumulative(), data = do))
  brms_lp_check(brms::bf(y ~ x), brms::sratio(), do,
                frm(bf(y ~ x) + sratio(), data = do))
  brms_lp_check(brms::bf(y ~ x), brms::cratio(), do,
                frm(bf(y ~ x) + cratio(), data = do))
  brms_lp_check(brms::bf(y ~ x), brms::acat(), do,
                frm(bf(y ~ x) + acat(), data = do))

  # The links the registry opened. brms accepts the same roster, so
  # each of these is the SAME model in both packages and the identity
  # has to hold exactly as it does on the logit.
  #
  # cratio + cloglog is the row that matters most: frmtmb's robust
  # branch used to read its distribution function at tau - eta and lean
  # on 1 - F(-x) = F(x), which the cloglog does not satisfy. brms has
  # no such shortcut, so this row is what catches it.
  for (lk in c("probit", "cloglog", "cauchit")) {
    brms_lp_check(brms::bf(y ~ x), brms::cumulative(lk), do,
                  frm(bf(y ~ x) + cumulative(lk), data = do))
  }
  brms_lp_check(brms::bf(y ~ x), brms::sratio("cloglog"), do,
                frm(bf(y ~ x) + sratio("cloglog"), data = do))
  brms_lp_check(brms::bf(y ~ x), brms::cratio("cloglog"), do,
                frm(bf(y ~ x) + cratio("cloglog"), data = do))

  # cs(): brms declares bcs as matrix[Kcs, nthres], frmtmb keeps one
  # bcs<j> vector of length nthres per category-specific covariate
  do$z <- rnorm(n)
  brms_lp_check(brms::bf(y ~ x + cs(z)), brms::sratio(), do,
                frm(bf(y ~ x + cs(z)) + sratio(), data = do))

  # cs() on a DISCRETE predictor. brms expands it with treatment
  # contrasts, one coefficient row per dummy per threshold, so the
  # identity holds only if frmtmb builds the same columns in the same
  # order. Before 0.6x it fitted the factor's integer codes instead and
  # the translator's own column count caught it. One row per sequential
  # family, then a character column and a factor whose levels look like
  # the codes, which is the case the wrong answer was invisible in.
  do$f <- factor(sample(c("a", "b", "c"), n, TRUE))
  do$fch <- as.character(do$f)
  do$fnum <- factor(as.integer(do$f))
  for (fam in list(list(brms::sratio(), sratio()),
                   list(brms::cratio(), cratio()),
                   list(brms::acat(), acat()))) {
    brms_lp_check(brms::bf(y ~ x + cs(f)), fam[[1L]], do,
                  frm(bf(y ~ x + cs(f)) + fam[[2L]], data = do))
  }
  brms_lp_check(brms::bf(y ~ x + cs(fch)), brms::sratio(), do,
                frm(bf(y ~ x + cs(fch)) + sratio(), data = do))
  brms_lp_check(brms::bf(y ~ x + cs(fnum)), brms::sratio(), do,
                frm(bf(y ~ x + cs(fnum)) + sratio(), data = do))
  # two cs() terms of different widths, to pin the column ORDER: brms
  # builds `~ f + z`, so the factor's dummies come before z
  brms_lp_check(brms::bf(y ~ cs(f) + cs(z)), brms::sratio(), do,
                frm(bf(y ~ cs(f) + cs(z)) + sratio(), data = do))
})

test_that("row 13: categorical(y ~ x)", {
  skip_unless_brms_fit()

  set.seed(31)
  n <- 300
  dc <- data.frame(x = rnorm(n))
  p <- cbind(1, exp(0.3 + 0.5 * dc$x), exp(-0.2 + 0.9 * dc$x))
  p <- p / rowSums(p)
  dc$y <- factor(apply(p, 1, function(pr) sample(1:3, 1, prob = pr)))
  fit <- frm(bf(y ~ x) + categorical(), data = dc)
  brms_lp_check(brms::bf(y ~ x), brms::categorical(), dc, fit)
})

test_that("row 14: censoring and known standard errors", {
  skip_unless_brms_fit()

  set.seed(11)
  n <- 150
  dd <- data.frame(x = rnorm(n), z = rnorm(n))
  dd$y <- 1 + 0.8 * dd$x - 0.4 * dd$z +
    rnorm(n, 0, exp(0.2 + 0.3 * dd$x))
  dd$cens <- sample(c(0L, 1L), n, TRUE, prob = c(0.8, 0.2))
  dd$s <- runif(n, 0.5, 1.5)

  fit_c <- frm(bf(y | cens(cens) ~ x) + gaussian(), data = dd)
  brms_lp_check(brms::bf(y | cens(cens) ~ x), gaussian(), dd, fit_c)

  fit_s <- frm(bf(y | se(s) ~ x) + gaussian(), data = dd)
  brms_lp_check(brms::bf(y | se(s) ~ x), gaussian(), dd, fit_s)
})

test_that("row 15: binomial with trials(n)", {
  skip_unless_brms_fit()

  set.seed(9)
  n <- 200
  db <- data.frame(x = rnorm(n), n = sample(3:12, n, TRUE))
  db$y <- rbinom(n, db$n, plogis(0.3 + 0.7 * db$x))
  fit <- frm(bf(y | trials(n) ~ x) + binomial(), data = db)
  brms_lp_check(brms::bf(y | trials(n) ~ x), binomial(), db, fit)
})

test_that("row 16: zero-inflated poisson with zi ~ x", {
  skip_unless_brms_fit()

  set.seed(13)
  n <- 300
  dz <- data.frame(x = rnorm(n))
  dz$y <- ifelse(rbinom(n, 1, plogis(-0.5 + 0.3 * dz$x)), 0L,
                 rpois(n, exp(0.6 + 0.4 * dz$x)))
  fit <- frm(bf(y ~ x, zi ~ x) + zero_inflated_poisson(), data = dz)
  brms_lp_check(brms::bf(y ~ x, zi ~ x),
                brms::zero_inflated_poisson(), dz, fit)
})

test_that("row 16b: hurdle negative binomial with hu ~ x", {
  skip_unless_brms_fit()

  # the positive part drawn above the NB zero, so every zero is the
  # hurdle's; shape has no predictor and takes the natural-scale rule
  set.seed(13)
  n <- 300
  dh <- data.frame(x = rnorm(n))
  mu <- exp(0.6 + 0.4 * dh$x)
  p0 <- stats::dnbinom(0, size = 1.5, mu = mu)
  yp <- pmax(stats::qnbinom(p0 + runif(n) * (1 - p0), size = 1.5,
                            mu = mu), 1)
  dh$y <- ifelse(runif(n) < plogis(-0.5 + 0.3 * dh$x), 0L,
                 as.integer(yp))
  fit <- frm(bf(y ~ x, hu ~ x) + hurdle_negbinomial(), data = dh)
  brms_lp_check(brms::bf(y ~ x, hu ~ x), brms::hurdle_negbinomial(), dh,
                fit)
})

test_that("row 16c: zero-one-inflated beta with zoi ~ x", {
  skip_unless_brms_fit()

  # phi and coi have no predictor. Check B reads the gradient at
  # frmtmb's optimum, where nlminb stops at 7.6e-4 on this seed, inside
  # the 1e-3 bound frm()'s own grad_tol also uses. Three Newton steps
  # from there take it to 1.9e-14 and move no parameter by more than
  # 6.0e-6, so the point is brms's optimum to that precision.
  set.seed(14)
  n <- 300
  dz <- data.frame(x = rnorm(n))
  mu <- plogis(-0.2 + 0.5 * dz$x)
  zoi <- plogis(-1 + 0.6 * dz$x)
  dz$y <- ifelse(runif(n) < zoi, as.numeric(runif(n) < 0.4),
                 stats::rbeta(n, mu * 5, (1 - mu) * 5))
  fit <- frm(bf(y ~ x, zoi ~ x) + zero_one_inflated_beta(), data = dz)
  brms_lp_check(brms::bf(y ~ x, zoi ~ x), brms::zero_one_inflated_beta(),
                dz, fit)
})

# Rows 16d to 16g fit to a gradient of 1e-6 rather than frm()'s default
# 1e-3, so that check B reads brms's gradient at an optimum and not at
# wherever nlminb stopped: row 16e's seed stopped at 8.9e-4, inside
# check B's 1e-3 by a margin a platform could eat (dev/fams2-findings.md).
lp_tight <- frmtmb_control(grad_tol = 1e-6, restarts = 3)

test_that("row 16d: extended-support beta with kappa ~ x", {
  skip_unless_brms_fit()

  # rows at 0 and at 1 both, so the two incomplete-beta ends are in the
  # sum; phi has no predictor and takes the natural-scale rule
  set.seed(15)
  n <- 300
  dx <- data.frame(x = rnorm(n))
  mu <- plogis(0.2 + 0.6 * dx$x)
  kap <- exp(-1.8 + 0.4 * dx$x)
  z <- stats::rbeta(n, mu * 6, (1 - mu) * 6)
  dx$y <- pmin(pmax((1 + 2 * kap) * z - kap, 0), 1)
  expect_gt(sum(dx$y == 0), 0)
  expect_gt(sum(dx$y == 1), 0)
  fit <- frm(bf(y ~ x, kappa ~ x), family = xbeta(), data = dx,
             control = lp_tight)
  brms_lp_check(brms::bf(y ~ x, kappa ~ x), brms::xbeta(), dx, fit)
})

test_that("row 16e: zero-inflated beta-binomial with zi ~ x", {
  skip_unless_brms_fit()

  set.seed(16)
  n <- 300
  db <- data.frame(x = rnorm(n), tr = sample(5:15, n, TRUE))
  mu <- plogis(-0.3 + 0.5 * db$x)
  yb <- stats::rbinom(n, db$tr, stats::rbeta(n, mu * 4, (1 - mu) * 4))
  db$y <- ifelse(runif(n) < plogis(-1 + 0.4 * db$x), 0L, yb)
  fit <- frm(bf(y | trials(tr) ~ x, zi ~ x),
             family = zero_inflated_beta_binomial(), data = db,
             control = lp_tight)
  brms_lp_check(brms::bf(y | trials(tr) ~ x, zi ~ x),
                brms::zero_inflated_beta_binomial(), db, fit)
})

# hurdle_cumulative data: 0 is the hurdle, 1..4 a logistic cumulative
# model on x. brms takes its ordered_logistic path under the logit link
# with disc held at 1, and its generic hurdle_cumulative_<link>_lpmf
# otherwise.
hurdle_cum_data <- function(seed) {
  set.seed(seed)
  n <- 300
  d <- data.frame(x = rnorm(n))
  u <- stats::rlogis(n) + 0.8 * d$x
  yc <- 1L + (u > -1) + (u > 0.3) + (u > 1.5)
  d$y <- ifelse(runif(n) < plogis(-0.6 + 0.5 * d$x), 0L, yc)
  d
}

test_that("row 16f: hurdle cumulative with hu ~ x", {
  skip_unless_brms_fit()

  dc <- hurdle_cum_data(17)
  fit <- frm(bf(y ~ x, hu ~ x), family = hurdle_cumulative(), data = dc,
             control = lp_tight)
  brms_lp_check(brms::bf(y ~ x, hu ~ x), brms::hurdle_cumulative(), dc,
                fit)
})

test_that("row 16g: hurdle cumulative, probit, with disc ~ 0 + x", {
  skip_unless_brms_fit()

  # disc is modeled without an intercept, because the likelihood cannot
  # tell an intercept there apart from the scale of the thresholds; hu
  # takes the natural-scale rule. The logit link is not used here: with
  # disc modeled, brms 2.23.0's generic logit density reads
  # thres[nthres + 1] on the top category, and Stan stops with "index out
  # of range" (dev/fams2-brms-hc-bug.R).
  dc <- hurdle_cum_data(18)
  fit <- frm(bf(y ~ x, disc ~ 0 + x),
             family = hurdle_cumulative("probit"), data = dc,
             control = lp_tight)
  brms_lp_check(brms::bf(y ~ x, disc ~ 0 + x),
                brms::hurdle_cumulative("probit"), dc, fit)
})

# Rows 16h and 16i: brms 2.24.0's ordered beta (brms#1852), on data with
# rows at 0, at 1 and between. xi and kappa without a predictor take the
# natural-scale rule; with one they are ordinary linear predictors.
ordbeta_lp_data <- function(seed, n = 300, ngrp = 0) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n),
                  g = factor(rep(seq_len(max(ngrp, 1)), length.out = n)))
  u <- if (ngrp > 0) rnorm(ngrp, 0, 0.5)[d$g] else 0
  mu <- plogis(0.2 + 0.6 * d$x + u)
  phi <- exp(1.6 + 0.3 * d$x)
  m <- qlogis(mu)
  v <- runif(n)
  d$y <- ifelse(v < plogis(-1.8 - m), 0,
                ifelse(v >= plogis(1.4 - m), 1,
                       stats::rbeta(n, mu * phi, (1 - mu) * phi)))
  d
}

test_that("row 16h: ordered beta with phi ~ x", {
  skip_unless_brms_fit()
  skip_if_not_installed("brms", "2.24.0")

  d <- ordbeta_lp_data(19)
  expect_gt(sum(d$y == 0), 0)
  expect_gt(sum(d$y == 1), 0)
  fit <- frm(bf(y ~ x, phi ~ x), family = ordbeta(), data = d,
             control = lp_tight)
  brms_lp_check(brms::bf(y ~ x, phi ~ x), brms::ordbeta(), d, fit)
})

test_that("row 16i: ordered beta, probit, with (1 | g) and kappa ~ x", {
  skip_unless_brms_fit()
  skip_if_not_installed("brms", "2.24.0")

  d <- ordbeta_lp_data(20, ngrp = 20)
  fit <- frm(bf(y ~ x + (1 | g), kappa ~ x), family = ordbeta("probit"),
             data = d)
  brms_lp_check(brms::bf(y ~ x + (1 | g), kappa ~ x),
                brms::ordbeta("probit"), d, fit, joint = TRUE)
})

# Rows 12e to 12g: brms's discrimination `disc` and its threshold
# structures on the ordinal families (dev/ordinal-findings.md). The data
# put a covariate z on the latent scale's spread, so disc ~ 0 + z has
# something to find; disc is modeled without an intercept because the
# likelihood cannot tell one apart from the scale of the thresholds.
#
# brms 2.23.0's own program fails on two shapes, not frmtmb.
# cratio("cloglog") with a modeled disc has a NaN gradient on data with
# a row whose disc * (mu - thres_k) exceeds about 6.6 on a threshold
# below its category: exp(-exp(th)) underflows, q_k is 0 and
# log1m_exp(0) is -Inf, and that term poisons the gradient although it
# is not returned. Seed 20260930 has one such row (th = 8.75), so the
# cloglog row below runs on seed 20260931, whose largest is 4.70
# (dev/ordinal-p1-cloglog.R). cumulative(threshold = "sum_to_zero")
# under the logit link with disc held at 1 does not compile (brms passes
# the literal 0 as the thresholds of ordered_logistic_glm_lpmf), so that
# structure is checked on cumulative through another link or a modeled
# disc instead.
ord_disc_data <- function(seed, n = 300) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n),
                  g = factor(sample(c("a", "b"), n, TRUE)))
  u <- stats::rlogis(n) / exp(0.4 * d$z) + 0.8 * d$x
  d$y <- 1L + (u > -1.2) + (u > -0.2) + (u > 0.8) + (u > 1.8)
  d$yh <- ifelse(runif(n) < stats::plogis(-1 + 0.3 * d$x), 0L, d$y)
  d
}

# one row: the same formula through frmtmb's bf() and brms's, the same
# family through frmtmb's constructor and brms's
ord_lp_row <- function(forms, fam, d) {
  fit <- frm(do.call(bf, forms), family = fam, data = d, control = lp_tight)
  bfam <- do.call(getExportedValue("brms", fam$family),
                  c(list(fam[["ord_link"]][["name"]]),
                    threshold = fam[["threshold"]]))
  brms_lp_check(do.call(brms::bf, forms), bfam, d, fit)
}

test_that("row 12e: disc on every ordinal family", {
  skip_unless_brms_fit()
  d <- ord_disc_data(20260930)
  dz <- list(y ~ x, disc ~ 0 + z)
  ord_lp_row(dz, cumulative(), d)
  ord_lp_row(dz, cumulative("probit"), d)
  ord_lp_row(dz, sratio(), d)
  ord_lp_row(dz, cratio("probit"), d)
  ord_lp_row(dz, cratio("cloglog"), ord_disc_data(20260931))
  ord_lp_row(dz, acat(), d)
  # disc beside cs(), which brms subtracts from the thresholds before
  # disc scales them
  dcs <- list(y ~ x + cs(z), disc ~ 0 + x)
  ord_lp_row(dcs, sratio(), d)
  ord_lp_row(dcs, acat(), d)
  # a disc link other than the log
  fit <- frm(bf(y ~ x, disc ~ 0 + z),
             family = cumulative(link_disc = "softplus"), data = d,
             control = lp_tight)
  brms_lp_check(brms::bf(y ~ x, disc ~ 0 + z),
                brms::cumulative(link_disc = "softplus"), d, fit)
})

test_that("row 12f: equidistant and sum-to-zero thresholds", {
  skip_unless_brms_fit()
  d <- ord_disc_data(20260930)
  y1 <- list(y ~ x)
  dz <- list(y ~ x, disc ~ 0 + z)
  ord_lp_row(y1, cumulative(threshold = "equidistant"), d)
  ord_lp_row(dz, cumulative("probit", threshold = "equidistant"), d)
  ord_lp_row(list(y ~ x + cs(z)), sratio(threshold = "equidistant"), d)
  ord_lp_row(y1, cratio(threshold = "equidistant"), d)
  ord_lp_row(dz, acat(threshold = "equidistant"), d)
  ord_lp_row(dz, cumulative(threshold = "sum_to_zero"), d)
  ord_lp_row(y1, cumulative("probit", threshold = "sum_to_zero"), d)
  ord_lp_row(dz, sratio(threshold = "sum_to_zero"), d)
  ord_lp_row(y1, cratio("probit", threshold = "sum_to_zero"), d)
  ord_lp_row(list(y ~ x + cs(z)), acat(threshold = "sum_to_zero"), d)
})

test_that("row 12g: structures under thres(gr = ), and the hurdle", {
  skip_unless_brms_fit()
  d <- ord_disc_data(20260930)
  ord_lp_row(list(y | thres(gr = g) ~ x),
             cumulative(threshold = "equidistant"), d)
  ord_lp_row(list(y | thres(gr = g) ~ x, disc ~ 0 + z),
             sratio(threshold = "sum_to_zero"), d)
  ord_lp_row(list(y | thres(gr = g) ~ x, disc ~ 0 + z), acat(), d)
  fit <- frm(yh ~ x, family = hurdle_cumulative("probit",
                                                threshold = "equidistant"),
             data = d, control = lp_tight)
  brms_lp_check(brms::bf(yh ~ x),
                brms::hurdle_cumulative("probit", threshold = "equidistant"),
                d, fit)
  fit <- frm(bf(yh ~ x, hu ~ x),
             family = hurdle_cumulative(threshold = "sum_to_zero"),
             data = d, control = lp_tight)
  brms_lp_check(brms::bf(yh ~ x, hu ~ x),
                brms::hurdle_cumulative(threshold = "sum_to_zero"), d, fit)
})

test_that("row 12h: acat off the logit", {
  skip_unless_brms_fit()
  # brms reads acat off the logit in a second form, a product of
  # distribution functions times a reversed product of survivals
  # (brms:::stan_ordinal_lpmf()); each link once, beside disc, cs(), a
  # structure or grouped thresholds
  d <- ord_disc_data(20260930)
  ord_lp_row(list(y ~ x, disc ~ 0 + z), acat("probit"), d)
  ord_lp_row(list(y ~ x + cs(z)), acat("cloglog"), d)
  ord_lp_row(list(y ~ x), acat("cauchit", threshold = "equidistant"), d)
  ord_lp_row(list(y ~ x), acat("probit_approx", threshold = "sum_to_zero"),
             d)
  # softit is checked on the R side only (test-ordinal-disc-thres.R):
  # brms 2.23.0's softit helper divides a vector by a vector with `/`,
  # which the installed stanc refuses, so brms's program does not
  # compile
  ord_lp_row(list(y | thres(gr = g) ~ x, disc ~ 0 + z), acat("probit"), d)
})

test_that("row 20: weights(w)", {
  skip_unless_brms_fit()

  # brms multiplies each observation's log density by its weight rather
  # than normalizing the weights, and so does frmtmb: the constant is
  # zero, not log of any scaling factor.
  set.seed(11)
  n <- 150
  dd <- data.frame(x = rnorm(n), z = rnorm(n))
  dd$y <- 1 + 0.8 * dd$x - 0.4 * dd$z +
    rnorm(n, 0, exp(0.2 + 0.3 * dd$x))
  dd$w <- runif(n, 0.5, 2)
  fit <- frm(bf(y | weights(w) ~ x) + gaussian(), data = dd)
  brms_lp_check(brms::bf(y | weights(w) ~ x), gaussian(), dd, fit)
})

test_that("row 21: one-predictor fits across the family roster", {
  skip_unless_brms_fit()

  # A and B only. These carry no special terms, so what they exercise is
  # the family's own log density and the natural-scale rule for a dpar
  # with no linear predictor: shape for Gamma and for negbinomial.
  set.seed(17)
  n <- 250
  d <- data.frame(x = rnorm(n))

  d$y <- rpois(n, exp(0.5 + 0.6 * d$x))
  brms_lp_check(brms::bf(y ~ x), poisson(), d,
                frm(bf(y ~ x) + poisson(), data = d))

  d$y <- rgamma(n, shape = 3, rate = 3 / exp(0.7 + 0.4 * d$x))
  brms_lp_check(brms::bf(y ~ x), Gamma(link = "log"), d,
                frm(bf(y ~ x) + Gamma(link = "log"), data = d))

  d$y <- rnbinom(n, size = 2, mu = exp(0.5 + 0.5 * d$x))
  brms_lp_check(brms::bf(y ~ x), brms::negbinomial(), d,
                frm(bf(y ~ x) + negbinomial(), data = d))

  d$y <- rbinom(n, 1, plogis(0.2 + 0.8 * d$x))
  brms_lp_check(brms::bf(y ~ x), brms::bernoulli(), d,
                frm(bf(y ~ x) + bernoulli(), data = d))
})

test_that("check C: sleepstudy joint density with (Days | Subject)", {
  skip_unless_brms_fit()
  skip_if_not_installed("lme4")
  data(sleepstudy, package = "lme4", envir = environment())

  # This shape replaces the posterior-mean comparison retired from
  # test-brms-agreement.R: the same model, checked as an identity of
  # densities instead of an inequality between two estimands.
  fit <- frm(bf(Reaction ~ Days + (Days | Subject), sigma ~ Days) +
               gaussian(), data = sleepstudy)
  brms_lp_check(brms::bf(Reaction ~ Days + (Days | Subject),
                         sigma ~ Days),
                gaussian(), sleepstudy, fit, joint = TRUE)
})

test_that("row 17: mixture(gaussian, gaussian) with theta1 ~ x", {
  skip_unless_brms_fit()

  # brms identifies the mixture by declaring ordered_Intercept, whose
  # entries ARE the component intercepts Intercept_mu1 and
  # Intercept_mu2. With a predictor on theta1 there is no simplex and
  # so no Dirichlet: brms uses softmax over the linear predictors. The
  # constant the plan admits for mixture weights belongs to the
  # simplex spelling, and for two components it is lgamma(2), which is
  # zero anyway.
  set.seed(37)
  n <- 400
  dx <- data.frame(x = rnorm(n))
  k <- rbinom(n, 1, 0.35)
  dx$y <- ifelse(k == 1, rnorm(n, 3, 1), rnorm(n, -1, 1))
  fit <- frm(bf(y ~ 1, theta1 ~ x) + mixture(gaussian(), gaussian()),
             data = dx)
  brms_lp_check(brms::bf(y ~ 1, theta1 ~ x),
                brms::mixture(gaussian(), gaussian()), dx, fit)
})

test_that("row 17b: theta2 ~ x makes component 1 the reference, as brms", {
  skip_unless_brms_fit()

  # brms holds the theta WITHOUT a formula at 0: here theta1, where
  # frmtmb held the last component at 0 and refused theta2 ~ x until
  # 0.61.0 (dev/correct-findings.md, item 6). brms's density at frmtmb's
  # estimate, and its zero gradient there, are what say the two
  # parameterize the mixing weight the same way.
  set.seed(37)
  n <- 400
  dx <- data.frame(x = rnorm(n))
  k <- rbinom(n, 1, 0.35)
  dx$y <- ifelse(k == 1, rnorm(n, 3, 1), rnorm(n, -1, 1))
  fit <- frm(bf(y ~ 1, theta2 ~ x) + mixture(gaussian(), gaussian()),
             data = dx)
  brms_lp_check(brms::bf(y ~ 1, theta2 ~ x),
                brms::mixture(gaussian(), gaussian()), dx, fit)
})

test_that("row 17c: sigma1 = \"sigma2\" equates the components' sigma", {
  skip_unless_brms_fit()

  # brms declares sigma2 alone and sets sigma1 = sigma2 in transformed
  # parameters; frmtmb's sigma1 reads sigma2's coefficient. theta1 ~ x
  # keeps the weights off the simplex, as in row 17.
  set.seed(11)
  n <- 300
  dx <- data.frame(x = rnorm(n))
  k <- rbinom(n, 1, 0.4)
  dx$y <- ifelse(k == 1, rnorm(n, 3 + 0.5 * dx$x, 1), rnorm(n, -1, 1))
  fit <- frm(bf(y ~ x, sigma1 = "sigma2", theta1 ~ x) +
               mixture(gaussian(), gaussian()), data = dx)
  code <- brms::make_stancode(brms::bf(y ~ x, sigma1 = "sigma2",
                                       theta1 ~ x),
                              data = dx,
                              family = brms::mixture(gaussian(), gaussian()))
  expect_false("sigma1" %in% brms_stan_par_names(code))
  expect_true("sigma2" %in% brms_stan_par_names(code))
  brms_lp_check(brms::bf(y ~ x, sigma1 = "sigma2", theta1 ~ x),
                brms::mixture(gaussian(), gaussian()), dx, fit)
})

test_that("row 24: cmc = FALSE on a population- and a group-level term", {
  skip_unless_brms_fit()

  set.seed(5)
  d3 <- data.frame(g = factor(rep(c("a", "b", "c"), 80)),
                   h = factor(rep(1:16, each = 15)))
  u <- matrix(rnorm(32), 16, 2)
  d3$y <- rnorm(240, as.numeric(d3$g), 0.5) +
    (d3$g == "b") * u[d3$h, 1] + (d3$g == "c") * u[d3$h, 2]
  fit <- frm(bf(y ~ 0 + g + (0 + g | h), cmc = FALSE), data = d3)
  brms_lp_check(brms::bf(y ~ 0 + g + (0 + g | h), cmc = FALSE),
                gaussian(), d3, fit, joint = TRUE)
})

test_that("row 25: y ~ . expands against the data as in brms", {
  skip_unless_brms_fit()

  set.seed(6)
  dd <- data.frame(x1 = rnorm(80), x2 = rnorm(80), f = gl(4, 20))
  dd$y <- 1 + 0.5 * dd$x1 - 0.3 * dd$x2 + as.numeric(dd$f) / 4 +
    rnorm(80)
  fit <- frm(bf(y ~ ., sigma ~ x1), data = dd)
  brms_lp_check(brms::bf(y ~ ., sigma ~ x1), gaussian(), dd, fit)
})

test_that("row 26: a list of families, one per response", {
  skip_unless_brms_fit()

  set.seed(8)
  dd <- data.frame(x = rnorm(60))
  dd$y1 <- rnorm(60, 1 + 0.5 * dd$x)
  dd$y2 <- rpois(60, exp(0.3 + 0.2 * dd$x))
  fams <- list(gaussian(), poisson())
  fit <- frm(bf(y1 ~ x) + bf(y2 ~ x), data = dd, family = fams)
  brms_lp_check(brms::bf(y1 ~ x) + brms::bf(y2 ~ x) +
                  brms::set_rescor(FALSE), fams, dd, fit)
})

test_that("check C: row 7, (1 | q | g) merged across mu and sigma", {
  skip_unless_brms_fit()
  skip_if_not_installed("MASS")

  # The hardest group-level shape. brms merges the two dpars' effects
  # into one block of M_1 = 2 correlated coefficients, and frmtmb names
  # the columns "y.mu:(Intercept)" and "y.sigma:(Intercept)" because the
  # bare coefficient name now appears once per linear predictor.
  set.seed(43)
  ng <- 30
  nper <- 12
  n <- ng * nper
  gg <- factor(rep(seq_len(ng), each = nper))
  u <- MASS::mvrnorm(ng, c(0, 0), matrix(c(0.6, 0.25, 0.25, 0.3), 2))
  dd <- data.frame(x = rnorm(n), g = gg)
  dd$y <- 1 + 0.8 * dd$x + u[gg, 1] +
    rnorm(n, 0, exp(0.2 + 0.3 * dd$x + u[gg, 2]))
  fit <- frm(bf(y ~ x + (1 | q | g), sigma ~ x + (1 | q | g)) +
               gaussian(), data = dd)
  brms_lp_check(brms::bf(y ~ x + (1 | q | g), sigma ~ x + (1 | q | g)),
                gaussian(), dd, fit, joint = TRUE)
})

test_that("check C: row 3's (1 | g) variant, monotonic interaction", {
  skip_unless_brms_fit()

  # The plan's C extension of row 3, in the spelling the two packages
  # agree on. The admitted Dirichlet survives into the joint density
  # unchanged, because it sits on the simplex and not on the effects.
  set.seed(3)
  dm <- data.frame(inc = sample(0:3, 300, TRUE), z = rnorm(300),
                   g = factor(rep(1:20, 15)))
  dm$y <- 1 + c(0, 1, 1.6, 2)[dm$inc + 1] + 0.3 * dm$z + rnorm(300)
  # the interaction's simplex has a weight at 0, so its coordinate has
  # no standard error, on every platform since the check asks tier 3
  # first (lane setier)
  fit <- allow_warnings(
    frm(bf(y ~ mo(inc):z + (1 | g)) + gaussian(), data = dm),
    "Standard errors are not available")
  brms_lp_check(brms::bf(y ~ mo(inc):z + (1 | g)), gaussian(), dm, fit,
                joint = TRUE, const = lgamma(3))
})

test_that("check C: row 16's (1 | g) variant, zero-inflated poisson", {
  skip_unless_brms_fit()

  # The plan's C extension of row 16. A single-coefficient group has no
  # correlation matrix, so brms declares sd_1 and z_1 and no L_1, and
  # the log-Jacobian is n_levels * sum(log(sd)) alone.
  set.seed(13)
  n <- 300
  dz <- data.frame(x = rnorm(n), g = factor(rep(1:20, 15)))
  dz$y <- ifelse(rbinom(n, 1, plogis(-0.5 + 0.3 * dz$x)), 0L,
                 rpois(n, exp(0.6 + 0.4 * dz$x)))
  fit <- frm(bf(y ~ x + (1 | g), zi ~ x) + zero_inflated_poisson(),
             data = dz)
  brms_lp_check(brms::bf(y ~ x + (1 | g), zi ~ x),
                brms::zero_inflated_poisson(), dz, fit, joint = TRUE)
})

# ---------------------------------------------------------------------
# Multivariate responses. brms's suffix and frmtmb's prefix are the same
# name in the opposite order: brms declares sigma_y1 where frmtmb keys
# y1_sigma, and family(fit)$links is empty for a multivariate fit
# because each response carries its own family.
# ---------------------------------------------------------------------

# Two correlated responses on 20 groups, with the second built from the
# first so that the residual correlation is not zero and Lrescor is
# actually identified.
brms_mv_data <- function() {
  set.seed(21)
  n <- 120
  dd <- data.frame(x = rnorm(n), g = factor(rep(1:20, 6)))
  u <- matrix(rnorm(40, 0, 0.7), 20, 2)
  dd$y1 <- 1 + 0.8 * dd$x + u[dd$g, 1] + rnorm(n, 0, 0.9)
  dd$y2 <- -0.5 + 0.4 * dd$x + u[dd$g, 2] + rnorm(n, 0, 0.6) +
    0.5 * dd$y1
  dd
}

test_that("row 8: mvbf(y1 ~ x, y2 ~ x) with set_rescor(TRUE)", {
  skip_unless_brms_fit()

  dd <- brms_mv_data()
  bform <- brms::mvbf(brms::bf(y1 ~ x), brms::bf(y2 ~ x)) +
    brms::set_rescor(TRUE)
  fit <- frm(mvbf(bf(y1 ~ x), bf(y2 ~ x)) + set_rescor(TRUE), data = dd,
             family = gaussian())

  prior <- brms_flat_prior(bform, data = dd, family = gaussian())
  code <- brms::make_stancode(bform, data = dd, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = dd, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  # the two spellings of one name: brms's b_y1 is frmtmb's y1_mu, and
  # brms's sigma_y1 is frmtmb's y1_sigma on the natural scale
  fe <- fixef_by_dpar(fit)
  expect_lt(abs(pars[["b_y1"]][[1]] - fe$y1_mu[["x"]]), 1e-12)
  expect_lt(abs(log(pars[["sigma_y1"]]) - fe$y1_sigma[["(Intercept)"]]),
            1e-12)
  expect_lt(abs(log(pars[["sigma_y2"]]) - fe$y2_sigma[["(Intercept)"]]),
            1e-12)
  # Lrescor is the Cholesky factor of frmtmb's residual correlation, in
  # brms's response order rather than alphabetically
  expect_identical(brms_resp_order(sdat), c("y1", "y2"))
  expect_lt(max(abs(tcrossprod(pars[["Lrescor"]]) -
                      unname(rescor_matrix(fit)))), 1e-10)
  expect_true(all(pars[["Lrescor"]][upper.tri(pars[["Lrescor"]])] == 0))

  brms_lp_check(bform, gaussian(), dd, fit)
})

test_that("check C: row 9, multivariate with (1 | p | g) in both", {
  skip_unless_brms_fit()

  # The group-level block spans two RESPONSES rather than two dpars, so
  # frmtmb repeats the coefficient name once per response and names the
  # columns "y1.mu:(Intercept)" and "y2.mu:(Intercept)". Row 7's dpar
  # fallback cannot separate those two, which is why brms_frm_coef()
  # takes the response as well.
  dd <- brms_mv_data()
  bform <- brms::mvbf(brms::bf(y1 ~ x + (1 | p | g)),
                      brms::bf(y2 ~ x + (1 | p | g))) +
    brms::set_rescor(TRUE)
  fit <- frm(mvbf(bf(y1 ~ x + (1 | p | g)), bf(y2 ~ x + (1 | p | g))) +
               set_rescor(TRUE), data = dd, family = gaussian())

  prior <- brms_flat_prior(bform, data = dd, family = gaussian())
  code <- brms::make_stancode(bform, data = dd, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = dd, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  rtab <- brms_ranef_table(bform, dd, gaussian(), prior)
  pars <- stan_pars_from_fit(fit, sdat, code, rtab)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  # the merged block is one brms id carrying both responses, and the
  # ranef table is where the response of each row comes from
  info <- brms_group_info(rtab, 1)
  expect_identical(info$coefs, c("Intercept", "Intercept"))
  expect_identical(info$resps, c("y1", "y2"))
  expect_identical(as.integer(sdat$M_1), 2L)
  sigma_hat <- diag(pars[["sd_1"]]) %*% tcrossprod(pars[["L_1"]]) %*%
    diag(pars[["sd_1"]])
  expect_lt(max(abs(sigma_hat - unclass(varcorr_matrices(fit))[[1]])), 1e-8)

  brms_lp_check(bform, gaussian(), dd, fit, joint = TRUE)
})

test_that("check C: row 4, mi() imputation and mi(sdx) measurement error", {
  skip_unless_brms_fit()

  # Two latent blocks in one model: y is missing for 30 rows, which brms
  # declares as Ymi_y, and x is observed with a known measurement SD, so
  # every one of its 200 values is latent and brms declares Yl_x. frmtmb
  # keeps both in one `miss` vector and integrates it out, which makes
  # this a joint-density row: logLik(fit) is already marginal.
  set.seed(71)
  n <- 200
  z <- rnorm(n)
  x <- rnorm(n, 0.5 + 0.8 * z, 0.7)
  y <- rnorm(n, 1 + 0.6 * x + 0.3 * z, 0.9)
  ym <- y
  ym[sort(sample(n, 30))] <- NA
  d4 <- data.frame(y = ym, x = x, z = z, sdx = runif(n, 0.2, 0.5))

  bform <- brms::bf(y | mi() ~ mi(x) + z) + brms::bf(x | mi(sdx) ~ z) +
    brms::set_rescor(FALSE)
  fit <- frm(bf(y | mi() ~ mi(x) + z) + gaussian() +
               bf(x | mi(sdx) ~ z) + gaussian(), data = d4)

  prior <- brms_flat_prior(bform, data = d4, family = gaussian())
  code <- brms::make_stancode(bform, data = d4, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = d4, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  # the imputed block covers exactly the missing rows, and no density reads
  # them, so they have left frm()'s objective; the latent block covers every
  # row, and it is frmtmb's `miss`
  expect_identical(as.integer(sdat$Jmi_y), which(is.na(d4$y)))
  expect_length(pars[["Ymi_y"]], 30L)
  expect_identical(fit$frame$mi_map$y$unread, which(is.na(d4$y)))
  expect_length(pars[["Yl_x"]], n)
  expect_length(fit$estimates[["miss"]], n)
  expect_lt(max(abs(pars[["Yl_x"]] - fit$estimates[["miss"]])), 1e-12)
  # mi(x) is a special term, so its coefficient is bsp_y and not a
  # column of X_y
  expect_lt(abs(pars[["bsp_y"]][[1]] - fixef_by_dpar(fit)$y_mu[["mix"]]), 1e-12)

  brms_lp_check(bform, gaussian(), d4, fit, joint = TRUE)
})

test_that("check C: row 23, me() noise-free terms", {
  skip_unless_brms_fit()

  # brms samples the standardized latent values zme and builds
  # Xme = meanme + sdme * L * zme; frmtmb keeps Xme itself as the inner
  # vector, so each shape is a joint-density row whose log-Jacobian is
  # that linear map's. Three shapes: two correlated terms and their
  # interaction (zme is a matrix and Lme a Cholesky factor), a me() in
  # a dpar formula, and two uncorrelated groups, one of them one latent
  # value per level of g (Jme_2). dev/me-brms-lp.R prints the numbers.
  set.seed(23)
  n <- 80
  tx <- rnorm(n, 1, 0.8)
  tz <- 0.5 * tx + rnorm(n, 0, 0.7)
  d <- data.frame(x = tx + rnorm(n, 0, 0.3), sx = runif(n, 0.2, 0.4),
                  z = tz + rnorm(n, 0, 0.3), sz = 0.3, w = rnorm(n),
                  g = factor(rep(1:16, each = 5)))
  d$y <- 2 + 0.7 * tx - 0.4 * tz + 0.2 * d$w + rnorm(n, 0, 0.5)
  d$xg <- rep(rnorm(16), each = 5)
  d$sxg <- rep(runif(16, 0.2, 0.4), each = 5)
  cases <- list(
    list(brm = brms::bf(y ~ me(x, sx) * me(z, sz) + w),
         frm = bf(y ~ me(x, sx) * me(z, sz) + w)),
    list(brm = brms::bf(y ~ w, sigma ~ me(x, sx)),
         frm = bf(y ~ w, sigma ~ me(x, sx))),
    list(brm = brms::bf(y ~ me(x, sx) + me(xg, sxg, gr = g)),
         frm = bf(y ~ me(x, sx) + me(xg, sxg, gr = g))))
  for (cs in cases) {
    fit <- frm(cs$frm + gaussian(), data = d)
    with_brms_me(function() {
      brms_lp_check(cs$brm, gaussian(), d, fit, joint = TRUE)
    })
  }
})

test_that("check C: row 23b, me() with priors on meanme, sdme and corme", {
  skip_unless_brms_fit()
  # every class carries a proper prior on both sides, so frm()'s MAP
  # objective is the posterior in frmtmb's coordinates and brms's
  # log_prob (adjust_transform = TRUE) the same posterior in Stan's; the
  # two differ by the log-Jacobian of the map between them and a
  # constant (helper-me-lp.R). Four points each, the mode and three
  # around it, value and gradient: one me(), two me(gr = g) with a
  # group's corme prior and coefficient-specific meanme and sdme
  # priors, and me() beside (1 | h). dev/meme-l1.R prints the numbers
  for (cs in me_lp_cases()) {
    r <- me_lp_points(cs, npts = 4, seed = 23)
    expect_lt(r$spread, 1e-8, label = cs$label)
    expect_lt(r$grad_rel, 1e-6, label = cs$label)
    expect_lt(r$L_err, 1e-8, label = cs$label)
    # the constant is brms's lccdf normalization of each half-Student-t,
    # log(2) apiece, which frmtmb leaves out as it does for class "sd"
    k <- -mean(r$table[, "const"]) / log(2)
    expect_lt(abs(k - round(k)), 1e-8, label = cs$label)
  }
})

test_that("check C: row 6, nonlinear with a ~ 1 + (1 | g)", {
  skip_unless_brms_fit()

  # Nothing in the map is new here: the nlpar rules come from row 5 and
  # the group-level rules from the C anchors. What this row adds is the
  # two together, where brms names the coefficients b_a and b_b and puts
  # the group-level block under the nlpar rather than under a dpar.
  set.seed(7)
  n <- 180
  d6 <- data.frame(x = runif(n, 0, 3), g = factor(rep(1:20, 9)))
  ug <- rnorm(20, 0, 0.4)
  d6$y <- (2.5 + ug[d6$g]) * exp(-0.8 * d6$x) + rnorm(n, 0, 0.15)

  bform <- brms::bf(y ~ a * exp(-b * x), a ~ 1 + (1 | g), b ~ 1,
                    nl = TRUE)
  fit <- frm(bf(y ~ a * exp(-b * x), a ~ 1 + (1 | g), b ~ 1, nl = TRUE) +
               gaussian(), data = d6)

  prior <- brms_flat_prior(bform, data = d6, family = gaussian())
  code <- brms::make_stancode(bform, data = d6, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = d6, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  rtab <- brms_ranef_table(bform, d6, gaussian(), prior)
  pars <- stan_pars_from_fit(fit, sdat, code, rtab)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  # the block belongs to nlpar a; ranef() is keyed by the grouping
  # FACTOR (brms's and lme4's key) and the block label "a: 1 | g",
  # which is what says which nonlinear parameter it belongs to, rides
  # along on the matrix
  info <- brms_group_info(rtab, 1)
  expect_identical(info$nlpars, "a")
  expect_identical(names(ranef(fit)), "g")
  expect_identical(attr(ranef(fit)[[1]], "term"), "a: 1 | g")
  # nlpar predictors are not centered, so b_a carries the intercept
  # itself rather than a centered one
  expect_lt(abs(pars[["b_a"]][[1]] - fixef_by_dpar(fit)$a[["(Intercept)"]]),
            1e-12)

  brms_lp_check(bform, gaussian(), d6, fit, joint = TRUE)
})

# ---------------------------------------------------------------------
# The wiggly rows. brms standardizes every latent block it declares and
# multiplies it up inside the program, so a smooth and a GP arrive here
# as check C shapes just as a group-level effect does.
# ---------------------------------------------------------------------

brms_smooth_data <- function() {
  set.seed(19)
  n <- 200
  d <- data.frame(x = runif(n, -3, 3), z = runif(n, -2, 2))
  d$y <- sin(d$x) + 0.5 * d$z^2 + 0.4 * d$x * d$z + rnorm(n, 0, 0.4)
  d
}

test_that("check C: row 11, s(x) is a random effect with one basis", {
  skip_unless_brms_fit()

  d11 <- brms_smooth_data()
  bform <- brms::bf(y ~ s(x))
  fit <- frm(bf(y ~ s(x)) + gaussian(), data = d11)

  prior <- brms_flat_prior(bform, data = d11, family = gaussian())
  code <- brms::make_stancode(bform, data = d11, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = d11, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  # The two s() bases are the same columns: both call
  # mgcv::smoothCon() with diagonal.penalty = TRUE since the round of
  # 2026-10-05 (before, frmtmb's was a permutation of brms's). The map
  # brms_basis_map() builds is then the identity; it would refuse a
  # non-orthogonal one, which would change the i.i.d. prior.
  expect_identical(as.integer(sdat$nb_1), 1L)
  expect_length(pars[["zs_1_1"]], sdat$knots_1[[1]])
  bk <- brms_smooth_term(fit, "mu", 1)[[1]]
  amat <- brms_basis_map(sdat$Zs_1_1, brms_smooth_z(fit, "mu", bk))
  expect_lt(max(abs(crossprod(amat) - diag(ncol(amat)))), 1e-8)
  expect_lt(max(abs(amat - round(amat))), 1e-10)
  expect_lt(max(abs(rowSums(abs(amat)) - 1)), 1e-10)
  # brms builds s = sds * zs from the permuted coefficients
  expect_lt(max(abs(pars[["sds_1"]][[1]] * pars[["zs_1_1"]] -
                      as.numeric(amat %*% brms_block_b(fit, bk)))), 1e-10)
  expect_lt(abs(pars[["sds_1"]][[1]]^2 -
                  unclass(varcorr_matrices(fit))[["s(x)"]][1, 1]), 1e-10)

  # the unpenalized column is one column on both sides, in the same
  # direction on a different scale, so `bs` is frmtmb's coefficient
  # times that ratio. It carries no prior, so the scale is free.
  expect_identical(as.integer(sdat$Ks), 1L)
  xb <- as.numeric(sdat$Xs)
  xf <- as.matrix(brms_lp_of(fit, "mu")$X)[, "s(x).fx1"]
  expect_lt(max(abs(xf / xb - xf[[1]] / xb[[1]])), 1e-10)
  expect_lt(abs(pars[["bs"]][[1]] - fixef_by_dpar(fit)$mu[["s(x).fx1"]] *
                  (xf[[1]] / xb[[1]])), 1e-10)

  brms_lp_check(bform, gaussian(), d11, fit, joint = TRUE)
})

test_that("check C: row 11, t2(x, z) is three bases under one term", {
  skip_unless_brms_fit()

  # The tensor product is where the per-basis indexing earns its keep:
  # brms declares one sds_1 of length nb_1 = 3 and three zs_1_<j>, while
  # frmtmb makes each basis its own block and gives all three the same
  # term label. The blocks are matched by position within the term.
  d11 <- brms_smooth_data()
  bform <- brms::bf(y ~ t2(x, z))
  fit <- frm(bf(y ~ t2(x, z)) + gaussian(), data = d11)

  prior <- brms_flat_prior(bform, data = d11, family = gaussian())
  code <- brms::make_stancode(bform, data = d11, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = d11, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  expect_identical(as.integer(sdat$nb_1), 3L)
  expect_length(pars[["sds_1"]], 3L)
  bks <- brms_smooth_term(fit, "mu", 1)
  expect_length(bks, 3L)
  expect_identical(vapply(bks, `[[`, 0, "dim"),
                   as.numeric(sdat$knots_1))
  for (j in 1:3) {
    expect_lt(max(abs(pars[["sds_1"]][[j]] * pars[[paste0("zs_1_", j)]] -
                        brms_block_b(fit, bks[[j]]))), 1e-10)
  }

  brms_lp_check(bform, gaussian(), d11, fit, joint = TRUE)
})

brms_gp_data <- function() {
  set.seed(23)
  n <- 80
  d <- data.frame(x = sort(runif(n, 0, 10)))
  d$y <- sin(d$x) + rnorm(n, 0, 0.3)
  d
}

test_that("check C: row 10, gp(x, k = 10) Hilbert-space approximation", {
  skip_unless_brms_fit()

  d10 <- brms_gp_data()
  bform <- brms::bf(y ~ gp(x, k = 10))
  # the likelihood's maximum is the basis's white limit, rising all the way
  # to it (-29.874 at 0.4 of the spacing, -29.503 there), and the fit says
  # sdgp and lscale are not determined apart (dev/gpfield-dbg7.R), with a
  # boundary message where the ridge is proved level, else the warning
  fit <- allow_gp_basis(allow_warnings(
    frm(bf(y ~ gp(x, k = 10)) + gaussian(), data = d10),
    "spacing its basis resolves"))

  prior <- brms_flat_prior(bform, data = d10, family = gaussian())
  code <- brms::make_stancode(bform, data = d10, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = d10, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit, sdat, code)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)

  # The HSGP basis is fixed data and only the coefficient SDs depend on
  # the parameters, so the map is the diagonal one: zgp is the
  # coefficient vector over the square root of brms's spectral density.
  # Both packages rescale the inputs to unit maximum distance here, so
  # lscale needs no correction, unlike the exact form below.
  bk <- brms_gp_block(fit, "mu", 1)
  expect_identical(bk[["covstruct"]], "hsgp")
  th <- fit$estimates$theta[bk$theta_idx]
  expect_lt(abs(pars[["sdgp_1"]][[1]] - exp(th[[1]])), 1e-12)
  expect_lt(abs(pars[["lscale_1"]][[1]] - exp(th[[2]])), 1e-12)
  spd <- exp(2 * th[[1]]) * sqrt(2 * pi) * exp(th[[2]]) *
    exp(-0.5 * exp(2 * th[[2]]) * as.numeric(sdat$slambda_1))
  expect_lt(max(abs(sqrt(spd) * pars[["zgp_1"]] -
                      brms_block_b(fit, bk))), 1e-8)

  brms_lp_check(bform, gaussian(), d10, fit, joint = TRUE)
})

# brms's nugget line rewritten to frmtmb's. The two programs then differ in
# nothing, so the constant and the gradient hold to this file's own tolerances.
# With brms's own line both carry the nuggets' difference, 1e-12 against
# 1e-12 * sdgp^2, which at sdgp 0.91 on this file's row 10a design is 0.015 in
# the joint and 0.63 in the inner gradient, and 1e-3 would decide on rounding
# (dev/ncgp-findings.md). Row 10a reads the own line too, with its measured
# size.
gpn_rel_line <- function(code) {
  new <- gsub("cov[n, n] += 1e-12;", "cov[n, n] += 1e-12 * square(sdgp);", code,
              fixed = TRUE)
  testthat::expect_false(identical(new, code))
  new
}

test_that("check C: row 10a, the exact gp() against brms's own program", {
  skip_unless_brms_fit()

  # Both packages hold the field as sdgp * L * z with standard normal z, so
  # the joint densities read directly. The nuggets are one number at sdgp
  # 1: brms adds an absolute 1e-12 (its gp_exp_quad() writes
  # "cov[n, n] += 1e-12"), frmtmb 1e-12 on the correlation, which is
  # 1e-12 * sdgp^2. Row 10a was an exemption through 0.78.0, when the field
  # was centered at 1e-6 and no map could relate the two.
  d10 <- brms_gp_data()
  fit <- frm(bf(y ~ gp(x)) + gaussian(), data = d10)
  bform <- brms::bf(y ~ gp(x))
  prior <- brms_flat_prior(bform, data = d10, family = gaussian())
  code <- brms::make_stancode(bform, data = d10, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = d10, family = gaussian(),
                        prior = prior)
  expect_match(code, "cov[n, n] += 1e-12", fixed = TRUE)

  bk <- brms_gp_block(fit, "mu", 1)
  expect_identical(bk[["covstruct"]], "gp")
  th <- fit$estimates$theta[bk$theta_idx]
  sdgp <- exp(th[[1]])

  # brms scales its GP coordinates to unit maximum distance and frmtmb
  # keeps the data scale, so frmtmb's length-scale is dmax times brms's.
  xg <- matrix(as.numeric(sdat$Xgp_1), ncol = as.integer(sdat$Dgp_1))
  expect_lt(abs(max(outer(xg[, 1], xg[, 1], "-")^2) - 1), 1e-10)
  pars <- stan_pars_from_fit(fit, sdat, code)
  expect_lt(abs(pars[["lscale_1"]][[1]] - exp(th[[2]]) / sdat$dmax_1),
            1e-12)
  kb <- sdgp^2 * exp(-outer(xg[, 1], xg[, 1], "-")^2 /
                       (2 * pars[["lscale_1"]][[1]]^2))
  diag(kb) <- diag(kb) + 1e-12
  kf <- brms_block_cov(fit, bk)
  # off the diagonal the two kernels are the same matrix
  expect_lt(max(abs((kb - kf)[upper.tri(kb)])), 1e-12)
  # and on it they differ by the two nuggets
  expect_lt(max(abs(diag(kf - kb) - (1e-12 * sdgp^2 - 1e-12))), 1e-15)
  # z is the parameter, so the joint needs no map
  expect_equal(attr(pars, "logJ"), 0)
  # Stan reads our z through its own factor, whose near-null pivots differ. The
  # fit reads the same to 10 digits on every BLAS and the tape's own inner
  # gradient reads 1e-13, while Stan's reads 3.2e-4 to 1.3e-3 by BLAS build.
  # On brms's own line, a kernel off by 1e-12, it reads 0.63.
  brms_lp_check(bform, gaussian(), d10, fit, joint = TRUE,
                code_fix = gpn_rel_line, tol_grad = 4 * 1.3e-3)
  # brms's own program, unedited, in the nats its nugget costs
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code), data = sdat,
                                         chains = 0))
  lp <- rstan::log_prob(sf, rstan::unconstrain_pars(sf, pars),
                        adjust_transform = FALSE)
  e <- fit$obj$env
  ours <- -as.numeric(e$f(e$last.par.best))
  expect_lt(abs(lp - ours), 1e-3 * abs(ours))
})

gpn_data <- function() {
  set.seed(20261102)
  n <- 60L
  x <- round(stats::runif(n, 0, 6), 3)
  z <- round(stats::runif(n, 0, 4), 2)
  e <- stats::rnorm(n)
  d <- data.frame(x = x, z = z,
                  f = factor(rep(c("a", "b", "c"), length.out = n)),
                  w = stats::runif(n, 0.5, 2), e = e,
                  y = sin(2 * x) + 0.3 * e)
  d$yn <- (2 + sin(z)) * exp(0.3 * d$w) + 0.2 * e
  d$xr <- rep(round(stats::runif(15L, 0, 6), 3), length.out = n)
  d$yr <- sin(2 * d$xr) + 0.3 * e
  d$ys <- stats::rnorm(n, 0, exp(-1 + sin(x)))
  d$cnt <- stats::rpois(n, exp(1 + sin(2 * x)))
  d$se <- 0.3
  d
}

test_that("check C: row 10b, exact gp() spellings on unsorted positions", {
  skip_unless_brms_fit()
  # frmtmb sorts a term's distinct positions and brms keeps first appearance,
  # and a Cholesky factor depends on the order, so the translator reads z
  # through brms's order (brms_gp_order()).
  dd <- gpn_data()
  expect_true(is.unsorted(dd$x))
  specs <- list(
    list(bf(y ~ gp(x)), brms::bf(y ~ gp(x)), gaussian()),
    list(bf(y ~ gp(x, z, iso = FALSE)), brms::bf(y ~ gp(x, z, iso = FALSE)),
         gaussian()),
    list(bf(y ~ gp(x, by = f, cmc = FALSE)),
         brms::bf(y ~ gp(x, by = f, cmc = FALSE)), gaussian()),
    list(bf(yr ~ gp(xr)), brms::bf(yr ~ gp(xr)), gaussian()),
    list(bf(yr ~ gp(xr, gr = FALSE)), brms::bf(yr ~ gp(xr, gr = FALSE)),
         gaussian()),
    list(bf(ys ~ 1, sigma ~ gp(x)), brms::bf(ys ~ 1, sigma ~ gp(x)),
         gaussian()),
    list(bf(yn ~ b1 * exp(b2 * w), b1 ~ gp(z), b2 ~ 1, nl = TRUE),
         brms::bf(yn ~ b1 * exp(b2 * w), b1 ~ gp(z), b2 ~ 1, nl = TRUE),
         gaussian()),
    list(bf(y | se(se) ~ gp(x)), brms::bf(y | se(se) ~ gp(x)), gaussian()),
    list(bf(cnt ~ gp(x)), brms::bf(cnt ~ gp(x)), poisson())
  )
  for (s in specs) {
    fit <- frm(s[[1]], family = s[[3]], data = dd)
    brms_lp_check(s[[2]], s[[3]], dd, fit, joint = TRUE,
                  code_fix = gpn_rel_line)
  }
})

test_that("check C: row 10c, the approximate gp() on unsorted positions", {
  # it has no kernel factor and no nugget, and its tape did not move
  skip_unless_brms_fit()
  dd <- gpn_data()
  # at the basis's white limit, as row 10 (dev/gpfield-dbg7.R)
  fit <- allow_gp_basis(allow_warnings(
    frm(bf(y ~ gp(x, k = 10)), family = gaussian(), data = dd),
    "spacing its basis resolves"))
  expect_identical(fit$frame$re_blocks[[1L]]$covstruct, "hsgp")
  brms_lp_check(brms::bf(y ~ gp(x, k = 10)), gaussian(), dd, fit, joint = TRUE)
})

# ---------------------------------------------------------------------
# Residual autocorrelation. brms declares these on their natural scales
# and frmtmb on unconstrained ones, and frmtmb's own autocor_natural()
# already spells the result the way brms names it.
# ---------------------------------------------------------------------

brms_ac_data <- function() {
  set.seed(29)
  ng <- 25
  nt <- 8
  n <- ng * nt
  d <- data.frame(g = factor(rep(seq_len(ng), each = nt)),
                  time = rep(seq_len(nt), ng))
  d$x <- rnorm(n)
  e <- unlist(lapply(seq_len(ng), function(i) {
    as.numeric(arima.sim(list(ar = 0.6), nt, sd = 0.6))
  }))
  d$y <- 1 + 0.7 * d$x + e
  d
}

test_that("row 18: ar(p = 1), cosy and unstr residual correlation", {
  skip_unless_brms_fit()

  d18 <- brms_ac_data()

  # ar(): the cov = TRUE spelling, which is the one both packages
  # implement. brms's cov = FALSE default is a different likelihood and
  # is the exemption asserted in the next test.
  fit_ar <- frm(bf(y ~ x + ar(time, gr = g, p = 1, cov = TRUE)) +
                  gaussian(), data = d18)
  bform <- brms::bf(y ~ x + ar(time, gr = g, p = 1, cov = TRUE))
  prior <- brms_flat_prior(bform, data = d18, family = gaussian())
  code <- brms::make_stancode(bform, data = d18, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(bform, data = d18, family = gaussian(),
                        prior = prior)
  sf <- suppressMessages(rstan::sampling(brms_stan_model(code),
                                         data = sdat, chains = 0))
  pars <- stan_pars_from_fit(fit_ar, sdat, code)
  expect_setequal(names(pars), brms_stan_par_names(code))
  expect_par_roundtrip(sf, pars)
  ac <- brms_autocor_of(fit_ar)
  expect_identical(ac$struct, "ar")
  arv <- autocor_natural(fit_ar$estimates$thetaac[ac$theta_idx],
                         ac)[["ar[1]"]]
  expect_lt(abs(pars[["ar"]][[1]] - arv), 1e-14)

  # brms's cholesky_cor_ar1() returns the Cholesky factor of
  # T / (1 - ar^2) rather than of the correlation matrix T, so what
  # multiplies it is the INNOVATION SD, and that is frmtmb's sigma too:
  # the translator hands brms frmtmb's sigma unchanged. Through frmtmb
  # 0.76.0 frmtmb's sigma was the marginal SD and the translator scaled
  # it by sqrt(1 - ar^2); with that scaling left in, check A misses by
  # 6.64 nats on this design and the gradient is 82.
  expect_match(code, "return cholesky_decompose(mat ./ (1 - ar^2));",
               fixed = TRUE)
  expect_identical(unname(pars[["sigma"]]),
                   unname(exp(fixef_by_dpar(fit_ar)$sigma[["(Intercept)"]])))
  brms_lp_check(bform, gaussian(), d18, fit_ar)

  # cosy(): brms bounds the compound-symmetry correlation on [0, 1] and
  # frmtmb on (-1/(d - 1), 1), so a negative estimate would have no brms
  # counterpart at all. This design is positively correlated.
  fit_cs <- frm(bf(y ~ x + cosy(time, gr = g)) + gaussian(), data = d18)
  expect_gt(autocor_natural(fit_cs$estimates$thetaac,
                            brms_autocor_of(fit_cs))[["cosy"]], 0)
  brms_lp_check(brms::bf(y ~ x + cosy(time, gr = g)), gaussian(), d18,
                fit_cs)

  # unstr(): brms's Lcortime is a Cholesky correlation factor and
  # frmtmb's parameterization is that factor, row-normalized, so the map
  # is the factor itself rather than a recomputed one.
  fit_un <- frm(bf(y ~ x + unstr(time, gr = g)) + gaussian(), data = d18)
  bform_un <- brms::bf(y ~ x + unstr(time, gr = g))
  prior_un <- brms_flat_prior(bform_un, data = d18, family = gaussian())
  code_un <- brms::make_stancode(bform_un, data = d18,
                                 family = gaussian(), prior = prior_un)
  sdat_un <- brms_standata(bform_un, data = d18, family = gaussian(),
                           prior = prior_un)
  sf_un <- suppressMessages(rstan::sampling(brms_stan_model(code_un),
                                            data = sdat_un, chains = 0))
  pars_un <- stan_pars_from_fit(fit_un, sdat_un, code_un)
  expect_par_roundtrip(sf_un, pars_un)
  expect_identical(dim(pars_un[["Lcortime"]]),
                   c(as.integer(sdat_un$n_unique_t),
                     as.integer(sdat_un$n_unique_t)))
  expect_lt(max(abs(rowSums(pars_un[["Lcortime"]]^2) - 1)), 1e-12)
  brms_lp_check(bform_un, gaussian(), d18, fit_un)
})

test_that("row 18e: ma(), arma() and sigma ~ x read brms's sigma", {
  skip_unless_brms_fit()
  # brms's cholesky_cor_ma1() and cholesky_cor_arma1() are covariances at
  # unit innovation variance as well, and under sigma ~ x brms's
  # normal_time_het_lpdf() scales them row by row by exp(Intercept_sigma
  # + ...), the innovation sd. frmtmb's sigma, and its sigma
  # coefficients, are those quantities, so brms's log density at frmtmb's
  # estimates, handed over unchanged, is frmtmb's logLik, and its
  # gradient is zero there. Through frmtmb 0.76.0 frmtmb's sigma was the
  # marginal sd, and this check failed on all three models.
  d18 <- brms_ac_data()
  set.seed(31)
  d18$x2 <- rnorm(nrow(d18))
  for (bf_txt in c("y ~ x + ma(time, gr = g, cov = TRUE)",
                   "y ~ x + arma(time, gr = g, cov = TRUE)")) {
    fo <- stats::as.formula(bf_txt)
    fit <- frm(bf(fo) + gaussian(), data = d18)
    brms_lp_check(brms::bf(fo), gaussian(), d18, fit)
  }
  fo <- y ~ x + ar(time, gr = g, cov = TRUE)
  fit <- frm(bf(fo, sigma ~ x2) + gaussian(), data = d18)
  brms_lp_check(brms::bf(fo, sigma ~ x2), gaussian(), d18, fit)
})

test_that("row 18f: se() beside the covariance form is brms's
           normal_time_hom_se_lpdf()", {
  skip_unless_brms_fit()
  # brms adds se^2 to the diagonal of each group's covariance, and so does
  # frmtmb since this was a refusal; sigma stays the innovation sd
  d18 <- brms_ac_data()
  set.seed(37)
  d18$s <- stats::runif(nrow(d18), 0.2, 0.6)
  for (bf_txt in c("y | se(s, sigma = TRUE) ~ x + ar(time, gr = g, cov = TRUE)",
                   "y | se(s, sigma = TRUE) ~ x + cosy(time, gr = g)")) {
    fo <- stats::as.formula(bf_txt)
    fit <- frm(bf(fo) + gaussian(), data = d18)
    brms_lp_check(brms::bf(fo), gaussian(), d18, fit)
  }
})

test_that("row 18d: brms's default cov = FALSE ARMA is an identity", {
  skip_unless_brms_fit()

  # Once an exemption: frmtmb refused the default cov = FALSE and this
  # row asserted the refusal. It is brms's likelihood now, run on
  # RAGGED groups with interior gaps and SHUFFLED rows, because brms
  # sorts by (gr, time) and counts lags in rows (its J_lag), and both
  # have to be matched rather than assumed away by a balanced design.
  d18 <- brms_ac_data()
  set.seed(31)
  d18 <- d18[-c(3, 17, 18, 40, 77, 150), ]
  d18 <- d18[sample(nrow(d18)), ]
  for (tm in c("ar(time, gr = g, p = 1)", "ma(time, gr = g, q = 1)",
               "arma(time, gr = g, p = 2, q = 1)")) {
    fo <- stats::as.formula(paste("y ~ x +", tm))
    fit <- frm(bf(fo) + gaussian(), data = d18)
    bform <- brms::bf(fo)
    prior <- brms_flat_prior(bform, data = d18, family = gaussian())
    code <- brms::make_stancode(bform, data = d18, family = gaussian(),
                                prior = prior)
    # the residual-regression program: no correlation factor, and the
    # lag bookkeeping brms builds in data_ac()
    expect_false(grepl("Lcortime", code, fixed = TRUE))
    expect_true(grepl("J_lag", code, fixed = TRUE))
    brms_lp_check(bform, gaussian(), d18, fit)
  }
})

# ---------------------------------------------------------------------
# CAR fields. brms writes both of its CAR densities unnormalized in the
# field and frmtmb keeps a proper density, so the two differ by a
# closed form in the data alone, computed here from brms's OWN standata.
# ---------------------------------------------------------------------





test_that("row 12b: an ordinal fit with mo() is the same model in both packages", {
  skip_unless_brms_fit()
  # The thresholds take the first extras slot, so the two monotonic
  # simplexes are zeta2 and zeta3 while brms calls them simo_1 and
  # simo_2; this row guards the composition of ordinal centering with
  # the by-position translation, which test-mo-terms.R checks only
  # structurally. The flat Dirichlet is admitted once per simplex.
  dd <- mo_terms_data()
  dd$yo <- as.integer(cut(dd$y, quantile(dd$y, 0:3 / 3),
                          include.lowest = TRUE))
  fit <- frm(bf(yo ~ mo(inc) * z) + cumulative(), data = dd)
  brms_lp_check(brms::bf(yo ~ mo(inc) * z), brms::cumulative(), dd, fit,
                const = 2 * lgamma(3))
})

test_that("row 22: the brms link roster on (0, 1) responses", {
  skip_unless_brms_fit()

  # A and B only. What these exercise is the link, not the family: each
  # row is the plainest possible model through one of the link names
  # brms accepts, so a divergence can only be the inverse link or its
  # log-odds.
  set.seed(17)
  n <- 250
  d <- data.frame(x = rnorm(n))
  d$y <- rbinom(n, 1, pnorm(0.2 + 0.8 * d$x))

  brms_lp_check(brms::bf(y ~ x), brms::bernoulli("probit"), d,
                frm(bf(y ~ x) + bernoulli("probit"), data = d))

  # brms's Stan program for probit_approx is Phi_approx(), the logistic
  # of 0.07056 x^3 + 1.5976 x, while brms's own R-side inv_link()
  # answers pnorm() for the same name. frmtmb reproduces the Stan form,
  # and this row is what says so: it would fail against the pnorm one.
  brms_lp_check(brms::bf(y ~ x), brms::bernoulli("probit_approx"), d,
                frm(bf(y ~ x) + bernoulli("probit_approx"), data = d))

  db <- data.frame(x = rnorm(n), nt = sample(3:12, n, TRUE))
  db$y <- rbinom(n, db$nt, pcauchy(0.3 + 0.7 * db$x))
  brms_lp_check(brms::bf(y | trials(nt) ~ x),
                brms::brmsfamily("binomial", link = "cauchit"), db,
                frm(bf(y | trials(nt) ~ x) +
                      stats::binomial(link = "cauchit"), data = db))

  dbe <- data.frame(x = rnorm(n))
  mu <- pnorm(0.2 + 0.5 * dbe$x)
  dbe$y <- rbeta(n, mu * 8, (1 - mu) * 8)
  brms_lp_check(brms::bf(y ~ x), brms::Beta("probit"), dbe,
                frm(bf(y ~ x) + Beta("probit"), data = dbe))
})

test_that("row 22: the brms link roster on positive-mean responses", {
  skip_unless_brms_fit()

  # Each response is drawn THROUGH its link, so the fit sits where the
  # link is well conditioned rather than where the identity would be
  # tested against a near-degenerate mean.
  set.seed(23)
  n <- 250

  dp <- data.frame(x = rnorm(n))
  dp$y <- rpois(n, (2 + 0.4 * pmax(pmin(dp$x, 3), -3))^2)
  brms_lp_check(brms::bf(y ~ x), stats::poisson(link = "sqrt"), dp,
                frm(bf(y ~ x) + stats::poisson(link = "sqrt"), data = dp))

  dn <- data.frame(x = rnorm(n))
  dn$y <- rnbinom(n, size = 3, mu = log1p(exp(1.5 + 0.5 * dn$x)))
  brms_lp_check(brms::bf(y ~ x), brms::negbinomial("softplus"), dn,
                frm(bf(y ~ x) + negbinomial("softplus"), data = dn))
  brms_lp_check(brms::bf(y ~ x), brms::negbinomial("squareplus"), dn,
                frm(bf(y ~ x) + negbinomial("squareplus"), data = dn))

  # `1/mu^2` is stats::inverse.gaussian()'s default link and brms
  # spells it the same way
  di <- data.frame(x = rnorm(n))
  di$eta <- 2 + 0.3 * pmax(pmin(di$x, 3), -3)
  di$y <- rgamma(n, 8, 8 * sqrt(di$eta))
  brms_lp_check(brms::bf(y ~ x), stats::inverse.gaussian(), di,
                frm(bf(y ~ x) + stats::inverse.gaussian(), data = di))
})

test_that("row 22c: brms 2.23.0 cannot compile its own softit program", {
  skip_unless_brms()

  # Not a divergence, and not a skip. brms emits BOTH softit helpers
  # with a vector / vector division, which Stan rejects. stanc stops on
  # the FORWARD helper first, at the `softit(vector)` body; the inverse
  # link is wrong the same way one function later:
  #
  #   vector softit(vector p) { return log(expm1(-p / (p - 1))); }
  #   vector inv_softit(vector y) {
  #     return log1p_exp(y) / (1 + log1p_exp(y));
  #   }
  #
  # Stan needs `./` for element-wise division of two vectors, so NO
  # brms model with this link compiles at all in 2.23.0 and there is no
  # program to check an identity against. frmtmb's softit is asserted
  # against brms's R-side inv_link() instead, in
  # test-numerical-robustness.R, where it agrees to 1.1e-16.
  #
  # This assertion is the row: when brms fixes the emitted code it
  # fails, and the identity check below it can be written for real.
  set.seed(1)
  d <- data.frame(y = rbinom(30, 1, 0.5), x = rnorm(30))
  code <- as.character(brms::stancode(
    brms::bf(y ~ x), data = d, family = brms::bernoulli(link = "softit")))
  expect_true(grepl("vector softit(vector p)", code, fixed = TRUE))
  expect_true(grepl("log(expm1(-p / (p - 1)))", code, fixed = TRUE))
  expect_true(grepl("log1p_exp(y) / (1 + log1p_exp(y))", code,
                    fixed = TRUE))
  # and neither body is the element-wise form Stan would accept. Scoped
  # to the two helper bodies: a bare "./" would also fire on an
  # unrelated elementwise division elsewhere in the program, and the
  # failure would then point at softit for no reason.
  expect_false(grepl("log(expm1(-p ./ (p - 1)))", code, fixed = TRUE))
  expect_false(grepl("log1p_exp(y) ./ (1 + log1p_exp(y))", code,
                     fixed = TRUE))
})

test_that("row 24: rate() on poisson, negbinomial and geometric", {
  skip_unless_brms_fit()

  # brms 2.23.0 writes rate(denom) as poisson_log_lpmf(Y | mu +
  # log_denom) under the log link and poisson_lpmf(Y | mu .* denom)
  # under any other, and multiplies the negative binomial's shape by
  # denom as well: neg_binomial_2_log_lpmf(Y | mu + log_denom,
  # shape .* denom), with shape 1 for geometric. Each shape below is
  # check A against that program.
  set.seed(24)
  n <- 300
  dr <- data.frame(x = rnorm(n), time = runif(n, 0.5, 4))
  dr$y <- rpois(n, exp(0.2 + 0.5 * dr$x) * dr$time)
  dr$yn <- rnbinom(n, mu = exp(0.2 + 0.5 * dr$x) * dr$time,
                   size = 2 * dr$time)

  fp <- frm(y | rate(time) ~ x, data = dr, family = poisson())
  brms_lp_check(brms::bf(y | rate(time) ~ x), poisson(), dr, fp)
  fps <- frm(y | rate(time) ~ x, data = dr, family = poisson("sqrt"))
  brms_lp_check(brms::bf(y | rate(time) ~ x), poisson("sqrt"), dr, fps)
  fn <- frm(yn | rate(time) ~ x, data = dr, family = negbinomial())
  brms_lp_check(brms::bf(yn | rate(time) ~ x), brms::negbinomial(), dr, fn)
  fns <- frm(bf(yn | rate(time) ~ x, shape ~ x), data = dr,
             family = negbinomial())
  brms_lp_check(brms::bf(yn | rate(time) ~ x, shape ~ x),
                brms::negbinomial(), dr, fns)
  fg <- frm(y | rate(time) ~ x, data = dr, family = geometric())
  brms_lp_check(brms::bf(y | rate(time) ~ x), brms::geometric(), dr, fg)
})

test_that("row 24b: rate() with cens() and with trunc()", {
  skip_unless_brms_fit()

  # brms 2.23.0 scores a censored or truncated row of a rate() model at
  # mu * denom, in the CDF as in the density; until this row the pair was
  # "untested" in frm_compat(). Right (1) and left (-1) censoring at the
  # observed count, and a window that holds every count. Check A to
  # 5.1e-13 on every shape (dev/hygiene-ratecens.R, seed 1519).
  set.seed(1519)
  n <- 300
  dr <- data.frame(x = rnorm(n), time = runif(n, 0.5, 4))
  dr$y <- rpois(n, exp(0.2 + 0.5 * dr$x) * dr$time)
  dr$yn <- rnbinom(n, mu = exp(0.2 + 0.5 * dr$x) * dr$time,
                   size = 2 * dr$time)
  dr$cc <- rep(c(0, 0, 1, -1), length.out = n)
  dr$ub <- pmax(dr$y, dr$yn) + 3L

  for (fam in list(poisson(), poisson("sqrt"))) {
    fc <- frm(y | rate(time) + cens(cc) ~ x, data = dr, family = fam)
    brms_lp_check(brms::bf(y | rate(time) + cens(cc) ~ x), fam, dr, fc)
  }
  fnc <- frm(yn | rate(time) + cens(cc) ~ x, data = dr,
             family = negbinomial())
  brms_lp_check(brms::bf(yn | rate(time) + cens(cc) ~ x),
                brms::negbinomial(), dr, fnc)
  ft <- frm(y | rate(time) + trunc(lb = 0, ub = ub) ~ x, data = dr,
            family = poisson())
  brms_lp_check(brms::bf(y | rate(time) + trunc(lb = 0, ub = ub) ~ x),
                poisson(), dr, ft)
  d1 <- dr[dr$y >= 1, ]
  ft1 <- frm(y | rate(time) + trunc(lb = 1) ~ x, data = d1,
             family = poisson())
  brms_lp_check(brms::bf(y | rate(time) + trunc(lb = 1) ~ x), poisson(),
                d1, ft1)
  fnt <- frm(yn | rate(time) + trunc(lb = 0, ub = ub) ~ x, data = dr,
             family = negbinomial())
  brms_lp_check(brms::bf(yn | rate(time) + trunc(lb = 0, ub = ub) ~ x),
                brms::negbinomial(), dr, fnt)
})

test_that("row 25: subset() in a two-response model", {
  skip_unless_brms_fit()

  # Each response on its own rows: y2 and z are NA outside y2's subset,
  # and brms keeps those rows because y1 does not use either variable.
  # The family goes into each bf(), because brms's `+ family` on a
  # multivariate formula replaces every response's family.
  set.seed(25)
  n <- 200
  d <- data.frame(x = rnorm(n), z = rnorm(n),
                  g = factor(rep(rep(letters[1:5], each = 2), n / 10)),
                  s1 = rep(c(TRUE, FALSE), n / 2),
                  s2 = c(rep(TRUE, 150), rep(FALSE, 50)))
  d$y1 <- 1 + d$x + rnorm(5, 0, 0.6)[d$g] + rnorm(n)
  d$y2 <- rpois(n, exp(0.5 - 0.3 * d$z))
  d$y2[!d$s2] <- NA
  d$z[!d$s2] <- NA

  bfs <- brms::bf(y1 | subset(s1) ~ x, family = gaussian()) +
    brms::bf(y2 | subset(s2) ~ z, family = poisson()) +
    brms::set_rescor(FALSE)
  fs <- frm(bf(y1 | subset(s1) ~ x) + gaussian() +
              bf(y2 | subset(s2) ~ z) + poisson(), data = d)
  chk <- brms_lp_check(bfs, NULL, d, fs)
  expect_identical(as.integer(chk$sdat$N_y1), sum(d$s1))
  expect_identical(as.integer(chk$sdat$N_y2), sum(d$s2))

  # check C: a group-level term on a subsetted response, whose rows
  # carry every level of g, so brms's levels and frmtmb's are one set
  bfr <- brms::bf(y1 | subset(s1) ~ x + (1 | g), family = gaussian()) +
    brms::bf(y2 | subset(s2) ~ z, family = poisson()) +
    brms::set_rescor(FALSE)
  fr <- frm(bf(y1 | subset(s1) ~ x + (1 | g)) + gaussian() +
              bf(y2 | subset(s2) ~ z) + poisson(), data = d)
  brms_lp_check(bfr, NULL, d, fr, joint = TRUE)
})

test_that("check C: row 25b, subset() with mi(x, idx = ) and index()", {
  skip_unless_brms_fit()

  # x is fitted on the odd rows only and imputed where it is missing
  # there (rows 3, 7 and 21); row 8 is outside its subset and is left
  # alone. y reads x through idx = g1, which names a row of x by its
  # index g2, brms's Yl_x[idxl_y_x_1[n]].
  set.seed(26)
  n <- 240
  dm <- data.frame(g1 = sample(seq(1, n - 1, 2), n, TRUE), g2 = seq_len(n),
                   s = rep(c(TRUE, FALSE), n / 2), w = rnorm(n))
  dm$x <- rnorm(n)
  dm$y <- 1 + 0.5 * dm$x[match(dm$g1, dm$g2)] + 0.3 * dm$w +
    rnorm(n, sd = 0.5)
  dm$x[c(3, 7, 8, 21)] <- NA
  bm <- brms::bf(y ~ mi(x, idx = g1) + w) +
    brms::bf(x | mi() + index(g2) + subset(s) ~ 1) +
    brms::set_rescor(FALSE)
  fm <- frm(bf(y ~ mi(x, idx = g1) + w) +
              bf(x | mi() + index(g2) + subset(s) ~ 1), data = dm,
            family = gaussian())
  chk <- brms_lp_check(bm, gaussian(), dm, fm, joint = TRUE)
  # the same rows are read, and the latent values are brms's Ymi_x
  expect_identical(as.integer(chk$sdat$idxl_y_x_1),
                   fm$frame$linpreds[["y.mu"]]$mi[[1]]$idxl)
  expect_identical(as.integer(chk$sdat$Jmi_x),
                   as.integer(sort(c(fm$frame$mi_map$x$rows,
                                     fm$frame$mi_map$x$unread))))
  expect_true("mixidxEQg1" %in% brms::default_prior(bm, dm)$coef)
  expect_true("y_mixidxEQg1" %in% rownames(fixef(fm)))
})

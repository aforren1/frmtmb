# frm_sample() from a formula: assemble and tape the model, stop before
# the optimizer, and hand the objective to NUTS. Also the draws-side
# parameter-name convention, which this route is born with.

skip_on_cran()

sd_data <- function(seed = 9, n = 60L, ng = 6L) {
  set.seed(seed)
  dd <- data.frame(x = stats::rnorm(n),
                   g = factor(rep(seq_len(ng), length.out = n)))
  dd$y <- stats::rnorm(n, 1 + 0.5 * dd$x +
                         stats::rnorm(ng, 0, 0.5)[dd$g], 1)
  dd
}

## ---- the unfitted object the formula route samples -------------------


## ---- sampling ---------------------------------------------------------

test_that("the formula route samples the same posterior as the fit route", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  dd <- sd_data()
  form <- bf(y ~ x + (1 | g)) + gaussian()

  fit <- frm(form, data = dd)
  # both routes default to the same brms priors, so both sample the
  # SAME posterior; the fit route only starts the chains at the mode
  ds_fit <- suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 1, iter = 1000, refresh = 0, seed = 3)))
  ds_form <- suppressWarnings(suppressMessages(
    frm_sample(form, data = dd, chains = 1, iter = 1000,
               refresh = 0, seed = 3)))
  key <- function(pl) {
    vapply(unclass(pl), function(s) {
      paste0(s$class, ":", s$dpar, ":", s$dist$kind)
    }, "")
  }
  expect_equal(key(prior_summary(ds_fit)), key(prior_summary(ds_form)))

  a <- summary(ds_fit)[, "Estimate"]
  b <- summary(ds_form)[, "Estimate"]
  expect_setequal(names(a), names(b))
  # the sharp gate: both routes taped the same density, so the two
  # objectives agree pointwise; the draws comparison below then only
  # guards the sampler wiring
  p <- fit$obj$par
  expect_equal(ds_form$fit$obj$fn(p), fit$obj$fn(p), tolerance = 1e-8)
  expect_equal(ds_form$fit$obj$fn(p + 0.1), fit$obj$fn(p + 0.1),
               tolerance = 1e-8)
  # a seeded Stan run is not platform-deterministic, and the group-sd
  # components mix slowly with 6 groups (ESS in the tens on a 500-draw
  # chain): a 1.11-sd mean gap was observed on macOS CI, so the Monte
  # Carlo band is wide by design
  if (sampler_gates_on()) {
    expect_lt(max(abs(a - b[names(a)]) /
                    pmax(summary(ds_fit)[, "Est.Error"], 1e-8)), 2)
  }

  # the whole draws surface runs off the formula-route object
  expect_s3_class(ds_form, "frmtmb_draws")
  expect_true(all(c("Estimate", "Est.Error", "Rhat") %in%
                    colnames(summary(ds_form))))
  expect_equal(nrow(fixef(ds_form)), 2L)
  # brms's VarCorr(): the group, then the residual SD
  expect_named(VarCorr(ds_form), c("g", "residual__"))
  # keyed by the GROUPING FACTOR, as brms and lme4 key it, with brms's
  # coefficient name on the third margin
  expect_named(ranef(ds_form), "g")
  expect_identical(dimnames(ranef(ds_form)[[1]])[[3L]], "Intercept")
  h <- hypothesis(ds_form, "x > 0")
  expect_s3_class(h, "frmtmb_hypothesis")
  expect_equal(dim(posterior_epred(ds_form, ndraws = 5)),
               c(5L, nrow(dd)))
  expect_equal(dim(posterior_predict(ds_form, ndraws = 5)),
               c(5L, nrow(dd)))
  expect_equal(dim(posterior_linpred(ds_form, ndraws = 5)),
               c(5L, nrow(dd)))

  # the embedded object still has no ML quantities, and says so
  expect_error(check_laplace(ds_form$fit), "needs a fitted model")
  expect_error(fixef(ds_form$fit), "needs a fitted model")
  expect_error(stats::logLik(ds_form$fit), "needs a fitted model")
})

## ---- default priors ---------------------------------------------------

# the priorlist the formula route would choose, as one string per spec,
# for comparison with brms's own default_prior() rows
def_strings <- function(form, data, family = NULL) {
  uf <- frm(form, data, family = family, dry_run = "objective")
  pl <- frmtmb.sample:::default_priors_for(uf)
  vapply(unclass(pl), function(s) {
    paste0(s$prior, "|", s$class, if (nzchar(s$dpar)) paste0(":", s$dpar))
  }, "")
}

sd_prior_data <- function() {
  set.seed(9)
  n <- 60L
  dd <- data.frame(x = stats::rnorm(n),
                   g = factor(rep(1:6, length.out = n)))
  dd$y <- stats::rnorm(n, 1 + 0.5 * dd$x, 1)
  dd$y2 <- dd$y * 10 + 100
  dd$p <- stats::rpois(n, 3)
  dd$b <- stats::rbinom(n, 1L, 0.4)
  dd$w <- stats::rlnorm(n, 1.5, 0.7)
  # counts with MEDIAN 1 and zeros present: the case that separates
  # brms's per-element zero shift from shifting the whole vector, since
  # log(1) = 0 rounds to 0 and log(1.1) = 0.0953 rounds to 0.1
  repeat {
    dd$z <- stats::rpois(n, 1.2)
    if (stats::median(dd$z) == 1 && any(dd$z == 0)) break
  }
  dd$o <- factor(cut(0.8 * dd$x + stats::rnorm(n),
                     c(-Inf, -0.5, 0.5, Inf), labels = c("a", "b", "c")),
                 ordered = TRUE)
  dd
}

test_that("the default priors are brms 2.24's, read off brms itself", {
  skip_if_not_installed("brms")
  dd <- sd_prior_data()

  # brms's own answer, reduced to the class-level rows that carry a
  # distribution. Dropped: class b, which brms leaves flat and so do we.
  # The dispersion classes (shape, phi, nu) and an ordinal model's
  # Intercept row (its thresholds) were dropped through frmtmb.sample
  # 0.19.0, which had no default there; they take brms's now. A
  # dispersion class is frmtmb's natural-scale spec, class Intercept on
  # that dpar. brms lists one sd row per dpar for a categorical family
  # where frmtmb has one shared block, so the rows are deduplicated.
  brms_def <- function(f, family) {
    p <- brms::default_prior(f, data = dd, family = family)
    p <- p[nzchar(p$prior) & p$prior != "(flat)" & p$coef == "" &
             p$group == "" & p$class != "b", ]
    cls <- ifelse(p$class %in% c("sigma", "shape", "phi", "nu"),
                  paste0("Intercept:", p$class), p$class)
    sort(unique(paste0(p$prior, "|", cls)))
  }
  cases <- list(
    list(y ~ x + (1 | g), bf(y ~ x + (1 | g)) + gaussian(), gaussian()),
    # a CORRELATED block: brms adds lkj(1) on class cor, and so do we
    list(y ~ x + (1 + x | g), bf(y ~ x + (1 + x | g)) + gaussian(),
         gaussian()),
    list(y2 ~ x + (1 | g), bf(y2 ~ x + (1 | g)) + gaussian(), gaussian()),
    list(p ~ x + (1 | g), bf(p ~ x + (1 | g)) + poisson(), poisson()),
    list(b ~ x + (1 | g), bf(b ~ x + (1 | g)) + bernoulli(),
         brms::bernoulli()),
    # zeros present, median 1: the per-element shift case
    list(z ~ x + (1 | g), bf(z ~ x + (1 | g)) + poisson(), poisson()),
    list(z ~ x + (1 | g), bf(z ~ x + (1 | g)) + negbinomial(),
         brms::negbinomial()),
    # a log-SCALE family: mu's link is spelled identity, but the
    # response is logged inside the density and brms transforms it
    list(w ~ x + (1 | g), bf(w ~ x + (1 | g)) + lognormal(),
         brms::lognormal()),
    list(w ~ x + (1 | g), bf(w ~ x + (1 | g)) + Gamma(link = "log"),
         Gamma(link = "log")),
    # a factor response: no transform, so the integer codes never reach
    # median() or mad()
    list(o ~ x + (1 | g), bf(o ~ x + (1 | g)) + cumulative(),
         brms::cumulative())
  )
  for (cs in cases) {
    expect_equal(sort(unname(def_strings(cs[[2L]], dd))),
                 brms_def(cs[[1L]], cs[[3L]]))
  }
})

test_that("the zero shift is per element and only under a log-like link", {
  dd <- sd_prior_data()
  # the case made visible: median(z) is 1 and zeros are
  # present, so shifting the WHOLE vector would give log(1.1) = 0.1
  expect_equal(stats::median(dd$z), 1)
  expect_true(any(dd$z == 0))
  expect_equal(round(stats::median(log(dd$z + 0.1)), 1L), 0.1)

  scl <- function(form) {
    frmtmb.sample:::default_prior_scale(frm(form, dd, dry_run = "objective"))
  }
  # log link: zeros only, so the location is log(median) = log(1) = 0
  expect_equal(scl(bf(z ~ x) + poisson())$location, 0)
  expect_equal(scl(bf(z ~ x) + negbinomial())$location, 0)
  # identity link never shifts, and never transforms
  s_id <- scl(bf(z ~ x) + gaussian())
  expect_equal(s_id$location, round(stats::median(dd$z), 1L))
  # a log-SCALE family transforms even though its mu link is identity
  expect_equal(scl(bf(w ~ x) + lognormal())$location,
               round(stats::median(log(dd$w)), 1L))
  expect_equal(scl(bf(w ~ x) + lognormal())$link, "log")
  # a factor response takes the untransformed fallback, so the category
  # codes never reach median() or mad()
  s_ord <- scl(bf(o ~ x) + cumulative())
  expect_equal(s_ord$location, 0)
  expect_equal(s_ord$scale, 2.5)
  expect_false(s_ord$centered)
})

test_that("brms's own conventions on slopes and on a modelled sigma hold", {
  dd <- sd_prior_data()
  # brms leaves slopes flat and so do we: no class "b" spec is produced
  pl <- frmtmb.sample:::default_priors_for(
    frm(bf(y ~ x + (1 | g)) + gaussian(), dd, dry_run = "objective"))
  expect_false("b" %in% vapply(unclass(pl), `[[`, "", "class"))

  # a sigma with its own predictor takes the plain student_t(3, 0, 2.5)
  # on the LOG scale, which is brms's own distinction
  s2 <- unclass(frmtmb.sample:::default_priors_for(
    frm(bf(y2 ~ x, sigma ~ x) + gaussian(), dd, dry_run = "objective")))
  sg <- Filter(function(s) identical(s$dpar, "sigma"), s2)[[1L]]
  expect_equal(sg$dist$scale, 2.5)
  expect_null(sg$natural)
})

test_that("every slot left flat is announced, never silently dropped", {
  dd <- sd_prior_data()
  notes <- function(form) {
    frmtmb.sample:::default_prior_notes(frm(form, dd, dry_run = "objective"))
  }
  # an ordinal model's thresholds take brms's class Intercept default,
  # so there is no gap to announce; through frmtmb.sample 0.19.0 they
  # were flat and named as one
  uf <- frm(bf(o ~ x) + cumulative(), dd, dry_run = "objective")
  cls <- vapply(unclass(frmtmb.sample:::default_priors_for(uf)), `[[`, "",
                "class")
  expect_equal(cls, "Intercept")
  expect_length(notes(bf(o ~ x) + cumulative()), 0L)
  # sum-to-zero thresholds are the gap that is left, and it is announced
  # rather than passing in silence
  ufz <- frm(bf(o ~ x) + cumulative(threshold = "sum_to_zero"), dd,
             dry_run = "objective")
  expect_null(frmtmb.sample:::default_priors_for(ufz))
  msg <- capture_messages(
    frmtmb.sample:::sample_resolve_priors(ufz, NULL))
  expect_match(paste(msg, collapse = ""), "sum_to_zero thresholds")
  expect_match(paste(msg, collapse = ""), "see ?frm_sample", fixed = TRUE)
  # an ordinal model WITH random effects gets its sd default as well
  uf2 <- frm(bf(o ~ x + (1 | g)) + cumulative(), dd,
             dry_run = "objective")
  cls <- vapply(unclass(frmtmb.sample:::default_priors_for(uf2)), `[[`, "",
                "class")
  expect_setequal(cls, c("Intercept", "sd"))

  # the dispersion parameters are no gap either
  expect_length(notes(bf(z ~ x) + negbinomial()), 0L)
  # a correlated block is no longer a gap: it gets lkj(1), brms's own
  # default, so there is nothing left to announce
  expect_length(notes(bf(y ~ x + (1 + x | g)) + gaussian()), 0L)
  expect_length(notes(bf(y ~ x + (1 | g)) + gaussian()), 0L)
  # a structure with no LKJ density still is a gap, and is named by
  # name; test-lkj.R has that case, where a toep() block is built
})

test_that("the formula route discloses its defaults and reproduces them", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  dd <- sd_data()
  form <- bf(y ~ x + (1 | g)) + gaussian()

  msg <- capture_messages(suppressWarnings(
    ds <- frm_sample(form, data = dd, chains = 1, iter = 400,
                     refresh = 0, seed = 1)))
  m <- paste(msg, collapse = "")
  expect_match(m, "default priors")
  expect_match(m, "prior = \"flat\"", fixed = TRUE)
  # one compact line per class
  expect_match(m, "\n  Intercept  ")
  expect_match(m, "\n  sd  ")
  expect_match(m, "\n  b  ")

  # prior_summary() gives back exactly what was announced
  pl <- prior_summary(ds)
  expect_s3_class(pl, "frmtmb_priorlist")
  # one line per specification, in brms's layout; the density on sigma
  # itself reads as its own class, which is what `scale=natural` said
  # in the layout before
  txt <- utils::capture.output(print(pl, show_df = FALSE))
  expect_length(txt, 3L)
  expect_true(any(grepl("^Intercept ~ student_t", txt)))
  expect_true(any(grepl("^sd ~ student_t", txt)))
  expect_true(any(grepl("^sigma ~ student_t", txt)))
  for (s in unclass(pl)) {
    expect_equal(s$dist$kind, "t")
    expect_equal(s$dist$df, 3)
  }
  # and the message is suppressible
  expect_silent(suppressWarnings(suppressMessages(
    frm_sample(form, data = dd, chains = 1, iter = 200, refresh = 0,
               seed = 1))))
})

test_that("an ordinal formula-route call announces its threshold default", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  dd <- sd_prior_data()

  # the thresholds take brms's student_t(3, 0, 2.5), and the call says so
  msg <- capture_messages(suppressWarnings(
    ds <- frm_sample(bf(o ~ x) + cumulative(), data = dd, chains = 1,
                     iter = 300, refresh = 0, seed = 6)))
  m <- paste(msg, collapse = "")
  expect_match(m, "default priors")
  expect_match(m, "Intercept +student_t[(]3, 0, 2.5[)]")
  ps <- as.data.frame(prior_summary(ds))
  expect_identical(ps$prior[ps$class == "Intercept"],
                   "student_t(3, 0, 2.5)")
  # the model still sampled, thresholds included
  expect_s3_class(ds, "frmtmb_draws")
  expect_true("b_x" %in% colnames(ds$draws))
  # stored under brms's names for the thresholds, as variables(fit) has
  expect_gt(sum(startsWith(colnames(ds$draws), "b_Intercept[")), 0L)
})

test_that("prior = 'flat' opts out and warns about propriety", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  dd <- sd_data()
  form <- bf(y ~ x + (1 | g)) + gaussian()

  w <- NULL
  msg <- capture_messages(suppressWarnings(withCallingHandlers(
    ds <- frm_sample(form, data = dd, prior = "flat", chains = 1,
                     iter = 400, refresh = 0, seed = 1),
    warning = function(x) w <<- c(w, conditionMessage(x)))))
  expect_length(grep("default priors", msg), 0L)
  expect_length(grep("flat", w), 1L)
  # brms's (flat) on the intercept, sigma and the sd, written as brms writes it
  ps <- as.data.frame(prior_summary(ds))
  expect_setequal(ps$class, c("Intercept", "sigma", "sd"))
  expect_true(all(ps$prior == ""))

  # the fit route reaches the same density through the same opt-out:
  # a seeded short run matches draw for draw
  fit <- frm(form, data = dd)
  ds_fit <- suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 1, iter = 400, refresh = 0, seed = 1,
               init = "random", prior = "flat")))
  expect_equal(unname(ds$draws), unname(ds_fit$draws))

  # a model with no variance component has nothing improper to warn about
  w2 <- NULL
  suppressWarnings(suppressMessages(withCallingHandlers(
    frm_sample(bf(y ~ x) + gaussian(), data = dd, prior = "flat",
               chains = 1, iter = 200, refresh = 0, seed = 1),
    warning = function(x) w2 <<- c(w2, conditionMessage(x)))))
  expect_length(grep("flat", w2), 0L)

  expect_error(frm_sample(bf(y ~ x) + gaussian(), data = dd,
                          prior = "weak"),
               "the string .flat.")
  expect_error(frm_sample(fit, prior = "weak"), "the string .flat.")
})

test_that("the fit route defaults to the brms priors, and flat opts out", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  dd <- sd_data()
  fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)

  # the disclosure banner is the formula route's, on the fit route
  msg <- capture_messages(suppressWarnings(
    ds <- frm_sample(fit, chains = 1, iter = 300, refresh = 0, seed = 1)))
  expect_length(grep("default priors", msg), 1L)
  cls <- vapply(unclass(prior_summary(ds)), `[[`, "", "class")
  expect_true(all(c("Intercept", "sd") %in% cls))
  # and the sd default is what makes the block eligible to non-center
  expect_equal(ds$reparam$blocks, 1L)
  expect_length(grep("stays centered", msg), 0L)

  # prior = "flat" is brms's (flat) in every slot: no banner, (flat)
  # rows in the summary, the propriety warning, and a non-centered
  # block, since flat on the sd closes the tail at sd = 0
  w <- NULL
  msg2 <- capture_messages(withCallingHandlers(
    ds2 <- frm_sample(fit, chains = 1, iter = 300, refresh = 0, seed = 1,
                      prior = "flat"),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }))
  expect_length(grep("default priors", msg2), 0L)
  expect_length(grep("flat", w), 1L)
  expect_true(all(as.data.frame(prior_summary(ds2))$prior == ""))
  expect_equal(ds2$reparam$blocks, 1L)
  expect_length(grep("stays centered", msg2), 0L)
})

test_that("the fit route unpins a chain from a boundary variance mode", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  # no group effect in the data at all, so maximum likelihood puts the
  # variance component on the boundary: the kidney pathology in
  # miniature
  set.seed(9)
  dd <- data.frame(x = stats::rnorm(80),
                   g = factor(rep(seq_len(8), length.out = 80)))
  dd$y <- stats::rnorm(80, 1 + 0.5 * dd$x, 1)
  fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
  expect_lt(fit$estimates$theta[[1L]], -4)

  flat <- suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 1, iter = 800, refresh = 0, seed = 2,
               prior = "flat")))
  def <- suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 1, iter = 800, refresh = 0, seed = 2)))
  # structural either way: both put a density on the sd, so both open
  # the gate. Flat on the sd itself, brms's (flat), vanishes at sd = 0
  # in theta's coordinates; flat on theta, frmtmb.sample 0.23.0's
  # opt-out, left the chain at the singular mode (median sd below 0.01)
  expect_equal(flat$reparam$blocks, 1L)
  expect_equal(def$reparam$blocks, 1L)

  if (sampler_gates_on()) {
    med <- function(ds) stats::median(exp(ds$draws[, "theta_1"]))
    # a variance component with a posterior on it, either way: the flat
    # run's median sd was 0.106 on this seed, the ML mode's below
    # exp(-4) = 0.018 (the expectation above)
    ml_sd <- exp(fit$estimates$theta[[1L]])
    expect_gt(med(flat), 5 * ml_sd)
    expect_gt(med(def), 5 * ml_sd)
    if (requireNamespace("posterior", quietly = TRUE)) {
      ess <- function(ds) posterior::ess_bulk(ds$draws[, "theta_1"])
      expect_gt(ess(def), 100)
      # the flat chain mixes as the default one does, not pinned
      expect_gt(ess(flat), ess(def) / 5)
    }
  }
})

test_that("a MAP fit's prior stacks under a call prior and the defaults", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  dd <- sd_data()
  form <- bf(y ~ x + (1 | g)) + gaussian()
  mf <- frm(form, data = dd,
            prior = set_prior("normal(0, 0.3)", class = "b"))
  spec_of <- function(pl) {
    vapply(unclass(pl), function(s) {
      paste0(s$class, "=", s$dist$kind, "(",
             paste(unlist(s$dist[-1L]), collapse = ","), ")")
    }, "")
  }

  # the MAP prior survives, and the defaults fill the slots it left
  ds <- suppressWarnings(suppressMessages(
    frm_sample(mf, chains = 1, iter = 300, refresh = 0, seed = 1)))
  s <- spec_of(prior_summary(ds))
  expect_true("b=normal(0,0.3)" %in% s)
  expect_true(any(grepl("^Intercept=t", s)))
  expect_true(any(grepl("^sd=t", s)))

  # an explicit call-level prior takes the slot it addresses, and only
  # that one: the fit's own b prior is superseded, the defaults stay
  ds2 <- suppressWarnings(suppressMessages(
    frm_sample(mf, chains = 1, iter = 300, refresh = 0, seed = 1,
               prior = set_prior("normal(0, 0.05)", class = "b"))))
  s2 <- spec_of(prior_summary(ds2))
  expect_true("b=normal(0,0.05)" %in% s2)
  expect_false("b=normal(0,0.3)" %in% s2)
  expect_true(any(grepl("^Intercept=t", s2)))
  expect_true(any(grepl("^sd=t", s2)))
  # the tighter prior is the one the chain felt
  if (sampler_gates_on()) {
    expect_lt(stats::sd(ds2$draws[, "b_x"]), stats::sd(ds$draws[, "b_x"]))
  }

  # and the opt-out drops the MAP prior too, out loud: that prior is
  # taped INTO the fit's objective, so "flat" has to rebuild without it
  msg <- capture_messages(suppressWarnings(
    ds3 <- frm_sample(mf, chains = 1, iter = 300, refresh = 0, seed = 1,
                      prior = "flat")))
  expect_true(all(as.data.frame(prior_summary(ds3))$prior == ""))
  expect_length(grep("drops the prior this fit was made with", msg), 1L)
})

test_that("a prior is added to the sampled density exactly once", {
  # the trap: a MAP fit's penalty is taped INTO fit$obj at fit time, so
  # a sampling objective built by ADDING priors to fit$obj would count
  # that penalty twice. Every prior-carrying route rebuilds from the
  # bare likelihood instead, and this pins that down in objective
  # values, where a double count cannot hide
  set.seed(4)
  dd <- data.frame(x = stats::rnorm(120))
  dd$y <- stats::rnorm(120, 1 + 0.5 * dd$x, 1)
  pl <- set_prior("normal(0, 0.3)", class = "b")
  mf <- frm(bf(y ~ x) + gaussian(), data = dd, prior = pl)
  p <- mf$obj$par

  bare <- frmtmb.sample:::prior_augmented_obj(mf, list())
  # the premise: the fit's own tape really does carry the penalty
  expect_gt(abs(mf$obj$fn(p) - bare$fn(p)), 1e-6)
  # rebuilding bare + the fit's own prior reproduces that tape exactly,
  # which is what makes the rebuild the safe way to add anything else
  own <- frmtmb::resolve_prior_input(mf, pl)
  expect_equal(frmtmb.sample:::prior_augmented_obj(mf, own$entries)$fn(p),
               mf$obj$fn(p), tolerance = 1e-8)

  # the sampling stack is defaults + the fit's prior, and the defaults
  # land on top of the penalized objective exactly once
  defs <- frmtmb.sample:::default_priors_for(mf)
  all_e <- frmtmb::resolve_prior_input(mf, defs + pl)$entries
  def_e <- frmtmb::resolve_prior_input(mf, defs)$entries
  expect_equal(
    frmtmb.sample:::prior_augmented_obj(mf, all_e)$fn(p) - mf$obj$fn(p),
    frmtmb.sample:::prior_augmented_obj(mf, def_e)$fn(p) - bare$fn(p),
    tolerance = 1e-8)

  # and the resolved stack holds ONE entry per parameter position, so
  # there is nothing for a second density to attach to
  keys <- vapply(all_e, function(e) {
    paste0(e$comp, ".", paste(e$idx, collapse = ","))
  }, "")
  expect_equal(anyDuplicated(keys), 0L)
})

test_that("user priors override the defaults per class", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  dd <- sd_data()
  form <- bf(y ~ x + (1 | g)) + gaussian()

  ds <- suppressWarnings(suppressMessages(
    frm_sample(form, data = dd,
               prior = set_prior("exponential(1)", class = "sd"),
               chains = 1, iter = 400, refresh = 0, seed = 2)))
  pl <- unclass(prior_summary(ds))
  kinds <- vapply(pl, function(s) paste0(s$class, ":", s$dist$kind), "")
  # the sd default stepped aside; the Intercept ones stayed
  expect_true("sd:exponential" %in% kinds)
  expect_false("sd:t" %in% kinds)
  expect_true("Intercept:t" %in% kinds)

  # the named-list spelling, which took over internal parameters and
  # dropped the LKJ on the rest of a block, is refused
  expect_error(frm_sample(form, data = dd,
                          prior = list(theta = prior_normal(0, 1)),
                          chains = 1, iter = 400, refresh = 0, seed = 2),
               "no longer takes it", class = "frmtmb_error")
})

test_that("defaults tame a variance component flat priors cannot", {
  # three groups and no group-level signal: nothing stops a flat prior
  # on the log standard deviation running off toward minus infinity
  set.seed(101)
  dd <- data.frame(g = factor(rep(1:3, each = 8L)))
  dd$y <- stats::rnorm(nrow(dd), 0, 1)
  fit <- frm(bf(y ~ 1 + (1 | g)) + gaussian(), data = dd)
  flat <- frmtmb.sample:::prior_augmented_obj(fit, list())
  defs <- frmtmb.sample:::default_priors_for(fit)
  def <- frmtmb.sample:::prior_augmented_obj(
    fit, frmtmb::resolve_prior_input(fit, defs)$entries)
  # Read off the sampled density itself, not off a chain. This test
  # used to compare one flat and one default chain, and over 40 seeds
  # its thresholds held in 11 to 22 of them under RTMB 1.9 and 2.0
  # alike: it passed on seed 4's luck and failed when RTMB 2.0's
  # last-bit changes moved that chain. The claim is about the tail of
  # the density, which is exact and seed-free.
  p <- fit$obj$par
  at <- function(obj, th) {
    p[which(names(p) == "theta")[1L]] <- th
    as.numeric(obj$fn(p))
  }
  # flat: the negative log posterior levels off as the log sd falls, so
  # the density does not decay and its integral over that tail diverges
  expect_lt(abs(at(flat, -40) - at(flat, -20)), 1e-8)
  # default: a half-t with finite density at sd = 0, carried to the log
  # scale by its Jacobian, rises by exactly one unit per unit of log sd,
  # an integrable exponential tail
  expect_equal(at(def, -40) - at(def, -20), 20, tolerance = 1e-8)
})

test_that("the formula route validates its own arguments", {
  dd <- sd_data()
  expect_error(frm_sample(bf(y ~ x) + gaussian()), "needs data =")
  expect_error(frm_sample(42, data = dd), "takes a frmtmb fit or a formula")
  fit <- frm(bf(y ~ x) + gaussian(), data = dd)
  expect_error(frm_sample(fit, data = dd), "already fixed")
})

test_that("a mixture sampled from a formula uses random inits", {
  skip_sampler()
  withr::local_options(mc.cores = 1)
  set.seed(17)
  dd <- data.frame(y = c(stats::rnorm(60, -2, 0.6),
                         stats::rnorm(60, 2, 0.6)))
  form <- bf(y ~ 1) + mixture(gaussian(), gaussian())
  # the multimodality section of ?frm_sample recommends init = "random"
  # for a mixture; from a formula that is simply the default, since
  # there is no mode to anchor on
  ds <- suppressWarnings(suppressMessages(
    frm_sample(form, data = dd, chains = 1, iter = 400, refresh = 0,
               seed = 2)))
  expect_s3_class(ds, "frmtmb_draws")
  # the two component means come back separated, whichever label they
  # took
  fe <- fixef(ds)[, "Estimate"]
  # whether one short chain finds BOTH modes is chain luck on some
  # platforms, so the separation claim is a gated agreement assert
  if (sampler_gates_on()) {
    expect_gt(abs(fe[["mu1_Intercept"]] - fe[["mu2_Intercept"]]), 2)
  }
})

## ---- the draws-side name convention ----------------------------------

test_that("every draws accessor speaks brms's names", {
  skip_sampler()
  skip_if_not_installed("posterior")
  withr::local_options(mc.cores = 1)
  dd <- sd_data()
  fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
  ds <- suppressWarnings(frm_sample(fit, chains = 1, iter = 400,
                                    refresh = 0, seed = 5))

  nm <- setdiff(colnames(ds$draws),
                c("lp__", grep("^r_", colnames(ds$draws), value = TRUE)))
  # brms's b_ and r_ names; theta_1 is the log standard deviation, which
  # brms does not sample and which keeps confint()'s internal name, and
  # brms's sd_g__Intercept is derived from it
  # sigma with no formula is brms's natural-scale `sigma`
  expect_equal(nm, c("b_Intercept", "b_x", "sigma", "theta_1",
                     "sd_g__Intercept"))
  expect_true(all(sprintf("r_g[%s,Intercept]", levels(dd$g)) %in%
                    colnames(ds$draws)))
  expect_false(any(grepl("[()]", colnames(ds$draws))))
  # the summary, variables() and the posterior objects in brms's order:
  # sd_ (class sd) before sigma (a dpar), theta_1 (no brms class) last
  expect_equal(rownames(summary(ds)),
               c("b_Intercept", "b_x", "sd_g__Intercept", "sigma", "theta_1"))
  # brms's fixef() drops the b_
  expect_equal(rownames(fixef(ds)), c("Intercept", "x"))
  expect_setequal(variables(ds), colnames(ds$draws))
  expect_equal(colnames(posterior::as_draws_matrix(as_draws(ds))),
               variables(ds))

  # the FIT side takes brms's names on vcov() too since 0.61.0, and
  # keeps the internal spelling where confint() names its rows
  expect_true("Intercept" %in% rownames(stats::vcov(fit)))
  expect_true("(Intercept)" %in% rownames(stats::confint(fit)))

  # hypothesis() takes brms's names alone, as brms does
  expect_equal(hypothesis(ds, "Intercept > 0")$hypothesis$Estimate,
               hypothesis(ds, "b_Intercept > 0",
                          class = NULL)$hypothesis$Estimate)
  expect_error(hypothesis(ds, "`(Intercept)` > 0"),
               "cannot be found in the model: \n'[(]Intercept[)]'",
               class = "frmtmb_error")

  # check_laplace() reports the same names
  cl <- suppressWarnings(check_laplace(fit, chains = 1, iter = 400,
                                       refresh = 0, seed = 5))
  # which compares parameters, and a derived summary has no ML value of
  # its own
  expect_equal(cl$parameter, setdiff(nm, "sd_g__Intercept"))
})

test_that("check_laplace() names a parameter with no Wald error", {
  skip_on_cran()
  skip_sampler()
  said <- function(fit, iter) {
    ms <- character()
    cl <- allow_warnings(withCallingHandlers(
      check_laplace(fit, chains = 1, iter = iter, refresh = 0, seed = 1),
      message = function(m) {
        ms <<- c(ms, conditionMessage(m))
        invokeRestart("muffleMessage")
      }), c("Effective Samples Size", "R-hat", "divergent", "treedepth",
            "pairs()"))
    list(cl = cl, ms = ms)
  }
  # thres(4) over three observed categories: two thresholds run off, and
  # their sd_ratio is NaN, which no cut on it can flag
  set.seed(3)
  x <- stats::rnorm(200)
  d <- data.frame(x = x, y = cut(x + stats::rnorm(200),
                                 c(-Inf, -0.5, 0.5, Inf), labels = FALSE))
  fit <- allow_warnings(frm(y | thres(4) ~ x, data = d,
                            family = cumulative("probit")),
                        "bound response categories that no row takes")
  r <- said(fit, 200)
  no_se <- c("b_Intercept[3]", "b_Intercept[4]")
  expect_identical(r$cl$parameter[!is.finite(r$cl$wald_se)], no_se)
  m <- grep("no Wald standard error for", r$ms, value = TRUE, fixed = TRUE)
  expect_length(m, 1L)
  expect_match(m, paste(no_se, collapse = ", "), fixed = TRUE)
  expect_false(any(vapply(no_se, function(p) {
    any(grepl(p, grep("questionable for", r$ms, value = TRUE,
                      fixed = TRUE), fixed = TRUE))
  }, NA)))
  # every threshold placed: nothing to name
  r <- said(frm(y ~ x, data = d, family = cumulative("probit")), 400)
  expect_true(all(is.finite(r$cl$wald_se)))
  expect_false(any(grepl("no Wald standard error", r$ms, fixed = TRUE)))
})

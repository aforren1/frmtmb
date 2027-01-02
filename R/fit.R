#' Fit a model
#'
#' Fits a model specified with [bf()] by maximum likelihood, using the
#' Laplace approximation for random effects through RTMB.
#'
#' @param formula A `frmtmb_formula` from [bf()] (with a family attached
#'   via `+`), or a plain formula combined with the `family` argument.
#'   With neither, the family is `gaussian()`. A `.` stands for every
#'   column of `data` that is not on the left of the formula, as in
#'   brms: `y ~ .` is expanded with [stats::terms()] before the formula
#'   is read, and each parameter formula is expanded on its own.
#' @param data A data frame. A `tibble`, a `data.table`, or a plain
#'   named list of equal-length columns is accepted as well, since each
#'   reaches [stats::model.frame()] unchanged. A matrix column is a
#'   supported model variable and enters the design as its own block of
#'   columns (this is how a functional predictor or a `cbind()` term is
#'   written). A list column is not a model variable and is refused by
#'   `model.frame()` if the formula names one, though it may sit unused
#'   in `data`.
#' @param data2 A named list of objects that are not columns of `data`:
#'   the adjacency matrix of `car()` and the mesh triple of `spde()`
#'   (both frmtmb.spatial), and
#'   the matrices of `gr(prec = )`, `gr(cov = )` and `equalto()`. This
#'   is brms's `data2` argument, with one deliberate extension: brms
#'   accepts a bare name only, while frmtmb also evaluates compound
#'   expressions with `data2` in front of the data mask, so
#'   `gr(g, cov = solve(Q))` finds `Q` there.
#'   Each structural expression resolves from `data2` first, then
#'   `data`, then the formula environment; that last step is what a
#'   model written before `data2` relied on, so old code keeps working.
#'   Prefer `data2`: its objects are stored on the fit, so `saveRDS()`
#'   and a later `refit()`, `influence()` or `update()` in a fresh
#'   session do not need the calling environment to still exist.
#' @param family A family: a `frmtmb_family`, a [stats::family] object,
#'   a family constructor with or without its parentheses (for example
#'   `gaussian()`, `poisson`, `cumulative`), or a family name as a
#'   string. It overrides a family already attached to `formula`; in a
#'   multivariate model it fills only the responses that have none.
#'   A multivariate model also takes a list of families, as in brms,
#'   one per response in formula order: `family = list(gaussian(),
#'   poisson())`. Each entry fills its response when that response has
#'   no family.
#'   The default, `NULL`, means `gaussian()` - the brms, `lme4` and
#'   `glmmTMB` convention - so `frm(y ~ x, data = d)` is a linear
#'   model.
#' @param REML If `TRUE`, integrate the `mu` fixed effects out of the
#'   likelihood along with the random effects (restricted maximum
#'   likelihood). For a gaussian model the Laplace approximation is
#'   exact for that integral, so this IS classical
#'   Patterson-Thompson REML. For any other family no error-contrast
#'   derivation exists; what is computed is the Laplace-approximated
#'   integrated likelihood for the variance parameters under a flat
#'   prior on the fixed effects, which agrees to first order with the
#'   Cox-Reid adjusted profile likelihood (the general-model REML
#'   analogue). glmmTMB computes the same quantity. It usually
#'   reduces the finite-sample downward bias of variance components,
#'   which is REML's purpose, but it is an approximation stacked on
#'   an approximation, not an exactness result. The usual restriction
#'   carries over: [anova()] compares REML fits only when their
#'   fixed-effect designs agree.
#'
#'   Distributional-parameter coefficients (a `sigma ~ z` model's, for
#'   example) are deliberately NOT integrated: they belong to the
#'   variance-parameter set, exactly as a `varExp()` coefficient does
#'   in `nlme::gls(method = "REML")`, and the two agree to optimizer
#'   precision for gaussian models. Random effects appearing in a
#'   distributional parameter's own formula are integrated like any
#'   other latent. `mgcv`'s `method = "REML"` for a location-scale
#'   family such as `gaulss()` integrates the coefficients of every
#'   linear predictor, so for a smooth in `sigma` the two REML criteria
#'   are different and give different curves and smoothing parameters.
#' @param start Optional named list of starting values, one entry per
#'   parameter component (`beta`, `betad`, `theta`, ...).
#'   [par_template()] returns that list already filled with the
#'   defaults, for a fitted model or for a formula and data alone; edit
#'   it and pass it back. Its section "The default starting values"
#'   tells how the defaults are set; the entries you do not name in
#'   `start` keep those defaults.
#'
#'   A mixture of ordinal families of different kinds also fits once from
#'   its components swapped between the families; a `start` of your own
#'   turns that off (see `starts` in [frmtmb_control()]).
#'
#'   An exact `gp()` on a gaussian response with a constant `sigma` starts at
#'   the maximum of the model's marginal, read from the best cell of six
#'   length scales on a coarse grid. Beside `ar()` in brms's default form
#'   (`cov = FALSE`, any order, a free `sigma`, no `se()` or `weights()`) that
#'   marginal holds the `ar` coefficients too, so they start at its maximum.
#'   On step-shaped data the `ar` coefficient there is often at or just above
#'   1, as brms's unconstrained `cov = FALSE` likelihood allows. Another
#'   family, a non-identity link, `sigma ~`, `ma()`, `arma()`,
#'   `ar(cov = TRUE)`, `mi()`, `me()` or `mo()`
#'   starts at that marginal of the response on its link's scale, for `sdgp` and
#'   the length scale. Where that marginal has a second maximum at another
#'   length scale, the fit also starts there and keeps the better of the
#'   two. A field in a parameter of a nonlinear body starts at the
#'   marginal of the body made linear at its start, and the fit also
#'   descends from the best of a few length scales and keeps the better; a
#'   `start` of your own turns the first off. A mixture and `sigma ~ gp()`
#'   start at the best of a few length scales read from the objective. A
#'   `theta` here replaces all of this, and a `beta` or `betad` replaces
#'   only itself.
#'
#'   None of this can be certain. A marginal can have more than one maximum,
#'   and a model with a `gp()` term is of tier T3, where the start check
#'   also fits from 16 starts around the default start, and "certified"
#'   means "searched": no higher point was found from those starts, not
#'   that the point is the highest (see `starts` in [frmtmb_control()] and
#'   [`frmtmb-certificate`]). A `start` of your own is the fit's first
#'   start; the start check's starts are around the default start, not
#'   around yours, and where one of them ends higher the fit from it is
#'   returned. A fit from other `start` values is how to check one that
#'   matters.
#'
#'   A component is read by NAME when its vector has names, so
#'   `start = list(beta = c("(Intercept)" = 5000))` moves that one
#'   coefficient and leaves the rest at their defaults; parentheses may
#'   be dropped, as everywhere a parameter is named. A vector with no
#'   names is positional and must be full length. Naming some entries
#'   of one vector and not others is refused.
#'
#'   A nonlinear body can have more than one maximum, and nothing in a fit
#'   marks a second one. From the default start, `frm()` also fits from each
#'   sign pattern of the body's coefficients and returns the highest point
#'   (see "The default starting values" in [par_template()]). A `start`,
#'   `frmtmb_control(nl_starts = FALSE)` or
#'   `options(frmtmb.nl_sign_probe = FALSE)` skips that; a located prior
#'   places the start and does not skip it. The point a pattern reaches can
#'   itself be a second maximum: the fit then converges with no warning and
#'   is still below the highest one. A nonlinear body, a `gp()` term or a
#'   random slope puts a model in tier T3 (see [`frmtmb-certificate`]). On
#'   the package's corpus of fits whose maximum is known, 23 cases of
#'   tier T3 were built to fail; 21 of them stop short of the maximum or
#'   report a wrong standard error on some data draw, and 8 do so on some
#'   draw with no warning: each of those has a `gp()` term or a nonlinear
#'   body, most of them at a lower maximum. A `start` elsewhere, or a located prior, can
#'   show a higher maximum; [frm_allfit()] cannot, as it starts every
#'   optimizer from one point.
#' @param control A list from [frmtmb_control()].
#' @param se If `TRUE`, run [RTMB::sdreport()] at fit time. The default
#'   (`FALSE`) defers it until standard errors are first needed
#'   (`summary`, `vcov`, `confint`, `frm_linpred(se.fit = TRUE)`), which cuts
#'   roughly a quarter off fit time in fit-and-predict or bootstrap
#'   loops. The deferred report is cached, so nothing is computed twice.
#'   Either way the fit judges the standard errors at the optimum, with
#'   one warning that names every parameter without one, at the fit or,
#'   on a mixed model whose check would cost more than a quarter of the
#'   optimizer's evaluations, at the first use of a standard error (see
#'   `check_se` in [frmtmb_control()]). A fit that stops short of its
#'   maximum (the certificate's level "not certified: short", see
#'   [`frmtmb-certificate`]) is not judged: its warning says so, and it
#'   keeps [RTMB::sdreport()]'s standard errors, those of the stop.
#' @param na.action How to handle missing values, as in [stats::lm()]
#'   (default [stats::na.omit]). Rows dropped for missingness are
#'   reported in a message; wrap the call in `suppressMessages()` to
#'   silence it.
#' @param prior Optional [set_prior()] specification. This makes the
#'   fit MAP / regularized ML (glmmTMB's `priors=` in spirit): useful
#'   for stabilizing singular variance components or separating
#'   binomials. `logLik()` is then the log-likelihood at the MAP
#'   estimates, and [logLik_penalized()] the maximized value with the
#'   log prior. `AIC()`, `BIC()`, `anova()` and `drop1()` refuse a prior
#'   with a density, as its estimates do not maximize the likelihood.
#'   A `brmsprior` object built by
#'   brms's own `prior()` is translated row by row, so priors copied
#'   out of a brms script work whichever package's `prior()` was in
#'   scope. The argument takes brms's spelling, `prior`; the `priors`
#'   of releases before 0.43 is gone rather than aliased, and a call
#'   still using it fails as an unused argument. A named list of prior
#'   objects keyed by internal parameter names (`list(theta_1 =
#'   prior_normal())`) is refused, as brms has no such spelling: it gave
#'   a parameter a second prior slot beside its class. A plain data
#'   frame is refused too, as brms refuses one; [as.brmsprior()] reads
#'   it. `set_prior("", class = ...)`, brms's `(flat)` on a slot, applies
#'   nothing here.
#'
#'   This is also where HARD BOUNDS are written, as `lb`/`ub` on a
#'   specification that may carry no distribution at all:
#'   `set_prior("", nlpar = "guess", lb = 0, ub = 1)` is a box
#'   constraint and nothing else. The `lower`/`upper` arguments of
#'   releases before 0.49 are gone rather than aliased, and a call still
#'   using them fails as an unused argument; every outer parameter they
#'   could reach has a `set_prior()` class: a standard deviation class
#'   `"sd"`, on the sd scale, and an internal covariance parameter that
#'   no brms class names class `"thetacov"` (`coef = "theta_12"`). Two
#'   kinds take no box: a correlation, random-effect, `rescor` or
#'   `unstr()`, which its class reaches only as a whole matrix (as in
#'   brms, it takes no `lb`/`ub`), and the internal parameters of a
#'   `cov = TRUE` `ar()` or `ma()` of order two or more (brms has no such
#'   term). See [set_prior()]'s Hard bounds section.
#'
#'   *The spelling is brms's; the SEMANTICS are not.* A prior here is a
#'   penalty on the likelihood and the answer is one mode. It is not a
#'   posterior, and no interval this fit reports is a credible
#'   interval. The two land close where the data dominates: a kidney
#'   frailty model given brms's own priors returns `sd(patient)` 0.38
#'   against brms's posterior mean of 0.40. That is a measurement on
#'   one model, though, not a property of the translation. Use
#'   `frmtmb.sample::frm_sample()` when the posterior is the answer.
#'
#'   *A prior with a location places a nonlinear start.* brms uses its
#'   priors to place the sampler, and `frm()` now reads them the same
#'   way, for nonlinear parameters only: where `start` does not set it,
#'   a nonlinear coefficient begins at the location of a `normal()`,
#'   `student_t()` or `cauchy()` prior on it, and a message names what
#'   was placed. This is what lets the insurance-loss growth curve fit
#'   from its brms priors with no `start` at all. Every other parameter
#'   keeps the start it always had.
#'
#'   Without such a prior a nonlinear model still needs `start`.
#'   `frm()` optimizes rather than samples, so it evaluates the
#'   objective AT the starting values, and a nonlinear body is rarely
#'   defined at zero. [par_template()] shows the names and the values
#'   in force.
#'
#'   No start identifies a nonlinear model in which a combination of the
#'   nonlinear parameters' coefficients changes no fitted value, as when
#'   two of them enter only through their sum or difference and their
#'   formulas share a term (`a + b` with `a ~ 1 + x` and `b ~ 1 + x`).
#'   `frm()` fits it and then warns, naming the coefficients, when the
#'   likelihood at the optimum is flat along such a combination (its
#'   curvature below 1e-9 of the largest, on the Hessian of those
#'   coefficients scaled to unit diagonal). A curved ridge that does not
#'   flatten that far at the optimum (`exp(a)^k`) is not flagged there;
#'   `vcov()` and `summary()` then report its standard errors as not
#'   finite. A prior that reaches every flat direction identifies the
#'   model, as brms's priors do; the split along that direction is then
#'   set by the prior alone, so a weak prior gives very wide intervals.
#' @param quadrature If `TRUE`, marginalize each scalar random effect by
#'   adaptive Gauss-Kronrod quadrature instead of the Laplace
#'   approximation (the `glmer(nAGQ = k)` analogue; matches it in
#'   tests). Worth it for Bernoulli responses with small clusters,
#'   where Laplace biases variance components. Scalar random effects
#'   only (one coefficient per level of a block), and not with `mi()`,
#'   `trunc()`, `REML = TRUE`, or `frmtmb_control(profile = TRUE)`. A
#'   row may read two blocks when one is nested in the other, as in
#'   `(1 | ga/gb)`. Such a model is integrated as an iterated integral
#'   by Gauss-Hermite rules, `frmtmb_control(quad_nodes = )` nodes per
#'   level, centered and scaled by the Laplace fit and re-anchored at
#'   the estimate. That route needs exactly two blocks on the same
#'   predictors, one response, Gaussian blocks and per-row densities,
#'   and its memory is limited by `frmtmb_control(quad_max_gb = )`. Its
#'   accuracy depends on the design: against independent references the
#'   log-likelihood error at the default nodes was 9e-11 to 7e-6 on
#'   seven designs with standard deviations near 1, and 5e-4 to 6e-4
#'   with an inner standard deviation near 3 or an outer one of 3; on a
#'   near-separable response it was 1.7e-2, where the rule did not settle
#'   and the fit warned. More nodes do not always help on the hard
#'   designs. The Laplace error on the same designs was 0.07 to 1.4. A
#'   fit whose rule does not settle warns (class
#'   `frmtmb_quad_unsettled`) and gives the rule's own error at the
#'   estimate, the log-likelihood at the fit's nodes against 21 x 21 (or
#'   10 more per level); on such a design more nodes are not a sure
#'   remedy, since the error need not fall as they rise. Profile and
#'   root-search
#'   intervals are refused on a nested fit (class
#'   `frmtmb_quad_nested_unsupported`); Wald and bootstrap intervals
#'   work. A fit with `quadrature = TRUE`, nested or not, or with
#'   `importance =` has no conditional covariance of the modes, so
#'   `ranef()` and `coef()` give the modes with `Est.Error` `NaN` and
#'   warn (class `frmtmb_modes_no_condsd`). Crossed blocks,
#'   `(1 | g) + (1 | h)`, are refused, because their integral does not
#'   factor into one-dimensional ones;
#'   so are `(1 | g)` in both `mu` and `sigma`, where the rule converges
#'   slowly, and three or more blocks on a row. The blocks of a by-split
#'   `gr(g, by = f)` each read rows of their own and are allowed. A
#'   plain Laplace fit runs first and the quadrature tape is built at
#'   its optimum: the
#'   Gauss-Kronrod rescaling is fixed when the tape is built, so the
#'   starting point decides whether the marginalized objective is
#'   finite at all. The Laplace fit also supplies the conditional
#'   modes, which the marginalized objective no longer carries, so
#'   `ranef()`, `fitted()` and `predict()` work as usual. The rule is
#'   then taped again at the estimate, and optimized again from there,
#'   until the rule taped at the estimate is stationary or a round
#'   changes the log-likelihood by less than the rule can resolve
#'   (1e-5). A fit still gaining after 10 rounds, such as one whose
#'   likelihood rises without bound, warns (class
#'   `frmtmb_quad_unsettled`). Where no rule can be taped at the
#'   estimate, the log-likelihood reported is that of a rule anchored at
#'   another point, and the fit warns (class `frmtmb_quad_unanchored`):
#'   a skew normal whose `alpha` runs off past about 1e5 puts a wall in
#'   the integrand at each row, which the rule's calibration cannot
#'   resolve, and such values read 0.27 to 0.55 too high. A stationary
#'   point's restarts are ranked by rules taped at their ends, and an end
#'   is kept only if it reads higher than the points of its run scanned
#'   back from it, since a rule taped far out can misread it. A restart
#'   that runs on to where no rule tapes is ranked, and kept, at the
#'   point of its run that a rule taped there reads highest, after its
#'   other parameters are optimized again with the run-off coefficients
#'   held at 1/4 of the way from the stationary point to that point (1/16
#'   if that gains nothing), and the fit warns (class
#'   `frmtmb_quad_runoff`) that the log-likelihood can rise beyond it. A
#'   restart whose end a rule misreads is ranked and kept the same way,
#'   without the hold. The unsettled, unanchored and run-off warnings are
#'   verdicts of the short level of the fit's certificate
#'   ([`frmtmb-certificate`]), and keep their classes.
#'   With a group-level term in
#'   the `mu` of `asym_laplace()` the integrand has a kink at each row,
#'   and the rule is not finite once `mu` moves a little from where it
#'   was taped: on a measured design 9 of 10 fits stopped with an error
#'   (class `frmtmb_quad_kinked`); use `quantile_elf()`. As under the
#'   Laplace approximation, a
#'   standard deviation stopped near zero short of a larger maximum is
#'   restarted from a larger value, and the standard-error check gives
#'   its boundary and limit verdicts; on one block per row it reads a
#'   rule taped at each point it probes.
#' @param importance Number of importance draws per group, or `0`
#'   (default) for none. A positive count replaces the Laplace
#'   approximation with an importance-sampling correction of it
#'   (Skaug and Fournier 2006, the ADMB `-is` option): each group's
#'   marginal likelihood is re-estimated by reweighting draws from the
#'   Laplace Gaussian, which is unbiased for the exact integral rather
#'   than accurate to `O(n^-1)`. Like `quadrature = TRUE` it is worth
#'   it for binary responses in small clusters, and unlike it, the
#'   blocks may have any dimension: this is the correction for a
#'   correlated random slope, where quadrature cannot go.
#'
#'   The cost is one tape of `N` stacked copies of the likelihood, so
#'   time and memory grow linearly in the draw count. An odd count is
#'   rounded up to the next even one, because the draws are taken in
#'   antithetic pairs (measured on this package's own probe design,
#'   the pairing is worth two to three times the draws it costs).
#'
#'   Scope, with everything else refused by name: any number of
#'   random-effect blocks, of any dimension, provided they share ONE
#'   grouping factor and one set of levels, in any covariance
#'   structure that is Gaussian within a level and independent
#'   between levels; one response; a family with a rowwise density.
#'   Not with `quadrature`, `REML = TRUE`,
#'   `frmtmb_control(profile = TRUE)`, `mi()`, a residual correlation
#'   term, `rescor`, a nonlinear predictor, or `cs()`. `trunc()` and
#'   `cens()` are supported: the draws sit near the conditional mode,
#'   which is why the truncation normalizer that underflows at the
#'   Gauss-Kronrod nodes does not underflow here.
#'
#'   Distributional regression writes several blocks by construction:
#'   `(1 | g)` in `mu` and `(1 | g)` in `sigma` are two blocks over
#'   `g`, and a level's coefficients from both are drawn together
#'   from one joint proposal. Blocks over DIFFERENT grouping factors,
#'   crossed or nested, are refused.
#'
#'   The fit records the draw count, the seed, the rounds taken, the
#'   per-group effective sample sizes and the Monte Carlo standard
#'   error of the corrected log-likelihood in `fit$importance`;
#'   `summary()` prints them. `logLik()`, `AIC()`, `vcov()` and
#'   `confint()` all come from the corrected objective, with two
#'   caveats worth knowing. The reported estimate is the optimum of the
#'   previous round's proposal, so the covariance is a Hessian at a
#'   point that is stationary only to `fit$importance$grad`. And
#'   `confint(method = "profile")` walks one tape instead of refitting:
#'   its proposal follows the parameters to first order around the
#'   estimate, so it warns when a bound lands where the weights no
#'   longer cover the integrand.
#'
#'   The Monte Carlo standard error can read high or low. On a binomial
#'   model at 200 draws it reads 0.0044 where the error's standard
#'   deviation is 0.0017. On a Student response with `nu = 5`, 15 groups
#'   of 6 and 1000 draws, the error's standard deviation is 1.3 to 1.4
#'   times the number, a nominal 95 percent interval covers 0.86, and no
#'   warning fires. To judge two corrected fits, refit with another
#'   `importance_seed` or with twice the draws and read how far the
#'   log-likelihood moves.
#'
#'   A count that is too small for the model stops the fit. The message
#'   gives the worst group's effective sample size and either a larger
#'   count at which the same fit settled or the counts it tried. That
#'   search can take several times the fit: up to four doublings, to at
#'   most 8192 draws and 2e6 rows times draws, measured at 15 times the
#'   fit and 3.3 GB at its worst. The seed,
#'   the round cap and the effective-sample-size threshold are
#'   [frmtmb_control()] settings.
#' @param dry_run `"spec"` returns the parsed intermediate representation
#'   without touching `data`; `"frame"` returns the assembled design
#'   matrices and parameter template without fitting; `"objective"`
#'   additionally tapes the objective and returns an UNFITTED object
#'   carrying it, which is what `frmtmb.sample::frm_sample()` samples
#'   when it is given a formula rather than a fit. Methods that report a
#'   maximum-likelihood quantity refuse on that object.
#' @param verbose Report fit progress; a shortcut for
#'   `control = frmtmb_control(verbose =)`, whose value wins when both
#'   are given. See [frmtmb_control()] for the levels and the output.
#' @param drop_unused_levels Drop the factor levels that no row of the
#'   data takes, as brms's argument of the same name does. `TRUE`, the
#'   default, is brms's default too. With `FALSE` an unused level of a
#'   predictor gives a design column of zeros, which frmtmb drops with
#'   its rank-deficiency message because no data can estimate it (brms
#'   keeps the column, and only its prior places the coefficient). A
#'   grouping factor loses its unused levels either way, because a level
#'   without rows adds nothing to the Laplace likelihood, so [ranef()]
#'   lists the levels the data hold.
#' @param threshold Refused. brms 1.x took the threshold structure of an
#'   ordinal model as an argument of `brm()`, and the JSS overview
#'   vignette still passes it there; brms 2.23.0 refuses it too
#'   ("passing unknown arguments: threshold"). It is an argument of the
#'   ordinal family, as in brms: `family = sratio(threshold =
#'   "equidistant")`. The refusal names that spelling with the family of
#'   the call.
#' @return An object of class `frmtmb_fit`. It is a list, and two of its
#'   elements are read directly often enough to name here. `fit$data2`
#'   is the `data2` list of known matrices. `fit$data` is the MODEL
#'   FRAME, the object [model.frame()] returns: one column per term the
#'   formula names, under the term's own spelling, so a model with
#'   `offset(log(Age))` carries a literal `offset(log(Age))` column, and
#'   a data column no term uses is absent. The variables of an
#'   `offset()` and of an addition term's expression, as `Age` there,
#'   are columns too, because the grids of [conditional_effects()] and
#'   `emmeans()` hold them. brms keeps its VALIDATED RAW DATA
#'   under the same name, so `names(fit$data)` and `ncol(fit$data)`
#'   differ from brms on any model with a transformed term, and
#'   `newdata = fit$data` is not the brms idiom it looks like. The
#'   element exists because brms-shaped code reads `fit$data` and used
#'   to reach the `data2` list through `$`'s partial matching; the model
#'   frame is the object this package already had. It is the same object
#'   in memory that `fit$frame[["data_frame"]]` holds, but R's
#'   serializer does not deduplicate a shared value, so a SAVED fit
#'   carries the frame twice: 5.3% more raw bytes and 14.0% more gzipped
#'   on a 20,000-row fit, 0.16% and 1.49% on a 240-row one.
#'   Everything else the fit carries
#'   has an accessor, and the accessor is the supported route.
#'
#' @section What a nonlinear body sees:
#' The body of a nonlinear formula - the response formula under
#' `nl = TRUE`, or an [nlf()] body - is evaluated as a small language
#' for the AD tape, not as ordinary R. A function it CALLS is looked up
#' in RTMB first, so a bare `pnorm()`, `qgamma()`, `plogis()`,
#' `besselK()` or `matrix()` in a body is RTMB's tape-capable version.
#' The `RTMB::` prefix is no longer needed, and writing it changes
#' nothing: both spellings tape to the same function and give the same
#' fit.
#'
#' RTMB WINS. It wins over the search path and over a function of the
#' same name that you defined yourself, because the body is a language
#' with its own vocabulary rather than a piece of your session. To reach
#' a different `pnorm` inside a body, qualify it: `stats::pnorm()` is
#' the escape hatch, and so is `myPkg::pnorm()`.
#'
#' Nothing else changes. Only the names RTMB replaces are shadowed, and
#' only where the body calls them, so a helper function of your own, an
#' object the body reads, and every name that is not in RTMB still
#' resolve in the formula's environment exactly as before. A name the
#' body READS is never shadowed either, so a data frame called `df` or a
#' vector called `order` keeps its meaning.
#'
#' The rule stops at the end-user surface. A [frmtmb_family()]
#' log-density and a [frmtmb_structure()] log-likelihood are ordinary R
#' functions written by an extension author, and they keep resolving
#' lexically: qualify with `RTMB::` there, and see [frmtmb_ad_overload()]
#' for the rest of that contract.
#'
#' @section Uncorrelated group-level terms, ||:
#' `(x || g)` is brms's `(x | gr(g, cor = FALSE))`. It is one term,
#' coded with the formula's own contrasts. Each column has its own
#' standard deviation, and there are no correlations. So `(1 + f || g)`,
#' with a factor `f` of levels `a`, `b` and `c`, has the columns
#' `Intercept`, `fb` and `fc` of `(1 + f | g)`. Its standard deviations
#' are `sd_g__Intercept`, `sd_g__fb` and `sd_g__fc`, and it has no `cor_`
#' parameter. `(0 + f || g)` has `fa`, `fb` and `fc`. lme4 expands `||`
#' term by term instead. It codes the factor apart from the intercept,
#' with a column for every level, and then correlates them (lme4#818).
#' frmtmb follows brms.
#'
#' `(x | gr(g, cor = FALSE))` and `diag(x | g)` are the same term as
#' `(x || g)`. `(x | mm(g1, g2, cor = FALSE))` is the `||` term over the
#' membership grouping, `(x || mm(g1, g2))`. Under `||`, a `cor`
#' argument is ignored, as brms ignores it. Over `gr(g, dist =
#' "student")`, a `||` term has one latent scale per level, shared by
#' all its columns, as in brms.
#'
#' Two combinations are refused. The first is an `|ID|` key beside
#' `||`, as in `(x | p || g)` or `(x | p | gr(g, cor = FALSE))`. It asks
#' for correlation across terms and for none at once. brms refuses the
#' first spelling and silently drops the key from the second. The second
#' is a `||` term over `gr(g, cov = A)` or `gr(g, prec = Q)` that has a
#' term with several columns in it (a factor, `poly()`). A `||` term
#' over a known matrix is split into one block per term, which is
#' brms's model for numeric columns. The known-covariance block
#' correlates the columns of one term within a level, so a term with
#' several columns is refused.
#'
#' @section Monotonic effects:
#' `mo(x)` fits an ordinal predictor without assuming its categories are
#' equally spaced. `x` is an ordered factor or an integer vector. As in
#' brms, the categories are coded `0..D` from the lowest one: the first
#' level of a factor, or the minimum of the integers. So `1..5` and
#' `-2..2` are both coded `0..4`. Two categories (`D = 1`) give a
#' simplex of one weight, which is fixed at 1, so the term is its
#' coefficient times the code, as brms's `Jmo = 1` is. One category
#' (`D = 0`) gives a term that is 0 on every row, as brms's `Jmo = 0`
#' is. The data do not determine its coefficient, so in a
#' maximum-likelihood fit its standard error is `NaN`, and it is not
#' counted in the degrees of freedom of `logLik()`, as `lm()` does not
#' count a column it aliases. A group-level term on it, `(mo(x) | g)`,
#' is refused. brms cannot sample such a model, and neither can
#' frmtmb.sample. An
#' integer between the minimum and the maximum that no row has is also
#' a category. For example, `1, 2, 5` gives `D = 4`. The data do not
#' determine a prediction at such a category, so in a maximum-likelihood
#' fit its standard error is `NaN`. New data are coded from the minimum
#' of the fitted data. A value that is not a whole number, or that is
#' outside the fitted range, is refused, as brms refuses it.
#' `conditional_effects()` holds
#' a numeric `mo()` variable at `round(median())`, as brms does. The term
#' contributes `b * D * sum(zeta[1:k])` at category `k`, where `zeta` is
#' a simplex of `D` non-negative steps summing to one. `b` is therefore
#' the AVERAGE step, on the coefficient scale of any other predictor,
#' and `zeta` says how that total is distributed over the categories.
#' `b` appears in `fixef()` under the term's label (`mox`, or `mox:z`
#' for an interaction); the simplex is held as `D - 1` free coordinates
#' in a `zeta<j>` component of [par_template()]. `summary()` reports the
#' simplex itself under "Monotonic Simplex Parameters", as brms does,
#' with delta-method standard errors and Wald intervals held inside
#' `[0, 1]`; `confint()`, `vcov()` and `start` read the coordinates,
#' which have no reading of their own.
#'
#' The coordinates are those of stereographic projection onto the unit
#' sphere, whose squared components are the simplex. `zeta = 0` is the
#' uniform simplex, and every face of the simplex, where a step is 0,
#' is at a finite coordinate. A softmax puts a face at an infinite
#' coordinate, where the likelihood is flat toward it and an optimizer
#' stops short; this parameterization does not, so a step that is 0 at
#' the maximum is 0 at the estimate and keeps a finite curvature. After
#' the fit, a term whose simplex is on a face is also refitted with its
#' scale coefficient held at the other sign, because each sign of `b`
#' has its own local maximum, and the better of the two is kept
#' (`frmtmb_control(mo_search = FALSE)` turns that off). The sampler of
#' frmtmb.sample does not use these coordinates: it samples the softmax
#' under brms's default `dirichlet(1)` and reports brms's `simo_`
#' weights.
#'
#' Every monotonic TERM gets its own simplex. `y ~ mo(x) * z` fits two:
#' one shape for the main effect and one for the interaction, because
#' the two terms describe different shapes and there is no reason for
#' the interaction to bend the way the main effect does. The simplexes
#' are numbered in the order [brms::brm()] enumerates its special terms,
#' which is `stats::terms()` order and so lists every main effect before
#' any interaction. The j-th monotonic term of a linear predictor is
#' therefore the one brms calls `simo_<j>` and names `<label><1>` in the
#' `simo` rows of its `get_prior()`.
#'
#' The `zeta<j>` NUMBER is not that j in general. Simplexes continue the
#' numbering of whatever parameters the family contributed first, so
#' `zeta<j>` is brms's `simo_<j>` only for a family that declares none:
#' an ordinal fit spends slot 1 on its thresholds and a `cox()` fit
#' (frmtmb.survival) on its baseline hazard, and in both the first
#' monotonic simplex is `zeta2`. Read the terms in order rather than
#' parsing the number.
#'
#' With no prior, a fit applies no density to a simplex; brms's flat
#' `dirichlet(1)` contributes only a constant, so the two log-densities
#' agree up to `lgamma(D)` per simplex. A `simo` prior row,
#' `set_prior("dirichlet(c(2, 1, 1))", class = "simo", coef = "mox1")`,
#' makes the fit a MAP fit under that Dirichlet: brms's spelling, with
#' the coef [get_prior()] lists for each simplex. Like every prior of a
#' MAP fit it is the density of the coordinates, so it carries the
#' chart's Jacobian, `prod |u_k|` times the projection's conformal
#' factor. In plain terms: the MAP fit under `dirichlet(a)` has the mode
#' of `dirichlet(a + 1/2)` on the weights, pulled further toward the
#' uniform simplex by the conformal factor. Thus `dirichlet(1)` is not
#' the absence of a prior: it moves the mode at least as much as
#' `dirichlet(1.5)` on the weights does. Only a fit with no `simo` row
#' applies no density to the simplex. The pull is large where the data
#' say little: with 60 rows, the weights of a `dirichlet(1)` MAP fit
#' were 0.30, 0.38 and 0.32 where the maximum likelihood weights were
#' 0.05, 0.73 and 0.22; with 400 rows they moved by 0.003 at most. To
#' pull less, give no `simo` row. A concentration below 1/2 has no
#' maximum in these coordinates and is refused; frmtmb.sample's
#' `frm_sample()` samples any.
#'
#' An interaction codes the columns brms's special-term model matrix
#' codes, each with its own simplex and coefficient: `mo(x) * f` with a
#' factor `f` of levels `a`, `b`, `c` fits `mox`, `mox:fb` and `mox:fc`,
#' and `mo(x):f` fits `mox:fa`, `mox:fb` and `mox:fc`. The other factors
#' of a label may be several, `mo(x) * z * w`, and are named as brms
#' names them, in the order `model.matrix()` reads the special terms
#' alone: `mo(x) * z` and `z * mo(x)` give `mox:z`, and `z + mo(x):z`
#' gives `z:mox`. `mo(x):mo(w)` is refused. brms 2.23.0 builds the same
#' columns but multiplies every one by the first covariate in its Stan
#' code, and stops on a factor of three or more levels crossed with the
#' main term (brms#1828); frmtmb fits the model brms 2.22.0 fits and
#' brms's Stan data describe.
#'
#' A group-level term may vary a monotonic coefficient, as in brms:
#' `y ~ mo(x) + (mo(x) | g)` adds `r_g[, mox]` to `bsp_mox` and
#' multiplies the sum by the same transform, `(b + r_g) * D *
#' sum(zeta[1:k])`, so the group-level term has no simplex of its own.
#' The population-level column it varies is required, and refused
#' without it, where brms 2.23.0 drops the term silently. It is
#' available in a plain `(... | g)` or `(... || g)` term. A `||` term
#' with `mo()` is one block with no correlations, coded whole like any
#' `||` term: `(mo(x) * f || g)` has the columns `Intercept`, `fb`,
#' `fc`, `mox`, `mox:fb` and `mox:fc`.
#'
#' @section Category-specific effects, cs():
#' `cs(x)` gives a predictor one coefficient per category boundary
#' instead of one for the whole response, in every ordinal family. The
#' term contributes an `n` by `K - 1` matrix of offsets to the
#' thresholds, so the effect of `x` on the first boundary need not be
#' its effect on the second. On `cumulative()` and `hurdle_cumulative()`
#' the offsets can make one row's thresholds cross, and the category
#' between two crossed thresholds then has a negative probability. brms
#' fits these models with a warning that the effects are experimental,
#' and so does this package. Such a row's density is `NaN`, as brms's
#' is; its `fitted()` probabilities are `NaN` too, where brms returns
#' the negative difference; and `simulate()` gives `NA` for it.
#' `predict()` reports `NA` proportions for a row whose thresholds cross
#' at the estimates, where `fitted()` is `NaN`. A row whose thresholds
#' cross only in some of its simulated parameter draws reports the
#' proportions over the draws that do not cross, and the call warns
#' once with the number of draws dropped per row.
#'
#' A `cs()` term is expanded by `stats::model.matrix()` like any other
#' population-level term, which is what brms does too. A numeric
#' predictor is one column; a FACTOR or CHARACTER predictor is its
#' treatment-contrast dummies, one coefficient per dummy per boundary.
#' `cs(f)` on a three-level factor with levels `a`, `b` and `c` is
#' therefore four coefficients, named `fb[1]`, `fb[2]`, `fc[1]` and
#' `fc[2]` in [fixef()] and `bcs_fb[1]` and the rest in [variables()],
#' with `a` as the reference level. `set_prior(class = "b")` covers them
#' all and `set_prior(class = "b", coef = "fb")` reaches one dummy's
#' pair; [default_prior()] lists one row per dummy, as brms's
#' `get_prior()` does. New data are recoded against the levels and
#' contrasts of the FIT, so a one-row `newdata` whose factor carries only
#' the level it needs still predicts that level, and a level the fit
#' never saw is refused.
#'
#' A column written on BOTH sides is refused. `y ~ x + cs(x)` is not
#' identified: adding a constant to the population-level coefficient of
#' `x` and subtracting the same constant from every one of its
#' category-specific coefficients leaves the likelihood unchanged. Write
#' `y ~ cs(x)`, which fits the same set of distributions. The same holds
#' for a factor on both sides (`y ~ f + cs(f)`) and for a constant `cs()`
#' column. brms builds both blocks and samples the ridge; maximum
#' likelihood has no prior to hold it, and what frmtmb reported before
#' the refusal was a coefficient with a standard error of 2.7e5.
#'
#' The check is a RANK test, so it also catches a column that only a
#' basis or an arithmetic expression spells differently:
#' `y ~ I(x) + cs(x)`, `y ~ x1 + x2 + cs(x1 + x2)`,
#' `y ~ poly(x, 2) + cs(x)` and `y ~ s(x) + cs(x)` are all refused, and so
#' are two `cs()` terms that are the same column under different
#' spellings. The rank comes from `qr()` at its default `tol = 1e-7`, over
#' columns scaled to unit norm, so a merely ill-conditioned design is
#' refused once its condition number passes about `1e7`. The message names
#' the population-level columns involved and the edit that works, which
#' for `poly(x, 2) + cs(x)` is `I(x^2) + cs(x)` (the same maximum, one
#' parameter fewer) and for `s(x) + cs(x)` is to drop one of the two
#' terms, because there it is the smooth's own unpenalized linear column
#' that is aliased.
#'
#' The rank test cannot see an `mi()` or `me()` term: its design column is
#' a zero placeholder at assembly, filled later with observed-or-latent
#' VALUES rather than with a function of a data column, so there is no
#' basis to test it against. `mi(x) + cs(x)` and `me(x, sdx) + cs(x)` are
#' therefore accepted. `me(x, sdx) + cs(x)` looks genuinely identified,
#' its standard errors being finite, and `mi(x) + cs(x)` is not settled.
#' `mo()` has a placeholder column too, but whatever fills it is a
#' monotone function of the predictor's categories, so `mo()` gets a test
#' of its own against that category basis and `y ~ mo(m) + cs(m)` is
#' refused.
#'
#' A group-level term takes `cs()` too: `(cs(1) | g)` gives each level of
#' `g` one effect per threshold, and `(cs(x) | g)` one intercept and one
#' slope per threshold. As in brms, `cs(x)` has an intercept of its own
#' there, and `cs(0 + x)` removes it. The coefficients are named
#' `Intercept[1]` and `x[1]` in [ranef()] and [VarCorr()], and all of them
#' are correlated unless the bar is `||`. As in brms, a `cs()` term is the
#' only term on the left of its bar: write `(x | g) + (cs(1) | g)`. The
#' term is refused with `mm()` and with `gr(by = )`. The covariance
#' structure `cs()` is another feature: it goes around the bar, as in
#' `cs(1 + x | g)`.
#'
#' `cs()` is not available with `thres(gr = )` or under `importance`. A
#' MULTIVARIATE fit takes `cs()` in any response: `bf(yo ~ x + cs(f)) +
#' bf(yo2 ~ z + cs(f))` fits, and the coefficients carry the response prefix,
#' `yo_fb[1]` in [fixef()] and `bcs_yo_fb[1]` in [variables()].
#'
#' One behavior to know when a `cs()` level is rare. The model frame drops
#' an unused factor level, as brms does, so a SUBSET in which a level does
#' not occur is fitted with one column fewer. In [influence()], deleting
#' the last row of a level therefore gives a refit whose coefficients are
#' a subset of the full fit's: those cells stay `NA`,
#' [cooks.distance()] is `NA` for that unit, and a warning names the unit
#' and the coefficients.
#'
#' @section Ordinal thresholds, thres():
#' The four ordinal families take brms's `thres()` addition term.
#' `y | thres(K) ~ x` fits `K` thresholds, so the response has `K + 1`
#' categories even when the top ones are never observed. The data do
#' not place a threshold above the highest observed category: its
#' maximum likelihood estimate runs off toward infinity. Set a prior on
#' class `"Intercept"` to hold it, as brms's default prior does. Without
#' such a prior the fit warns.
#'
#' `y | thres(gr = g) ~ x` gives each level of the factor `g` a
#' threshold vector of its own and keeps one linear predictor for all
#' rows. The number of thresholds of a level is the highest category
#' observed in that level less one, or `n` from `thres(n, gr = g)`,
#' where `n` is a column that is constant within each level. These are
#' brms's counts. A category above the highest one a level takes is
#' not a category of that level, unless `thres(n, gr = g)` asks for it.
#' An ordered-factor response takes its categories from the levels that
#' occur in the data, as in brms, and `thres()` may not ask for more.
#' Code the response as integers to fit categories nobody chose.
#'
#' The thresholds have brms's names: `Intercept[a,1]` in `fixef()` and
#' `b_Intercept[a,1]` in `variables()` and `hypothesis()`.
#' `set_prior(..., class = "Intercept", group = "a")` puts a prior on
#' the thresholds of level `a` only. As in brms, the design is not
#' centered under grouped thresholds.
#'
#' A row in level `a` falls in one of the categories `1..n_a + 1`.
#' `fitted()` and `predict()` return `max(n) + 1` categories, and the
#' probability of a category past a row's own is 0, as in brms's
#' `posterior_epred()`. `newdata` must hold the grouping variable, with
#' levels the fit has seen. With `gr`, `cs()` is refused, as in brms,
#' and so is `residuals(type = "osa")`.
#'
#' A refit inside the package keeps the threshold count of the model it
#' came from, and keeps the count of every level of `thres(gr = )`.
#' [frm_bootstrap()], [refit()], [frm_allfit()], `anova(refit = TRUE)`,
#' `confint(method = "profile")` and the autoscale pre-fit reuse the
#' assembled design, so the count cannot move. [influence()] and
#' `cooks.distance()` rebuild the design from a subset of the data, and
#' carry over the count AND the response's own categories, so a subset
#' that empties ANY category, bottom, interior or top, still fits the
#' fitted model with one threshold that the subset no longer identifies.
#' An ordered-factor response then gives the same table as the same data
#' coded as integers. Two cases cannot be refit and are refused per unit,
#' counted and reported: a `groups = ` deletion that removes a whole
#' `thres(gr = )` level, and a `data = ` holding a response category
#' outside the fitted threshold layout or a `thres(gr = )` level the fit
#' never saw. A category `thres(K)` declared but nothing observed is
#' inside that layout, so `data = ` may reach it. See [influence()].
#'
#' Calling `frm()` again on new data is not a refit: it counts the
#' thresholds of that data. That is what `update(newdata = )` does,
#' because it re-evaluates the stored call, and what [simulate()]
#' followed by `frm()` does. Write `thres(K)` to pin a count there.
#'
#' brms's older `cat(x)` gives the number of CATEGORIES and is read as
#' `thres(x - 1)`, with brms's deprecation warning. `cat()` and
#' `thres()` together are refused, because they set one count.
#'
#' @section Exposures, rate():
#' `y | rate(d) ~ x` fits a count with exposure `d`, as in brms, for
#' `poisson()`, `negbinomial()` and `geometric()`. The expected count
#' is `mu * d`. Under the log link that is `eta + log(d)` on the
#' linear-predictor scale, so on `poisson()` the model is the same as
#' `y ~ x + offset(log(d))`. On the negative binomial brms multiplies
#' the shape by `d` too, so the variance is `mu d (1 + mu / shape)`,
#' and on `geometric()` the density is the negative binomial of size
#' `d`. `d` must be positive.
#'
#' [fitted()] and [predict()] report the expected count, `mu * d`.
#' `fitted(dpar = "mu")` and [frm_linpred()] report `mu` and its linear
#' predictor without the exposure, as brms's `posterior_linpred()`
#' does. `newdata` must hold `d`. Other families refuse the term, as
#' brms does.
#'
#' @section Response subsets, subset() and index():
#' In a multivariate model, `y1 | subset(s) ~ x` fits `y1` on the rows
#' where the logical variable `s` is `TRUE`, so each response can have
#' its own rows. The design matrices and the smooth bases of a response
#' come from its own rows, as brms builds them from the subsetted data.
#' A missing value does not drop a row when every response that uses
#' the variable leaves that row out through its own `subset()`; this is
#' brms's rule. In a univariate model `subset()` is a filter on the
#' rows. [nobs()] counts the rows of the data, as brms's does, in a
#' univariate model too, and `nobs(fit, resp = "y1")` counts the rows
#' of that response in a multivariate one. The log-likelihood's own
#' count, which `BIC()` reads, is the rows of the fitted frame: the
#' subset's rows in a univariate model, and in a multivariate one every
#' row kept, including a row that no response's subset uses.
#'
#' A predictor that reads another response, `mi(x)`, cannot line the
#' rows up when either response uses `subset()`. As in brms, name each
#' row of `x` with `x | mi() + index(id)` and read it with
#' `mi(x, idx = ref)`: each row of the using response takes the value
#' of `x` on the row whose `id` equals its `ref`. A value of `ref` with
#' no match, a duplicated `id`, and `mi(x)` without `idx` across
#' subsetted responses are refused with brms's messages. The
#' coefficient has brms's name, `mixidxEQref`.
#'
#' [fitted()], [predict()], [frm_linpred()] and, in `frmtmb.sample`,
#' `log_lik()` and the posterior methods need a single `resp =` on such
#' a model, as brms asks: the responses have different rows. On
#' `newdata` they answer for the rows where that response's subset is
#' `TRUE`, and `newdata` must hold the subset variable. On `newdata`,
#' `mi(x, idx = )` matches `idx` among the rows of `newdata` itself.
#' [conditional_effects()] holds a subset variable at `TRUE`, as brms
#' does.
#'
#' Refused: `subset()` with `set_rescor(TRUE)`, with `me()` terms (as
#' in brms), with `na.action = na.exclude`, and, in a multivariate
#' model, with a residual correlation term or a structured family, and
#' `vcov_cluster()` on such a model.
#'
#' Three differences from brms remain, all for the same reason. brms
#' keeps every level of the whole data in a subsetted response, and
#' frmtmb keeps the levels that the response's own rows carry, so that
#' it creates no parameter that the data cannot place:
#' \itemize{
#'   \item A grouping factor. A level with no rows adds nothing to the
#'     marginal likelihood, so the fits agree, but [ranef()] lists
#'     fewer levels, and `|ID|`-linked terms whose rows carry different
#'     levels are refused.
#'   \item A factor predictor. brms keeps an all-zero column for a
#'     level that occurs only outside the subset; frmtmb drops the
#'     column with its rank-deficiency message, and the fit is the fit
#'     on the subset's rows.
#'   \item An ordinal response. A category that occurs only outside the
#'     subset gives brms one more threshold than frmtmb, because frmtmb
#'     counts the categories the response's own rows take.
#' }
#'
#' @section The Laplace approximation, and how to check it:
#' Random effects are integrated out by the Laplace approximation,
#' which assumes the integrand is close to Gaussian around the
#' conditional mode; the Wald intervals `confint()` reports assume the
#' log-likelihood is close to quadratic at the optimum. Both degrade in
#' the same places: variance components estimated from few groups, and
#' binary data in small clusters.
#'
#' Three remedies are in this package. `confint(method = "profile")`
#' replaces the quadratic assumption with a profile likelihood,
#' [frm_bootstrap()] with a resampling distribution, and
#' `quadrature = TRUE` replaces the Laplace approximation itself with
#' adaptive quadrature (the test suite checks that fit against
#' `lme4::glmer(nAGQ = 25)` and GLMMadaptive in exactly the regime where
#' the Laplace fit is biased).
#'
#' To MEASURE the violation rather than route around it, install the
#' `frmtmb.sample` package and call `frmtmb.sample::check_laplace()`. It
#' runs NUTS on this very objective and reports how far the posterior
#' mean sits from the maximum-likelihood estimate in posterior standard
#' deviations, and the ratio of the posterior standard deviation to the
#' Wald standard error. `vignette("diagnostics")` works through it.
#'
#' @srrstats {RE1.4} The assumptions the fit rests on are documented,
#'   and the consequences of violating them are both documented and
#'   testable. The section above names the two approximations, the
#'   regimes where each degrades, the three remedies inside this
#'   package (`confint(method = "profile")`, [frm_bootstrap()] and
#'   `quadrature = TRUE`), and the direct measurement in the companion
#'   sampling package, which runs NUTS on the same objective and
#'   reports the shift of the posterior mean from the
#'   maximum-likelihood estimate in posterior standard deviations and
#'   the ratio of the posterior standard deviation to the Wald standard
#'   error. The quadrature fit is checked against
#'   `lme4::glmer(nAGQ = 25)` and GLMMadaptive in the regime where the
#'   Laplace fit is biased; `vignette("diagnostics")` works through the
#'   whole question.
#' @srrstats {RE1.0} Models are specified through a formula interface:
#'   [bf()] builds a `frmtmb_formula` from one or more R formulas and a
#'   family attaches with `+`. A plain formula plus `family =` is also
#'   accepted. There is no matrix-only entry point.
#' @srrstats {G2.4,G2.4a,G2.4b,G2.4c,G2.4e} Type conversion during frame
#'   assembly is explicit, never implicit. The response is converted with
#'   `as.numeric()`, or `storage.mode(y) <- "double"` for a matrix
#'   response; an ordinal factor response is converted from factor with
#'   `as.numeric()` and a two-level binomial factor with
#'   `as.numeric(y) - 1`; `mo()` category codes use `as.integer()`;
#'   grouping factors use `as.integer()` for the level index, and a
#'   grouping value is matched to its level through `as.character()`, so
#'   an integer, a factor and a character grouping column index alike;
#'   addition terms other than `cens()` and `thres(gr = )` use
#'   `as.numeric()`; the `thres(gr = )` variable is coded by the levels
#'   of `factor()`, as brms codes it.
#' @srrstats {G2.5} Where a factor input is expected, the expected kind is
#'   checked and documented. `mo()` requires an ordered factor and errors
#'   otherwise ("mo(): factor variables must be ordered factors"). An
#'   ordinal family takes level order as category order, and refuses an
#'   unordered factor response, naming its level order: that order is
#'   alphabetical unless the user set it, so the model could differ from
#'   the one intended. brms refuses it too. A factor response for a
#'   non-ordinal, non-categorical, non-binomial family
#'   is refused. The compatibility registry states the requirement in
#'   prose and it is rendered in `vignette("compatibility")`.
#' @srrstats {G2.6} One-dimensional responses are pre-processed to a plain
#'   numeric vector regardless of the class they arrive in: a factor, a
#'   one-column matrix, a `scale()`d matrix carrying attributes, or a bare
#'   vector all reach the objective as `as.numeric(as.vector(y))`.
#' @srrstats {G2.8} Pre-processing funnels every input into two internal
#'   classes before any analytic code runs: `parse_spec()` produces a
#'   data-free `frmtmb_spec`, and `assemble_frame()` produces a
#'   `frmtmb_frame` holding the design matrices and the parameter
#'   template. Every sub-function downstream of assembly sees only those
#'   two classes. Both are reachable for inspection through `dry_run`.
#' @srrstats {G2.13} Missing data is checked during pre-processing, before
#'   anything is passed to the optimizer. Rows are removed by `na.action`
#'   inside `stats::model.frame()`; assembly then errors if any missing
#'   value remains in a model variable other than one declared `mi()` or
#'   modelled by a family that declares `keep_na`, where the `NA` is the
#'   estimand and is carried deliberately, and errors if no complete
#'   observation is left.
#' @srrstats {G2.14,G2.14a} `na.action` lets the user choose how missing
#'   data is handled, following [stats::lm()]. `stats::na.fail` errors on
#'   missing data, `stats::na.omit` (the default) and `stats::na.exclude`
#'   drop the affected rows, and `na.exclude` pads `fitted()`,
#'   `residuals()`, `predict()`, and `simulate()` back to the input
#'   length with `NA` in the original positions. A column declared
#'   `mi()`, and the response of a family that declares `keep_na`,
#'   bypass `na.action` by design: their `NA`s are what the model
#'   estimates, so assembly keeps those rows and applies the requested
#'   action to the rest.
#' @srrstats {G2.14b} Rows dropped for missingness are reported, not
#'   dropped silently: frame assembly emits one `message()` per fit
#'   giving the number of rows removed. It is a message, not a warning,
#'   so `suppressMessages()` silences it for callers that ask for
#'   `na.omit` deliberately, and `na.action()` on the fit still names the
#'   rows.
#' @srrstats {G2.15} No function assumes non-missingness by inheriting a
#'   default. The invariant is established once at the boundary: assembly
#'   errors unless every model variable is free of missing values, so
#'   downstream arithmetic operates on complete data by construction
#'   rather than by defensive `na.rm` flags that would silently change
#'   the estimand. The exceptions are explicit and modelled, not
#'   inherited: an `mi()` column and a `keep_na` family's response keep
#'   their `NA`s, and the code that reads one writes `na.rm = TRUE` at the
#'   call site, where the reader can see which quantity it changes.
#' @srrstats {G2.16} Undefined values are handled separately from missing
#'   ones. The response check is explicitly written as
#'   `any(!is.finite(y) & !is.na(y))`, so `Inf` and `-Inf` are rejected
#'   with their own message, which no `na.action` setting can silence,
#'   while anything `is.na()` calls missing is left to `na.action`.
#'   `NaN` counts as missing to `is.na()`, so it takes the `NA` route
#'   and is dropped (or refused by `na.fail`) rather than reaching the
#'   finiteness check. That is `stats::lm()`'s own division, and it is
#'   the reason the two are described together here: the split is
#'   between values that are undefined and values that are absent, not
#'   between the `Inf` and `NaN` spellings.
#' @srrstats {RE2.1} The processing of missing values is controlled by an
#'   explicit parameter (`na.action`), and `NA`/`NaN` are distinguished
#'   from `Inf` as described under G2.16.
#' @srrstats {RE2.4,RE2.4a} Perfect collinearity among predictors is
#'   detected during pre-processing. Each parametric fixed-effect design
#'   is factorized with `qr()`; when the rank is short of the column
#'   count the aliased columns are named in a `message()` and dropped,
#'   and the null space of the design is stored on the fit so that
#'   `predict()` can refuse rows of `newdata` that are not estimable. A
#'   cheap sparse singular-value screen gates the dense check so that the
#'   sparse and dense backends drop the same columns.
#' @srrstats {RE3.0} Every fit carries a certificate, `fit$cert` (see
#'   [`frmtmb-certificate`]), and a fit that is not certified raises one
#'   warning per level: "short" (a nonzero optimizer status with the
#'   optimizer's own message and, for a nonlinear model, a hint that
#'   `start` was not set; a maximum absolute gradient above `grad_tol`
#'   that a Newton step confirms is worth more than `grad_tol` in log
#'   likelihood; a search that did not settle; a higher point that only
#'   one start of the start check reached),
#'   "undetermined" (a
#'   direction the data do not determine), and "SE" (one warning that
#'   names every parameter without a standard error and why, `check_se`
#'   in [frmtmb_control()]; under `se = TRUE`, a Hessian that is not
#'   positive definite while every standard error is finite). What
#'   "certified" means depends on the model's tier: a theorem's unique
#'   maximum and the local checks for a generalized linear model of tier
#'   T1; the local checks for tiers T2 and U; and for tier T3 the local
#'   checks and a search: 16 starts around the default start, none of
#'   which ends higher than the fit, or the fit from a higher end where
#'   one is found (`starts` in [frmtmb_control()]). A fit
#'   whose projected gradient stays below `grad_tol` is not measured
#'   further, and on tier T3 a higher maximum that no start reaches is not
#'   found.
#' @srrstats {RE3.1} Those diagnostics are `warning()` conditions, so
#'   `suppressWarnings()` silences them, and the returned object still
#'   carries enough to identify the failure: `fit$opt$convergence` and
#'   `fit$opt$message` hold the optimizer verdict, and [diagnose()]
#'   recomputes the gradient, the Hessian verdict, separation, singular
#'   variance components, and predictor scaling on demand.
#' @srrstats {RE4.0} The return value is a model object of class
#'   `frmtmb_fit`, with the standard `stats` accessor methods defined
#'   for it.
#' @srrstats {RE4.1} `dry_run` generates the model object without fitting
#'   it: `"spec"` returns the parsed representation without touching
#'   `data`, and `"frame"` returns the assembled design matrices and the
#'   parameter template. Both are useful for batch setup and for
#'   inspecting what a formula compiled to.
#' @srrstats {RE4.4} The model specification is recoverable as a formula
#'   through `formula()`, and the original call through `fit$call`.
#' @srrstats {RE4.5} The number of observations used is returned by
#'   `nobs()`, and the rows dropped by `na.action` by `na.action()`.
#' @srrstats {RE4.8} The response and its metadata are retained on the
#'   fit: `fit$frame$y` holds the response per response name,
#'   `fit$frame$y_levels` the original factor levels for ordinal and
#'   categorical responses, and `fit$frame$aterm_values` the addition
#'   terms (`weights`, `trials`, `cens`, `trunc_lb` and `trunc_ub`,
#'   `se`, `vint` and `vreal`, `mi`). An offset belongs to one linear
#'   predictor rather than to the response, so it is kept there, as
#'   `fit$frame$linpreds[[k]]$offset`.
#'   `model.frame()` returns the stored model frame with its row names.
#' @srrstats {RE4.17} `print()` on a `frmtmb_fit` summarizes the model
#'   input (family, formula, grouping structure) and the fitted
#'   coefficients.
#' @srrstats {RE4.18} A distinct `summary()` method is implemented, and it
#'   is computationally non-trivial: with the default `se = FALSE` it
#'   triggers the deferred `RTMB::sdreport()` that produces the standard
#'   errors, then forms z and p values, variance components, group
#'   counts, information criteria, residual correlations, and smooth
#'   effective degrees of freedom. The report is cached on the fit, so a
#'   second `summary()` is cheap.
#'
#' @examples
#' \dontrun{
#' data(sleepstudy, package = "lme4")
#' fit <- frm(bf(Reaction ~ Days + (Days | Subject)) + gaussian(),
#'               data = sleepstudy)
#' summary(fit)
#' }
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.5)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' summary(fit)
#' fixef(fit)
#' VarCorr(fit)
#'
#' # distributional regression: model sigma too
#' fit2 <- frm(bf(y ~ x + (1 | g), sigma ~ x) + gaussian(), data = dd)
#' anova(fit, fit2)
#'
#' # a nonlinear model: discover the names, edit, fit. A nonlinear body
#' # is undefined at the zero start, so `start` is not optional here.
#' nd <- data.frame(t = rep(seq(0, 10, length.out = 25), 4))
#' nd$y <- 8 * (1 - exp(-nd$t / 3)) + rnorm(nrow(nd), 0, 0.3)
#' nf <- bf(y ~ asym * (1 - exp(-t / lrc)), asym ~ 1, lrc ~ 1,
#'          nl = TRUE) + gaussian()
#' st <- par_template(nf, data = nd)
#' st
#' st$beta[["asym_(Intercept)"]] <- 5
#' st$beta[["lrc_(Intercept)"]] <- 1
#' fixef(frm(nf, data = nd, start = st))
#'
#' # or let a located prior place the same starts, brms-style
#' fixef(frm(nf, data = nd,
#'           prior = prior(normal(5, 5), nlpar = "asym") +
#'             prior(normal(1, 5), nlpar = "lrc")))
#' @export
frm <- function(formula, data, family = NULL, REML = FALSE, start = NULL,
                control = frmtmb_control(), se = FALSE,
                na.action = stats::na.omit,
                prior = NULL, quadrature = FALSE, importance = 0L,
                data2 = list(), dry_run = NULL, verbose = FALSE,
                drop_unused_levels = TRUE, threshold = NULL) {
  if (!is.null(threshold)) {
    frm_refuse_threshold(substitute(family), family, threshold,
                         names(sys.call()), formula)
  }
  cl <- match.call()
  # A refit from update() or drop1() passes the fit's data by value,
  # with what the refit must keep from the fit in an attribute: the
  # call to record, which names the data as the original call did, and
  # the frozen bases and NA rows of the fit (refit_channel()). It is
  # read only for the formula, family and rows it was made for, and
  # dropped otherwise: an edited call or reused data is another model
  refit <- if (!missing(data)) refit_channel_for(data, formula, family)
  if (!missing(data) && !is.null(attr(data, "frmtmb_refit"))) {
    attr(data, "frmtmb_refit") <- NULL
  }
  if (!is.null(refit[["call"]])) cl <- refit[["call"]]
  # a brms prior object is translated at the boundary, so nothing
  # downstream sees anything but a frmtmb_priorlist
  prior <- as_priorlist(prior)
  check_prior_slots(prior)
  # brms's (flat) on a slot, set_prior("") or a (flat) table row with no
  # bound, applies nothing on frm()'s route, so a prior made only of
  # those leaves an ML fit an ML fit
  prior <- drop_flat_slots(prior)
  # Every one of these used to be read through isTRUE() or an empty
  # names() loop, so a flag set by mistake either fitted a DIFFERENT
  # model in silence or died with an obscure downstream error (REML
  # reached as.logical() inside fit_assembled).
  # `verbose` is deliberately not among them: it takes integer
  # levels as well as TRUE/FALSE and documents that it ignores anything
  # else (see verbose_level()).
  check_flag(REML, "REML")
  check_flag(se, "se")
  check_flag(quadrature, "quadrature")
  check_flag(drop_unused_levels, "drop_unused_levels")
  check_count(importance, "importance", min = 0L)
  if (!is.null(dry_run)) {
    check_string_choice(dry_run, "dry_run", c("spec", "frame", "objective"))
  }
  if (!is.null(start)) {
    check_named_list(start, "start", "start = list(beta = c(0, 1))")
  }
  # a list is not enough: control = list() passes is.list() and then
  # reaches seq_len(NULL) inside the optimizer loop, where the message
  # is "argument must be coercible to non-negative integer"
  if (!is.list(control)) {
    frm_stop("`control` must be a list from frmtmb_control(), not ",
             arg_desc(control), call. = FALSE)
  }
  ctl_need <- c("optimizer", "optCtrl", "restarts", "grad_tol")
  if (!all(ctl_need %in% names(control))) {
    frm_stop("`control` must come from frmtmb_control(); this list is missing ",
             paste(setdiff(ctl_need, names(control)), collapse = ", "),
             call. = FALSE)
  }
  if (!is.function(na.action) && !is.character(na.action)) {
    frm_stop("`na.action` must be a function such as stats::na.omit, or its ",
             "name as a string, not ", arg_desc(na.action), call. = FALSE)
  }
  data2 <- validate_data2(data2)
  # frmtmb_control() leaves verbose unset (NULL), so an explicit control
  # value always wins over the frm() shortcut
  control$verbose <- control$verbose %||% verbose
  vb <- verbose_level(control)
  # `.` is expanded once, against this data. The stored call carries
  # the expanded formula, so update(newdata =) refits the same model
  # rather than expanding `.` again against the new data, as brms's
  # update.brmsfit() reuses object$formula
  raw <- if (inherits(formula, c("frmtmb_formula", "frmtmb_mvformula"))) {
    formula
  } else {
    bf(formula)
  }
  expanded <- expand_dot_bform(raw, data)
  if (!identical(expanded, raw)) {
    # a plain formula stays one, so the call prints as `y ~ x1 + x2`
    plain <- !inherits(formula, c("frmtmb_formula", "frmtmb_mvformula")) &&
      inherits(expanded, "frmtmb_formula")
    cl$formula <- if (plain) expanded$formula else expanded
  }
  bform <- as_bform(expanded, family)
  # a family whose parameter vocabulary is a property of the data
  # (categorical()'s one predictor per observed category) becomes
  # concrete here, before the grammar that names those dpars is parsed
  written <- bform
  bform <- resolve_deferred_families(bform, data)
  # update(newdata = ) resolves the family again from the new data
  if (!identical(written, bform)) attr(bform, "frmtmb_written") <- written

  if (vb) t0 <- vb_now()
  spec <- parse_spec(bform)
  if (vb) vb_stage("parse", t0)
  if (identical(dry_run, "spec")) return(spec)

  if (vb) t0 <- vb_now()
  frame <- assemble_frame(spec, data, na.action = na.action,
                          sparse_x = isTRUE(control$sparse_x),
                          data2 = data2,
                          drop_unused_levels = drop_unused_levels,
                          predvar_map = refit[["predvar_map"]],
                          refit_na_action = refit[["na_action"]])
  frame <- frame_keep_response(frame, refit[["response"]])
  if (vb) vb_stage("frame", t0, vb_frame_detail(frame))
  # brms's `data_name` attribute: the data as the call spelled it, which
  # update(newdata = ) re-records. A value passed by do.call() has no
  # spelling, and deparsing a whole data frame to get one would cost
  # time in proportion to its rows, so it records a descriptor of the
  # value instead (data_name_of())
  dn <- if (!is.null(refit[["call"]])) cl[["data"]] else substitute(data)
  if (!is.null(frame[["data_frame"]])) {
    attr(frame[["data_frame"]], "data_name") <- data_name_of(dn, data)
  }
  # A family with a `family_finalize` slot derives itself from the
  # response during assembly, and the fit stores the spec separately
  # from the frame, so family(fit) would otherwise report the family as
  # written rather than the one that was taped.
  spec <- carry_finalized_responses(spec, frame)
  # a refcat = NA family's degrees of freedom are its reference twin's,
  # counted once here, so that logLik() never assembles a frame
  # (loglik_df()); a refit on the fit's own rows gives the twin the
  # fit's bases and NA rows, as it gives the refit
  frame[["refcat_first_outer"]] <- refcat_first_outer(
    spec, bform, data, na.action, data2, drop_unused_levels,
    predvar_map = refit[["predvar_map"]],
    refit_na_action = refit[["na_action"]])
  # a structure that loses a variance's standard error by construction
  # has said so; se_check() reads this rather than saying it again. Its
  # verdicts are the certificate's: they join the fit's below, and are
  # said on the way out where no fit takes them
  re_col <- cert_collect(check_re_structure(spec, frame, control))
  attr(frame, "se_explained") <- re_col$value
  re_recs <- re_col$records
  if (length(re_recs)) on.exit(cert_emit(re_recs), add = TRUE)
  suggest_bernoulli(spec, frame)
  if (identical(dry_run, "frame")) return(frame)
  # a prior update() carried over from the original fit, marked as
  # brms marks it: what the new model cannot take is dropped here
  prior <- prior_drop_unmatched(prior, spec, frame)
  # a quantile_elf() model's group-level terms are integrated by
  # quadrature where the rule can, unless the call says otherwise
  # (elf_quad_route(), elf_quad_attempt())
  quad_auto <- missing(quadrature) &&
    elf_quad_route(spec, frame, importance, dry_run)
  if (quad_auto) quadrature <- TRUE
  # frm_sample() runs the check itself, against the priors it samples
  # under, which it resolves after this unfitted object exists
  if (!identical(dry_run, "objective")) {
    # a table's restated interval (lb = 0 on sd) boxes nothing, and an
    # ML fit given only such rows stays an ML fit
    prior <- drop_unbounding_slots(prior, spec, frame)
    check_weights_unbounded(spec, frame, prior, exact = isTRUE(quadrature))
    check_ald_laplace(spec, frame, prior,
                      exact = isTRUE(quadrature) || importance > 0)
    latres_refuse_laplace(spec, frame)
    mixture_refuse_slopes(spec, frame)
  }

  # the caller's `start`, not a saddle restart's moved one, decides the
  # body start (gp_start_scan()); the start check's refit is not cold
  run <- function(st, announce, gp_body = is.null(start)) {
    fit_assembled(spec, frame, bform, cl, REML = REML, start = st,
                  control = control, se = se, lower = NULL, upper = NULL,
                  prior = prior, quadrature = quadrature,
                  importance = importance, data2 = data2,
                  objective_only = identical(dry_run, "objective"),
                  # the user's own call is the one place a placed start is
                  # news; refit(), influence and the pre-fit are not
                  announce_start = announce, check_se = TRUE,
                  gp_body = gp_body)
  }
  has_body <- any(vapply(frame[["linpreds"]], function(lp) {
    !is.null(lp[["nl_body"]])
  }, NA))
  # iter.max = 0 asks for the objective at the start: a restart under the same
  # control would return a moved start as if it had climbed there
  fit_of <- function(st = start, gp_body = is.null(start)) {
    run_st <- function(s, announce) run(s, announce, gp_body)
    if (!has_body || identical(dry_run, "objective") ||
          isTRUE(control[["optCtrl"]][["iter.max"]] == 0)) {
      run_st(st, TRUE)
    } else {
      # the fit returned can be a refit (a sign probe's, a saddle
      # restart's), which runs unannounced: its gp() warnings are said
      # here, after the sawtooth scan it skipped (elf_scan_late()): a fit
      # on a tooth is no maximum, and its white limit is not told
      gp_end_warn(elf_scan_late(nl_fit_probed(run_st, frame, st, prior),
                                control))
    }
  }
  # the tier of the model, read from its spec before the fit: the start
  # check runs after the fit where it asks for starts (R/cert-starts.R),
  # and the conditions of that first fit wait until the check says which
  # fit is reported
  n_starts <- if (is.null(dry_run)) {
    cert_starts_count(control, tryCatch(cert_tier(list(
      spec = spec, frame = frame, prior = prior, REML = REML,
      control = control, importance = if (importance > 0L) importance)),
      error = function(e) NA_character_))
  } else {
    0L
  }
  held <- cert_hold_buffer(n_starts > 0L && !vb)
  # the verdicts of the fit are taken as they come and said once, at its
  # end, one condition per level of its certificate (R/cert.R)
  col <- cert_hold(held, cert_collect({
    fit <- if (quad_auto) elf_quad_attempt(fit_of) else fit_of()
    if (is.null(fit)) {
      # the rule refused the model: the Laplace fit a call with
      # quadrature = FALSE makes, with its checks
      quadrature <- FALSE
      check_weights_unbounded(spec, frame, prior)
      check_ald_laplace(spec, frame, prior, exact = importance > 0)
      fit <- fit_of()
    }
    fit
  }))
  fit <- col$value
  recs <- c(re_recs, col$records)
  re_recs <- list()
  if (n_starts > 0L) {
    # the structure's verdicts hold for a refit of the same model
    sc <- cert_starts_route(fit, recs, recs[seq_along(re_col$records)],
                            n_starts, held, function(st) {
                              fit_of(st, gp_body = FALSE)
                            })
    fit <- sc$fit
    recs <- sc$records
  }
  if (inherits(fit, "frmtmb_fit") && !is.null(fit$opt)) {
    cb <- cert_build(fit, recs)
    fit[["cert"]] <- cb$cert
    recs <- cb$records
  }
  cert_emit(recs)
  # update() refits with these values: the stored call names them as the
  # user wrote them, and a name local to a function that made the fit is
  # gone where update() is called, or names another object there
  if (inherits(fit, "frmtmb_fit")) {
    fit[["refit_args"]] <- list(na.action = na.action, se = se,
                                verbose = verbose)
  }
  fit
}

#' The refusal of `frm(threshold = )`, which names the family argument
#' the threshold structure belongs to. brms 1.x read `threshold` from
#' `brm()`, so a ported call (the JSS overview vignette's `fit3`) still
#' passes it there, and brms 2.23.0 stops with "passing unknown
#' arguments: threshold" on the same line. The family is named from the
#' call where it can be, so the message gives the line to write.
#'
#' R matches a named argument to a formal by its prefix, so `thres = 1`
#' (brms's `thres()` is a formula term, not an argument) reaches this
#' formal too. A call that wrote such a prefix and never `threshold`
#' gets the error R gave it before the formal existed. A prefix passed
#' on through another function's dots (`frm_multiple(thres = 1)`) is not
#' visible in this call, and is refused as `threshold`.
#'
#' @noRd
frm_refuse_threshold <- function(fexpr, family, threshold, call_names,
                                 formula = NULL) {
  call_names <- call_names %||% character(0)
  pref <- call_names[nzchar(call_names) & call_names != "threshold" &
                       startsWith("threshold", call_names)]
  if (!"threshold" %in% call_names && length(pref)) {
    frm_stop("unused argument (", pref[1L], " = ", deparse1(threshold),
             ")", call. = FALSE)
  }
  ord <- c("cumulative", "sratio", "cratio", "acat", "hurdle_cumulative")
  nm <- if (is.character(family) && length(family) == 1L) {
    family
  } else if (is.list(family) && is.character(family[["family"]])) {
    family[["family"]]
  } else if (is.name(fexpr)) {
    as.character(fexpr)
  } else if (is.call(fexpr)) {
    deparse1(fexpr[[1L]])
  }
  # bf(y ~ x) + cumulative() carries the family in the formula
  if (is.null(nm) && is.list(formula) && is.list(formula[["family"]])) {
    nm <- formula[["family"]][["family"]]
  }
  nm <- sub("^.*::", "", nm %||% "")
  val <- if (is.character(threshold) && length(threshold) == 1L) {
    threshold
  } else {
    "equidistant"
  }
  frm_stop("frm() has no `threshold` argument: the threshold structure is ",
           "an argument of the ordinal family, as in brms 2.23.0, whose ",
           "brm() refuses it too (\"passing unknown arguments: ",
           "threshold\"); brms 1.x took it in brm(). Write family = ",
           if (nm %in% ord) nm else "cumulative", "(threshold = \"", val,
           "\")",
           if (!nm %in% ord) {
             paste0(", with the ordinal family of the model: ",
                    paste0(ord, "()", collapse = ", "))
           },
           call. = FALSE)
}

# --- verbose progress reporting --------------------------------------
# Stage lines go through message(): suppressMessages() silences them and
# they can never contaminate stdout results. Every call site is guarded
# by an `if (vb)` so a default fit does no clock reads and builds no
# strings. Nothing here reaches inside the tape - per-evaluation
# printing would dominate the fit it is meant to measure.

#' Resolved level: 0 = silent, 1 = stage progress, 2 = also the
#' optimizer's own iteration trace.
#'
#' @noRd
verbose_level <- function(control) {
  v <- control$verbose
  if (is.null(v) || isFALSE(v)) return(0L)
  if (isTRUE(v)) return(1L)
  v <- suppressWarnings(as.integer(v)[1L])
  if (is.na(v) || v < 0L) 0L else v
}

#' The clock every verbose timing reads: elapsed seconds as one number.
#'
#' @noRd
vb_now <- function() proc.time()[["elapsed"]]

#' One progress line with the package prefix, through `message()`.
#'
#' @noRd
vb_say <- function(...) frm_message("frmtmb: ", ...)

#' One timed stage line, shaped `"frmtmb: <stage> [1.23s]: <detail>"`.
#'
#' @noRd
vb_stage <- function(stage, t0, detail = NULL) {
  frm_message("frmtmb: ", stage, " [", sprintf("%.2f", vb_now() - t0), "s]",
              if (is.null(detail)) "" else paste0(": ", detail))
}

#' A count and its noun, with the plural `s` only when the count needs
#' one.
#'
#' @noRd
vb_plural <- function(n, what) {
  paste0(n, " ", what, if (n != 1L) "s")
}

#' The size of an assembled frame in one clause: observations, linear
#' predictors, and random-effect blocks. The detail of the "frame" stage
#' line.
#'
#' @noRd
vb_frame_detail <- function(frame) {
  paste0(frame[["n_obs"]], " obs, ",
         vb_plural(length(frame[["linpreds"]]), "linear predictor"), ", ",
         vb_plural(length(frame[["re_blocks"]]), "random-effect block"))
}

#' First line of a fit: the family and every mode that changes what the
#' optimizer is solving, so a slow log says which problem it is timing.
#'
#' @noRd
vb_fit_detail <- function(spec, REML, control, quadrature, prior,
                          importance = 0L,
                          autoscaled = isTRUE(control$autoscale)) {
  fams <- vapply(spec$responses, function(r) r$family[["family"]] %||% "?", "")
  opt <- control$optimizer %||% "nlminb"
  if (is.function(opt)) opt <- "custom"
  flags <- c(if (isTRUE(REML)) "REML" else "ML",
             if (isTRUE(control$profile)) "profile",
             if (isTRUE(quadrature)) "quadrature",
             if (importance > 0L) paste0("importance ", importance),
             # what ran, not what was asked: the default engages it too
             if (isTRUE(autoscaled)) "autoscale",
             if (!is.null(prior)) "prior")
  paste0(paste(unique(fams), collapse = " + "), ", ",
         paste(flags, collapse = ", "), ", ", opt)
}

#' An optimizer result in one clause: the objective, plus the status code
#' when the optimizer did not report success and the count of non-finite
#' trials when there were any.
#'
#' @noRd
vb_opt_detail <- function(opt) {
  paste0("objective ", format(opt$objective, digits = 8),
         if (opt$convergence != 0) {
           paste0(", convergence ", opt$convergence)
         },
         # the NA/NaN warning these trials used to raise is gone (see
         # nlminb_trial_fn()), so the trace is where a user watching the
         # optimizer still sees them
         if (isTRUE(opt$nonfinite_trials > 0L)) {
           paste0(", ", vb_plural(opt$nonfinite_trials,
                                  "non-finite trial"))
         })
}

#' verbose >= 2 turns on the optimizer's own iteration trace, unless the
#' user already asked for one. That trace is printed by nlminb/optim
#' themselves and so goes to stdout, not through message(); a custom
#' optimizer receives optCtrl untouched.
#'
#' @noRd
vb_trace_ctrl <- function(optCtrl, optimizer) {
  optCtrl <- optCtrl %||% list()
  if (!is.null(optCtrl[["trace"]])) return(optCtrl)
  if (identical(optimizer, "nlminb")) {
    optCtrl$trace <- 1L
  } else if (identical(optimizer, "optim")) {
    optCtrl$trace <- 1L
    if (is.null(optCtrl[["REPORT"]])) optCtrl$REPORT <- 1L
  }
  optCtrl
}

#' Fitting core shared by frm() and refit(): objective build through the
#' convergence check. A non-NULL `template` bypasses make_start (warm
#' starts when refitting to a new response).
#'
#' `objective_only = TRUE` stops one step before the optimizer and hands
#' back an UNFITTED object carrying the taped objective, the starting
#' template and the resolved bounds. `frm_sample()` on a formula needs
#' exactly that: NUTS wants the density, not the mode, and every guard
#' above the optimizer (REML, quadrature and the structured families'
#' own refusals) still has to run. The autoscale pre-fit is skipped, because
#' it is an optimization and there is nothing here to warm-start. The
#' sampler reads `beta` as itself, so an integrated one is taped in the
#' design's coordinates (beta_whitener()) only with `whiten`; the object
#' then carries them as `beta_whiten`.
#'
#' @noRd
fit_assembled <- function(spec, frame, bform, cl, REML, start, control,
                          se, lower, upper, prior, quadrature,
                          importance = 0L,
                          template = NULL, data2 = list(),
                          objective_only = FALSE,
                          whiten = !objective_only,
                          announce_start = FALSE,
                          check_se = announce_start,
                          gp_body = is.null(start),
                          starts_cold = is.null(start) && is.null(template),
                          gp_relin = NULL,
                          multistart = TRUE,
                          beat = NULL) {
  lower_arg <- lower
  upper_arg <- upper
  # The user's own cold start: no caller start and no refit's warm start.
  # The autoscale choice passes its call's answer to both of its fits, so
  # the fit seeded by the pre-fit counts as cold there, as it does when the
  # pre-fit seeds the fit alone. Only such a fit pays for the searches
  # that look past its first optimum: the mixture starts
  # (mixture_starts()), the second reading of a gp() body
  # (gp_start_scan()) and the restart at a prior's location
  # (prior_conflict_escape()). refit(), influence(), anova()'s ML refit
  # and frm_allfit() hand a template or a start, or set starts = 0 and
  # announce nothing, so none of the three runs there; refit() asks for
  # the gp() readings alone (`gp_relin`).
  cold_start <- starts_cold
  vb <- verbose_level(control)
  n_imp <- as.integer(importance %||% 0L)
  # every fit, the deletion refits of influence() among them; the sampler
  # reads the objective of every row (objective_only)
  if (!objective_only) {
    frame <- mi_ml_frame(frame)
    check_mi_laplace(frame)
    if (!is.null(template) &&
          length(template[["miss"]]) !=
            length(frame[["par_template"]][["miss"]])) {
      template[["miss"]] <- frame[["par_template"]][["miss"]]
    }
  }
  ascale <- if (!objective_only) autoscale_decide(frame, control, REML)
  # a random slope centered exactly is fitted from each of its starts and
  # the highest maximum kept (autoscale_starts()); each start is this
  # function again, which says its own messages
  st <- if (!objective_only && is.null(template) && multistart) {
    autoscale_starts_plans(frame, control, REML, quadrature, n_imp, ascale)
  }
  if (!is.null(st)) {
    # the default's own start runs its standard-error check as before;
    # another start's is run once it is kept
    fit <- autoscale_starts(
      function(ctl, tpl, own = FALSE, beat = NULL) {
        fit_assembled(spec, frame, bform, cl, REML = REML, start = start,
                      control = ctl, se = se, lower = lower_arg,
                      upper = upper_arg, prior = prior,
                      quadrature = quadrature, importance = importance,
                      template = tpl, data2 = data2,
                      announce_start = announce_start,
                      check_se = own && check_se,
                      gp_body = gp_body, starts_cold = cold_start,
                      gp_relin = gp_relin, multistart = FALSE, beat = beat)
      },
      function(plan) {
        autoscale_prefit(spec, frame, bform, cl, REML = REML, start = start,
                         control = control, lower = lower, upper = upper,
                         prior = prior, quadrature = quadrature, plan = plan)
      }, control, st, vb)
    other <- isTRUE(attr(fit, "autoscale_start"))
    attr(fit, "autoscale_start") <- NULL
    if (check_se && other) {
      se_check(fit, control)
      latres_limit_report(fit, control)
    }
    return(fit)
  }
  # said once per fit, by the call that runs the pre-fit, and not by the
  # refits that are handed its template; also where nothing is planned,
  # because a slope autoscale cannot rescale is then the one left
  if (!objective_only && is.null(template)) {
    autoscale_note_unscaled(frame, ascale, control)
  }
  if (vb) {
    t_fit <- vb_now()
    vb_say("fit: ", vb_fit_detail(spec, REML, control, quadrature,
                                  prior, n_imp,
                                  autoscaled = !is.null(ascale)))
  }
  prefit_seeded <- FALSE
  pre_kept <- NULL
  if (!is.null(ascale) && is.null(template)) {
    # two-stage warm start: fit the standardized frame, back-transform
    # the optimum, and continue below as the ordinary unscaled fit
    # (see R/autoscale.R). Doubles the (cheap) optimization. A caller
    # template (refit and friends) skips the pre-fit but keeps the
    # plan, so the optimizer and sdreport still run in natural units.
    if (vb) t0 <- vb_now()
    pre <- autoscale_prefit(spec, frame, bform, cl, REML = REML,
                            start = start, control = control,
                            lower = lower, upper = upper, prior = prior,
                            quadrature = quadrature, plan = ascale)
    if (vb) vb_stage("autoscale pre-fit", t0)
    verdict <- autoscale_prefit_verdict(pre, control, vb)
    if (identical(verdict, "choose")) {
      # the standard-error check runs once, on the fit that is kept; its
      # warning must not take part in choosing it
      fit <- autoscale_choose(
        function(ctl, tpl) {
          fit_assembled(spec, frame, bform, cl, REML = REML, start = start,
                        control = ctl, se = se, lower = lower_arg,
                        upper = upper_arg, prior = prior,
                        quadrature = quadrature, importance = importance,
                        template = tpl, data2 = data2,
                        announce_start = announce_start, check_se = FALSE,
                        gp_body = gp_body,
                        starts_cold = cold_start)
        }, control, pre$template, vb)
      if (check_se) {
        se_check(fit, control)
      }
      return(fit)
    }
    if (isTRUE(verdict)) {
      template <- pre$template
      prefit_seeded <- TRUE
      pre_kept <- pre
    } else {
      # the plain fit, exactly as autoscale = FALSE runs it
      ascale <- NULL
    }
  }
  if (vb) t0 <- vb_now()
  nll <- build_objective(frame)
  nll_bare <- nll
  # also read by make_start(): a prior's location places a nonlinear
  # parameter's starting value
  prior_entries <- NULL
  open_ends <- NULL
  if (!is.null(prior)) {
    # MAP / regularized ML: the optimized objective includes the prior
    # terms; logLik() takes them off again (fit_log_prior())
    ri <- resolve_prior_input(list(frame = frame, spec = spec), prior)
    prior_entries <- ri$entries
    check_map_dirichlet(ri$entries)
    open_ends <- ri[c("open_lower", "open_upper", "inf_lower", "inf_upper",
                      "end_labels")]
    if (length(ri$entries)) {
      nll0 <- nll
      nlp <- neg_log_prior_fn(ri$entries)
      nll <- function(pars) nll0(pars) + nlp(pars)
      # importance = rebuilds the data's part draw by draw, and adds this
      attr(nll, "neg_log_prior") <- nlp
    }
    # The prior is the ONLY source of bounds now that frm() has no
    # lower/upper of its own. `lower`/`upper` still arrive from the
    # refit paths (allfit, anova, influence, simulate), which forward
    # the box a fit was built with alongside its prior; those two agree
    # by construction, so the merge is idempotent there and exists to
    # keep a caller that forwards only the box from losing it.
    if (length(ri$lower)) {
      lower <- utils::modifyList(as.list(ri$lower),
                                 as.list(lower %||% c()))
      lower <- unlist(lower)
    }
    if (length(ri$upper)) {
      upper <- utils::modifyList(as.list(ri$upper),
                                 as.list(upper %||% c()))
      upper <- unlist(upper)
    }
  }
  if (is.null(template)) {
    template <- make_start(frame, start, prior_entries,
                           announce = announce_start, nll = nll_bare)
  } else if ((prefit_seeded || cold_start) && announce_start) {
    # the pre-fit's template replaces the cold start, and with it the
    # one place that says where a nonlinear start came from; say it
    # once, as the plain fit does. The seeded fit of autoscale_choose()
    # says it too, so that each candidate carries its own messages
    make_start(frame, start, prior_entries, announce = TRUE)
  }

  # [[ ]] to avoid $ partial matching ("b" matching "beta" in GLMs)
  random <- c(if (!is.null(template[["b"]])) "b",
              if (!is.null(template[["miss"]])) "miss")
  if (REML) random <- c(random, "beta")
  if (!length(random)) random <- NULL

  # A family whose likelihood does not factorize over rows refuses the
  # fitting options its own structure says it cannot answer, in its own
  # words: each of REML, quadrature and profiling integrates something
  # out with a Laplace approximation about a single inner mode, which a
  # structured likelihood either has no definition for or has several
  # of. The structure also gets to look at where the fit STARTS, which
  # is where a multimodal likelihood's traps are.
  check_structure_fit(spec, frame, template, REML, quadrature, control)
  # ps() blocks refuse the same three options for a reason of their
  # own: each integrates out something a penalized block has already
  # put inside the Laplace approximation.
  check_ps_fit(frame, REML, quadrature, control)

  # The importance correction reweights the SAME Laplace integral, so
  # every guard the Laplace fit passes still applies and only the
  # correction's own restrictions are added here, before any tape.
  if (n_imp > 0L) {
    check_importance_scope(spec, frame, template, REML, quadrature, control)
  }

  integrate <- NULL
  qnest <- NULL
  if (isTRUE(quadrature)) {
    if (!is.null(template[["miss"]])) {
      # the latent values of mi() and me() are one integral per value,
      # not the one scalar random effect the rule integrates
      frm_stop("quadrature = TRUE cannot be combined with ",
               if (is.null(frame[["me"]])) "mi()" else "me() or mi()",
               call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    # The Gauss-Kronrod rule integrates whatever density the tape
    # produces, so a scalar Student-t latent is in scope. There the
    # result is EXACT rather than approximate, which makes
    # quadrature = TRUE the recommended check on a t-block Laplace fit
    # (see ?frmtmb-student-re).
    scalar_iid <- vapply(frame[["re_blocks"]], function(bk) {
      bk[["dim"]] == 1L &&
        bk[["covstruct"]] %in% c("us", "diag", "homdiag", "us_t", "diag_t")
    }, TRUE)
    if (!length(scalar_iid) || !all(scalar_iid)) {
      bad <- frame[["re_blocks"]][!scalar_iid]
      lab <- if (length(bad)) {
        tryCatch(block_term_as_written(bad[[1L]]),
                 error = function(e) bad[[1L]][["term_label"]])
      }
      # a two-coefficient diagonal block is the same model as two scalar
      # blocks over its factor, which the nested rule integrates
      split2 <- length(bad) && bad[[1L]][["dim"]] == 2L &&
        bad[[1L]][["covstruct"]] %in% c("diag", "homdiag")
      frm_stop("quadrature = TRUE integrates scalar random intercepts and ",
               "slopes, one coefficient per level of a block (a ",
               "dimension-1 us, diag or homdiag term), and ",
               if (is.null(lab)) "this model has no such block" else {
                 paste0("`", lab, "` ", if (bad[[1L]][["dim"]] > 1L) {
                   paste0("has ", bad[[1L]][["dim"]], " coefficients per ",
                          "level")
                 } else {
                   paste0("has the '", bad[[1L]][["covstruct"]], "' ",
                          "structure")
                 })
               },
               if (split2) {
                 paste0(". Its two uncorrelated coefficients are the ",
                        "same model as two terms, (1 | g) + (0 + x | g), ",
                        "which quadrature integrates as nested blocks")
               },
               ". Fit with quadrature = FALSE, the Laplace approximation",
               call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    # the rule integrates one random effect at a time, and Student-t
    # terms that share a latent scale are not independent at a level
    shared_t <- Filter(function(bk) !is.null(bk[["t_share"]]),
                       frame[["re_blocks"]])
    if (length(shared_t)) {
      frm_stop("quadrature = TRUE integrates one scalar random effect at ",
               "a time, and the Student-t terms of grouping factor '",
               shared_t[[1L]][["group_name"]], "' share one latent scale ",
               "per level, as in brms, so their effects at a level are ",
               "not independent. Fit with the Laplace approximation",
               call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    # a group-level mo() column moves with its simplex, which the
    # quadrature rule's fixed design does not; such a block can be a
    # dim-1 us term, so the message above would name the wrong reason
    if (frame_has_mo_re(frame)) {
      frm_stop("quadrature = TRUE does not support group-level mo() ",
               "terms: the design of such a term changes with the mo() ",
               "simplex, and the quadrature rule needs a fixed design. ",
               "Fit with the Laplace approximation (quadrature = FALSE)",
               call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    if (REML) {
      frm_stop("quadrature = TRUE cannot be combined with REML = TRUE",
               call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    if (length(frame[["autocor"]] %||% list())) {
      # the Gauss-Kronrod rule integrates one scalar random effect
      # against a PRODUCT of per-row densities; an R-side residual is a
      # joint density over each group, so no per-row integrand exists
      frm_stop("quadrature = TRUE cannot be combined with the residual ",
               "correlation term ", frame[["autocor"]][[1L]]$label,
               ": the rule integrates a random effect against ",
               "per-observation densities, and this residual is a joint ",
               "density over each group (cov = TRUE) or gives each row a ",
               "mean that reads the residuals of earlier rows (cov = ",
               "FALSE). Use quadrature = FALSE (Laplace) or REML = TRUE",
               call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    # The truncation normalizer is log(F(ub) - F(lb)) over plain CDFs.
    # The Gauss-Kronrod nodes reach random-effect values where that
    # difference underflows to exactly zero while the density itself is
    # still representable, so the integrand is +Inf there and the
    # marginalized objective comes back -Inf - at the Laplace optimum
    # as well as at the starting values. Laplace never leaves the
    # neighborhood of the mode and is unaffected. Refusing beats
    # reporting logLik = +Inf as a converged fit.
    trunc_resp <- names(which(vapply(
      frame[["aterm_values"]],
      function(a) !is.null(a$trunc_lb) || !is.null(a$trunc_ub), TRUE)))
    if (length(trunc_resp)) {
      frm_stop("quadrature = TRUE cannot be combined with trunc() (",
               paste(trunc_resp, collapse = ", "), "): the truncation ",
               "normalizer underflows at the Gauss-Kronrod nodes and the ",
               "marginalized objective is unbounded. Use quadrature = ",
               "FALSE (Laplace), REML = TRUE, or ",
               "frmtmb_control(profile = TRUE)", call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    # adaptive Gauss-Kronrod marginalization per scalar random effect
    # (TMB's experimental `integrate`; the nAGQ analogue - matches
    # glmer(nAGQ = 25) in tests). Spec replicated from TMB's GK().
    # Two nested blocks on a row take the route of R/quadrature-nested.R
    # instead, which never reads this spec.
    qnest <- quad_check_blocks(frame)
    integrate <- quad_gk_integrate()
  }
  profile_arg <- NULL
  if (isTRUE(control$profile)) {
    if (REML) {
      frm_stop("frmtmb_control(profile = TRUE) cannot be combined with ",
               "REML = TRUE (beta is already integrated)", call. = FALSE)
    }
    if (isTRUE(quadrature)) {
      frm_stop("frmtmb_control(profile = TRUE) cannot be combined with ",
               "quadrature = TRUE", call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    profile_arg <- "beta"
  }
  template_guard <- template
  # An integrated beta on an ill-conditioned design is taped in the
  # design's coordinates, where the inner Hessian is well conditioned
  # (beta_whitener()); the estimates and the sdreport are carried back
  bw <- NULL
  if (whiten && (REML || isTRUE(control$profile)) &&
        is.null(integrate) && n_imp == 0L) {
    bw <- tryCatch(beta_whitener(frame), error = function(e) NULL)
    if (!is.null(bw)) {
      nll <- beta_whiten_nll(nll, bw, jacobian = REML)
      template[["beta"]] <- beta_whiten_map(template[["beta"]], bw,
                                            inv = TRUE)
    }
  }
  # Under integrate= the objective is built in two passes: the plain
  # Laplace tape first, then the marginalized one calibrated at its
  # optimum. See quad_fit() for why. The Laplace objective is kept
  # afterwards because it is the only source of the conditional modes.
  # The importance correction needs the same two-pass shape for the
  # same reason: its proposal IS the Laplace Gaussian, so the Laplace
  # tape has to exist to supply the conditional modes and their
  # Hessian, both while fitting and afterwards for ranef().
  p_units <- predictor_units(frame)
  inner_ctl <- predictor_inner_control(p_units)
  lap_obj <- if (is.null(integrate) && n_imp == 0L) NULL else {
    RTMB::MakeADFun(nll, template, random = random, map = frame[["map"]],
                    silent = TRUE, inner.control = inner_ctl)
  }
  obj <- if (is.null(lap_obj)) {
    gp_tape_scope(frame, RTMB::MakeADFun(
      nll, gp_tape_order(frame, template), random = random,
      map = frame[["map"]], profile = profile_arg, silent = TRUE,
      inner.control = inner_ctl))
  } else lap_obj
  nl_check_body_read(frame, nll_bare, template_guard,
                     nl_guard_gradient(obj, frame, bw))
  if (vb) {
    vb_stage("tape", t0,
             paste0(length(obj$par), " outer, ",
                    length(obj$env$random), " inner parameters"))
  }
  if (objective_only) {
    if (isTRUE(quadrature)) {
      frm_stop("quadrature = TRUE has no unfitted form: the Gauss-Kronrod ",
               "tape is calibrated at a Laplace OPTIMUM, and stopping ",
               "before the optimizer leaves nothing to calibrate it at. ",
               "Sample the Laplace objective instead (quadrature = FALSE)",
               call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    if (n_imp > 0L) {
      frm_stop("`importance` has no unfitted form: the proposal is the ",
               "Laplace Gaussian at a conditional mode, and stopping ",
               "before the optimizer leaves no mode to centre it on. ",
               "Sample the Laplace objective instead (importance = 0)",
               call. = FALSE)
    }
    un <- unfitted_object(spec, frame, obj, template, bform, cl, REML,
                          prior, data2, control, lower_arg, upper_arg)
    if (!is.null(bw)) un$beta_whiten <- bw
    return(un)
  }
  # control must ride along: outer_par_names drops beta under
  # profile = TRUE, and a shim without it misaligns every bound
  bounds <- resolve_bounds(list(frame = frame, REML = REML,
                                control = control), lower, upper)
  bounds$upper <- latres_disp_upper(
    frame, spec, bounds$upper,
    outer_par_map(list(frame = frame, REML = REML, control = control)))
  bounds <- open_end_flags(bounds, open_ends,
                           list(frame = frame, REML = REML,
                                control = control))
  # a badly scaled coefficient has a badly scaled gradient too: judge
  # (and steer) the optimizer in per-parameter natural units
  par_units <- if (!is.null(ascale)) {
    autoscale_units(frame, ascale, names(obj$par))
  }
  su <- smooth_fx_units(frame, names(obj$par))
  if (!is.null(su)) par_units <- (par_units %||% 1) * su
  # a nonlinear coefficient in the units its body moves by (nl_par_units());
  # a whitened or profiled beta is not in the outer vector as itself
  nu <- if (is.null(bw) && !isTRUE(control$profile)) {
    nl_par_units(frame, template_guard, names(obj$par), par_units,
                 prior_entries,
                 curve = isTRUE(attr(start, "frmtmb_nl_probe")))
  }
  if (!is.null(nu)) par_units <- (par_units %||% 1) * nu
  # and a coefficient in the response's units is in them, for the
  # optimizer's steps and for the Hessian the standard errors come from,
  # so the fit of y * c is the fit of y scaled (predictor_units()). A
  # build that stepped in them but kept the Hessian in
  # raw units called (Intercept) and x flat, with the response 1e6
  # times larger, on fits that had reached lme4's maximum: their rows
  # fell under the standard-error check's floor
  ru <- predictor_par_units(frame, names(obj$par), p_units,
                            scaled = if (!is.null(par_units)) par_units != 1)
  if (!is.null(ru)) par_units <- (par_units %||% 1) * ru
  # an ill-conditioned fixed design is stepped in its own coordinates by
  # every optimizer run on this objective (opt_basis(), optimize_obj())
  ob <- opt_basis(frame, obj, control$optimizer)
  if (!is.null(ob)) obj$env$.frmtmb_opt_basis <- ob
  obj$env$.frmtmb_basis_note <- NULL
  # constant case weights scale the objective, not the model, so every
  # optimizer run on it sees it per unit of mean weight (optimize_obj())
  obj$env$.frmtmb_fn_scale <- frame_weight_scale(frame)
  # the optimizer trace rides on the optimizer's own control list, so
  # keep it out of the control stored on the fit (refit and friends
  # reuse that list and must not inherit a trace)
  ctl_opt <- control
  if (vb >= 2L) {
    ctl_opt$optCtrl <- vb_trace_ctrl(control$optCtrl, control$optimizer)
  }
  imp <- NULL
  # shared by the first attempt, every recovery start and every
  # stationary-point escape, so the trials a failed attempt mapped are
  # still in the count the fit reports
  tally <- new.env(parent = emptyenv())
  tally$n <- 0L
  # the restart's record (prior_conflict_escape()), kept apart: the
  # escapes after it each return a fresh optimizer result without it
  pe_restart <- NULL
  if (n_imp > 0L) {
    imp <- importance_fit(nll, template, random, frame[["map"]], lap_obj,
                          ctl_opt, bounds, par_units, frame,
                          imp_n_draw(n_imp), vb)
    obj <- imp$obj
    opt <- imp$opt
  } else if (is.null(integrate)) {
    obj <- gp_start_scan(obj, template, frame, start, to_beta = function(b) {
      if (is.null(bw)) b else beta_whiten_map(b, bw, inv = TRUE)
    }, body = gp_body,
    # the user's own fit from its cold start, and refit() (`gp_relin`),
    # whose new response is a new fit: the autoscale pre-fit and
    # influence() only supply or reuse a start, and the second reading
    # there doubled its cost for nothing
    relin = gp_relin %||% (gp_body && announce_start && cold_start))
    opt <- fit_error_context(
      spec, start, REML, control, quadrature, prior, frame = frame,
      tryCatch(optimize_obj(obj, ctl_opt, bounds, par_units, verbose = vb,
                            tally = tally),
               error = function(e) {
                 rs <- fit_recovery_starts(obj, nll, template, random,
                                           frame[["map"]], frame, start,
                                           ctl_opt, bounds, par_units,
                                           prior_entries)
                 for (lbl in names(rs)) {
                   if (vb) {
                     vb_say("optimizer failed (", conditionMessage(e),
                            "); restarting from ", lbl)
                   }
                   op <- tryCatch(optimize_obj(obj, ctl_opt, bounds,
                                               par_units, verbose = vb,
                                               start_par = rs[[lbl]],
                                               tally = tally),
                                  error = function(e2) NULL)
                   if (!is.null(op)) return(op)
                 }
                 stop(e)
               }))
    opt <- gp_second_descent(obj, opt, ctl_opt, bounds, par_units,
                             verbose = vb, tally = tally)
    # not on the refit of a sign probe's winner: from there a second
    # descent in the body's Jacobian basis ran on along a ridge to the
    # linear limit, to a point whose standard errors read finite, and the
    # fit lost the warning that it is not a maximum (binomial
    # Michaelis-Menten, 4.6 short)
    if (is.null(bw) && !isTRUE(attr(start, "frmtmb_nl_probe"))) {
      opt <- nl_basis_descent(obj, opt, frame, ctl_opt, bounds, par_units,
                              tally, vb)
    }
    # a prior far from the data can leave a higher mode at its location;
    # asked on the user's own cold start, not by a refit handed a mode
    # (its message is said after the mixture starts, which can replace
    # the point it reports)
    if (is.null(bw) && announce_start && cold_start) {
      opt <- prior_conflict_escape(obj, opt, frame, prior_entries, ctl_opt,
                                   bounds, par_units, tally)
      pe_restart <- opt$prior_escape
    }
  } else if (!is.null(qnest)) {
    qf <- quad_nest_fit(nll, template, random, frame[["map"]], lap_obj,
                        ctl_opt, bounds, par_units, frame, qnest, vb)
    obj <- qf$obj
    opt <- qf$opt
    # each round's tape is a rule anchored at one point and is optimized
    # inside a box around it, in natural coordinates (a box is not a box
    # in the basis); the final tape takes the basis, so that the escapes
    # below step in it as the Laplace fit does
    if (!is.null(ob)) obj$env$.frmtmb_opt_basis <- ob
  } else {
    qf <- quad_fit(nll, template, random, frame[["map"]], integrate, lap_obj,
                   ctl_opt, bounds, par_units, frame, vb)
    obj <- qf$obj
    opt <- qf$opt
  }
  qf_par <- opt$par
  # A family that declares a stationary point gets looked at from both
  # sides of it. Not under importance=: its diagnostics (the effective
  # sample size, the proposal) belong to the optimum importance_fit()
  # returned, and replacing that optimum would leave them describing a
  # point the fit no longer reports.
  if (is.null(imp)) {
    # under quadrature quad_fit() and quad_nest_fit() already escaped on
    # the Laplace objective (the rule is anchored there), and each passes
    # a score, its rule anchored at a point; the escape on the rule runs
    # again, and
    # its record must not erase the first one's. The rule's optimum can
    # walk back onto the point after the Laplace escape left it: skipping
    # the rule's escape then left skew normals 1.45 to 6.67 below 0.82.0
    esc_lap <- if (!is.null(integrate)) opt$stationary_escape
    opt <- escape_stationary(obj, opt, frame, ctl_opt, bounds, par_units,
                             verbose = vb, tally = tally,
                             score = if (!is.null(integrate)) qf$score,
                             hold = if (!is.null(integrate) &&
                                          is.null(qnest)) qf$hold)
    # kept also when the rule's escape did not run: a rule fit that did
    # not stop on the point (ALPHAX k = 0) carried no Laplace record
    # beside its own
    if (!is.null(esc_lap)) opt <- stationary_escape_keep(opt, esc_lap)
    # a control list built before the option existed has no entry
    if (!isFALSE(ctl_opt$mo_search)) {
      opt <- mo_search(obj, opt, frame, ctl_opt, bounds, par_units,
                       verbose = vb, tally = tally)
    }
    # a restart above ran on the rule frozen at the old estimate
    if (!is.null(integrate) && is.null(qnest) &&
          !identical(opt$par, qf_par)) {
      qs <- qf$settle(obj, opt)
      obj <- qs$obj
      opt <- qs$opt
      if (isTRUE(opt$stationary_escape[["kept_pulled"]] > 0)) {
        quad_runoff_warn()
      }
    }
    # the nested rule frozen at the loop's estimate read a skew normal's
    # escape 1.26 to 3.14 too high in log-likelihood, at alpha 2.2e6 to
    # 2.3e7, and that was reported: a restart's end is kept only where
    # the rule anchored there gains, and the loop then goes on from it
    if (!is.null(qnest) && !identical(opt$par, qf_par)) {
      if (qf$gains(opt$par)) {
        obj <- NULL
        qf$obj <- NULL
        qs <- qf$settle(opt)
        obj <- qs$obj
        opt <- qs$opt
        qf$info <- qs$info
        qf$msg <- qs$msg
      } else {
        # the rule's escape ran and kept nothing: its record says so
        esc <- opt$stationary_escape
        opt <- qf$opt
        if (!is.null(esc)) {
          esc[intersect(c("gain", "kept_pulled"), names(esc))] <- 0
          opt$stationary_escape <- esc
        }
        if (!is.null(esc_lap)) opt <- stationary_escape_keep(opt, esc_lap)
        obj$fn(opt$par)
      }
    }
    if (is.null(integrate)) {
      # with random effects the Hessian costs 2 p inner solves, so only
      # a near-collinear fixed design pays for it (newton_polish())
      ill <- length(obj$env$random) > 0L && length(opt$par) <= se_reparam_np &&
        predictor_design_kappa(frame) > 1e5
      opt <- newton_polish(obj, opt, bounds, par_units, ctl_opt, ill = ill,
                           frame = frame)
      if (vb && !is.null(opt$polish)) {
        vb_say("Newton steps from the stop: ", opt$polish[["steps"]],
               ", gained ", format(opt$polish[["gain"]], digits = 3),
               " in log-likelihood")
      }
      if (ill) {
        opt <- flat_axis_escape(obj, opt, ctl_opt, bounds, par_units, tally)
      }
    }
  }
  # said once the restarts above have moved the estimate or not
  if (!is.null(qnest) && !is.null(qf$msg)) {
    quad_unsettled_warn(qf$msg)
  }

  # a random slope far out in its column's units is reported at the
  # pre-fit's optimum mapped back, unless the fit from there gains more
  # than the user's objective's own noise (autoscale_route_b()); only
  # where the two objectives are the same model up to a constant. REML
  # and profile integrate or profile beta, which the route leaves to the
  # inner solve: without it a REML fit at a slope ratio of 7e4 stopped
  # where the centered gradient was 1e-2, and its fitted() SEs were
  # 3.4e-4 off the twin's with no warning
  if (!is.null(pre_kept) && is.null(imp) && is.null(integrate) &&
        is.null(qnest) && !length(prior_entries) &&
        !any(is.finite(c(bounds$lower, bounds$upper))) &&
        identical(control$optimizer %||% "nlminb", "nlminb")) {
    rb_opt <- tryCatch(autoscale_route_b(pre_kept, obj, opt, frame, ascale),
                       error = keep_missing(NULL))
    if (!is.null(rb_opt)) opt <- rb_opt
  }

  # Estimates come cheaply from the parameter list at the optimum;
  # sdreport (a quarter of typical fit time) is computed on demand
  # through sdr_of() unless se = TRUE asked for it now.
  # The corrected tape carries no random effects at all, so its
  # parList() has no slot for them; the Laplace inner solve at the
  # corrected optimum is both the source of the conditional modes and
  # a complete parameter list to start from.
  est_at <- function(opt) {
    est <- if (is.null(imp) && is.null(qnest)) {
      obj$env$parList(opt$par)
    } else {
      solved_par_list(lap_obj, opt$par)
    }
    if (!is.null(bw)) est[["beta"]] <- beta_whiten_map(est[["beta"]], bw)
    for (nm in names(frame[["par_template"]])) {
      names(est[[nm]]) <- names(frame[["par_template"]][[nm]])
    }
    # under integrate= (quadrature), parList leaves outer components NA;
    # the optimizer vector is authoritative for them either way
    pn <- names(opt$par)
    for (cp in setdiff(unique(pn), random %||% character(0))) {
      pos <- seq_along(frame[["par_template"]][[cp]])
      if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
        pos <- setdiff(pos, frame[["betad_fixed_idx"]])
      }
      est[[cp]][pos] <- unname(opt$par[pn == cp])
    }
    # the template's order, whatever order the tape holds them in
    est[intersect(names(frame[["par_template"]]), names(est))]
  }
  est <- est_at(opt)
  if (!is.null(integrate)) {
    # integrate= removes the random effects from the tape, so this
    # objective has no conditional modes to report: parList() leaves
    # them NA and slides the outer values into their slots. ranef(),
    # fitted() and predict(newdata =) all read them, so recover them
    # from the inner Newton solve of the Laplace objective at the
    # quadrature optimum.
    inner <- solved_par_list(lap_obj, opt$par)
    for (cp in random) est[[cp]][] <- inner[[cp]]
  }
  check_map_unbounded(opt, bounds)
  opt <- nonfinite_not_converged(opt)
  fit <- structure(
    list(spec = spec, frame = frame, obj = obj, opt = opt, sdr = NULL,
         REML = REML, estimates = est, prior = prior,
         # the entries the objective's prior term was built from, so
         # logLik() subtracts that very term without resolving again;
         # not named prior_*, which `$prior` would partial-match
         resolved_prior = prior_entries,
         bform = bform, call = cl, data = frame[["data_frame"]],
         data2 = data2,
         control = control, quadrature = isTRUE(quadrature),
         importance = imp_record(imp),
         lower = lower_arg, upper = upper_arg, par_units = par_units,
         # whether autoscale's plan steered the optimizer; par_units also
         # carries a smooth's null-space units (smooth_fx_units()), so it
         # cannot say this, and diagnose() reads it
         autoscaled = !is.null(ascale),
         # the caller's own `start`, so frm_allfit() can start each
         # optimizer where this fit started
         start = start,
         cache = new.env(parent = emptyenv())),
    class = "frmtmb_fit"
  )
  # the coordinates an integrated beta was taped in (beta_whitener())
  if (!is.null(bw)) fit$beta_whiten <- bw
  # the pre-fit's tape, which the fit-time checks read as the centered
  # tape (centered_tape0()); dropped at the end of the fit
  if (!is.null(pre_kept$fit$obj)) {
    fit$cache$prefit_obj <- list(obj = pre_kept$fit$obj, plan = ascale,
                                 beta_whiten = pre_kept$fit$beta_whiten)
  }
  # the nested route's nodes and how its re-anchoring ended; post-fit
  # methods that cannot read the frozen tape refuse on it
  if (!is.null(qnest)) fit$quad_nested <- qf$info
  if (is.null(imp) && !is.null(integrate)) {
    esc <- quad_sd_up_escape(fit, ctl_opt, bounds, qf$restart)
    if (!is.null(esc)) {
      if (vb) {
        vb_say("restarted from a larger sd: gained ",
               format(esc$opt$sd_escape[["gain"]], digits = 3),
               " in log-likelihood")
      }
      msg <- if (is.null(qnest)) esc$info$msg else esc$msg
      if (!is.null(msg)) {
        (esc$info$warn %||% quad_unsettled_warn)(msg)
      }
      # the escapes before the restart still describe this fit
      for (nm in c("stationary_escape", "stationary_escape_laplace")) {
        if (is.null(esc$opt[[nm]])) esc$opt[[nm]] <- fit$opt[[nm]]
      }
      obj <- esc$obj
      # the restart's own stop at an infinite-density end, which the
      # check of the first opt above did not see
      check_map_unbounded(esc$opt, bounds)
      opt <- nonfinite_not_converged(esc$opt)
      est <- est_at(opt)
      inner <- solved_par_list(lap_obj, opt$par)
      for (cp in random) est[[cp]][] <- inner[[cp]]
      fit$obj <- obj
      fit$opt <- opt
      fit$estimates <- est
      if (!is.null(qnest)) fit$quad_nested <- esc$info
      # the probe's answers belong to the stop the restart left
      fit$cache <- new.env(parent = emptyenv())
    }
  }
  if (is.null(imp) && is.null(integrate)) {
    # before sd_up_escape(), which then asks of the point it left; a
    # control list built before the option existed has no entry
    ssr <- if (!isFALSE(ctl_opt$smooth_sd_refit)) {
      smooth_sd_refit(fit, ctl_opt, bounds, par_units, tally)
    }
    if (!is.null(ssr)) {
      # the kept run's own stop, which the checks of the first did not see
      check_map_unbounded(ssr, bounds)
      ssr <- nonfinite_not_converged(ssr)
      opt <- newton_polish(obj, ssr, bounds, par_units, ctl_opt, ill = ill,
                           frame = frame)
      if (vb) {
        vb_say("refitted from a smooth's sd across its boundary: gained ",
               format(ssr$smooth_sd_refit[["gain"]], digits = 3),
               " in log-likelihood")
      }
      fit$opt <- opt
      fit$estimates <- est <- est_at(opt)
      # the probe's answers belong to the stop the refit left
      fit$cache <- new.env(parent = emptyenv())
    }
    esc <- sd_up_escape(fit, ctl_opt, bounds, par_units, tally)
    if (!is.null(esc)) {
      # the kept run's own stop at an infinite-density end, which the
      # check of the first did not see. Its objective is finite, or it
      # was not kept, so nonfinite_not_converged() has nothing to mark
      check_map_unbounded(esc, bounds)
      esc <- newton_polish(obj, esc, bounds, par_units, ctl_opt, ill = ill,
                           frame = frame)
      if (vb) {
        vb_say("restarted from a larger sd: gained ",
               format(fit$opt$objective - esc$objective, digits = 3),
               " in log-likelihood")
      }
      opt <- esc
      est <- est_at(opt)
      fit$opt <- opt
      fit$estimates <- est
      # the probe's answers belong to the stop the restart left
      fit$cache <- new.env(parent = emptyenv())
    }
    # a mixture whose family declares its degenerate boundary
    # (mixture_starts()). A warm-started fit (the autoscale pre-fit's
    # template, a refit's) jitters about the start the plain fit would
    # use, not about the warm start: from there no start left its basin,
    # and 11 of 11 step-start warnings of the plain fits went missing
    ms <- mixture_starts(fit, ctl_opt, bounds, par_units, tally, est_at,
                         cold = cold_start, verbose = vb,
                         center = if (!is.null(template)) function() {
                           outer_from_template(
                             make_start(frame, start, prior_entries,
                                        nll = nll_bare), obj, frame)
                         })
    if (isTRUE(ms$moved)) {
      # the kept run's own stop, as for the sd refit's above. The starts
      # keep only runs the optimizer called converged, so
      # nonfinite_not_converged() has nothing to mark
      check_map_unbounded(ms$opt, bounds)
      opt <- newton_polish(obj, ms$opt, bounds, par_units, ctl_opt,
                           ill = ill, frame = frame)
      est <- est_at(opt)
      fit$estimates <- est
      fit$cache <- new.env(parent = emptyenv())
    } else if (!is.null(ms)) {
      opt <- ms$opt
    }
    fit$opt <- opt
    # The restart's record and message describe the point frm() returns.
    # The stationary, mo() and sd escapes start from the restart's point
    # and only climb from it, so the record rides on their result; a
    # mixture start that won replaced the fit, and the record goes.
    if (!is.null(pe_restart) && !isTRUE(ms$moved)) {
      fit$opt$prior_escape <- pe_restart
    }
    prior_conflict_message(fit$opt)
  }
  # an asym_laplace() fit without random effects stops on the kinks of
  # its likelihood: moved to the exact quantile regression solution where
  # that is proved a maximum (ald_polish())
  pol <- ald_polish(fit, bounds)
  if (!is.null(pol)) {
    moved <- !identical(pol$par, fit$opt$par)
    fit$opt <- opt <- pol
    if (moved) {
      fit$estimates <- est <- est_at(opt)
      fit$cache <- new.env(parent = emptyenv())
    }
  }
  if (!is.null(imp)) {
    imp_ess_warning(imp$ess$ess, imp$lay, imp$plan[["n_draw"]],
                    control$importance_ess %||% imp_ess_floor)
  }
  # one of several starts (autoscale_starts()) that did not end below
  # `beat` is dropped whatever its verdicts are, and they cost up to as
  # much as its run
  if (!is.null(beat) && !isTRUE(fit$opt$objective < beat)) {
    if (vb) {
      vb_stage("done", t_fit,
               paste0("objective ", format(fit$opt$objective, digits = 8),
                      ", not below the default's; dropped unchecked"))
    }
    return(fit)
  }
  # a singular us() covariance of three or more terms, last, since a Newton
  # step or a restart in theta from its maximum would read the digits its
  # rows have lost; and not for a start that was dropped above
  ue <- if (is.null(imp) && is.null(integrate)) {
    us_edge_refit(fit, ctl_opt, bounds, par_units, tally)
  }
  if (!is.null(ue) && identical(ue$par, opt$par)) {
    fit$opt <- opt <- ue
  } else if (!is.null(ue)) {
    if (vb) {
      vb_say("refitted beside a singular covariance: gained ",
             format(ue$us_edge[["gain"]], digits = 3),
             " in log-likelihood")
    }
    for (nm in setdiff(names(fit$opt), names(ue))) ue[[nm]] <- fit$opt[[nm]]
    fit$opt <- opt <- ue
    fit$estimates <- est <- est_at(opt)
    fit$cache <- new.env(parent = emptyenv())
  }
  # the box the optimizer ran under, which is the caller's bounds MERGED
  # with any a prior spelled; fit$lower and fit$upper hold only the
  # former, and the convergence check needs both (fit_outer_box()), as
  # does the standard-error analysis nl_flat_message() asks for
  fit$cache$bounds <- bounds
  # on the user's own call only: a refit, the autoscale pre-fit or a
  # bootstrap replicate would repeat it
  if (announce_start) opt_coords_warn(lap_obj %||% obj)
  if (announce_start && is.null(imp) && is.null(integrate)) {
    flat_msg <- nl_flat_message(obj, opt, frame, fit)
    if (!is.null(flat_msg)) {
      cert_signal(flat_msg, "nl_flat", pars = attr(flat_msg, "pars"))
      # explains the coefficients it names, and no others (se_report())
      se_explain(fit, attr(flat_msg, "pars"))
    }
  }
  if (se) {
    if (vb) t0 <- vb_now()
    fit$cache$sdr <- autoscale_sdreport(fit)
    if (vb) vb_stage("sdreport", t0)
  }
  # a quantile_elf() fit on a tooth of its Laplace sawtooth, read on the
  # user's own call only: a refit or a bootstrap
  # replicate would pay for the scan, and its warning would not be shown
  if (announce_start && is.null(imp) && is.null(integrate)) {
    fit$opt <- elf_sawtooth_mark(fit, control, bounds)
    if (is.environment(fit$cache)) fit$cache$elf_scanned <- TRUE
  }
  chk <- check_convergence(fit, control)
  # A stop measured to be the maximum is judged by the SE check as a
  # converged fit is, messages and all, whatever nlminb's code. A stop
  # short of it keeps sdreport()'s standard errors, and its convergence
  # warning says they are those of a point short of the maximum: a
  # curvature verdict there, such as "flat" on coefficients the data
  # determine, would not be one about the data (se_check(),
  # sdr_rescue_hessian())
  # (not where the standard errors are refused by name, which the
  # check says whatever the stop: ald_se_lost())
  # Only a verdict that the stop is short does this: separation, whose
  # run toward infinity explains the code, is an edge, and the curvature
  # verdict is about the standard errors themselves
  if (isTRUE(chk$short > 0L) &&
        !(isTRUE(chk$at_max) && length(chk$warnings) == 1L) &&
        !length(ald_se_lost(fit))) {
    fit$cache$se_explained <- "convergence"
  }
  # Fit-end checks: a family that wants to inspect its own fit, and the
  # knot-span coverage of any ps() block. Both need the finished object,
  # which is why neither can live in family_finalize() or in the frame.
  fit_end_checks(fit)
  latres_refuse_margin(fit)
  latres_disp_report(fit)
  latres_laplace_report(fit)
  # after the convergence check, whose verdict decides whether a white
  # field is told as a boundary fit (gp_basis_message())
  if (announce_start && is.null(imp) && is.null(integrate)) gp_end_warn(fit)
  if (announce_start) fit <- mi_laplace_note(fit)
  if (check_se) {
    se_check(fit, control)
    latres_limit_report(fit, control)
  }
  if (vb) {
    vb_stage("done", t_fit,
             paste0("objective ", format(fit$opt$objective, digits = 8),
                    ", max|grad| ", format(chk$grad, digits = 3), ", ",
                    vb_plural(length(chk$warnings), "warning"),
                    # the per-stage lines give each run's own count;
                    # this is the total the fit carries
                    if (isTRUE(fit$opt$nonfinite_trials > 0L)) {
                      paste0(", ", vb_plural(fit$opt$nonfinite_trials,
                                             "non-finite trial"))
                    }))
  }
  # the centered tape the fit-time checks read, and the pre-fit's tape,
  # hold a copy of the data; a reader tapes it again on demand
  # (centered_tape()), so a saved fit does not carry them
  if (is.environment(fit$cache)) {
    rm(list = intersect(c("centered_tape", "prefit_obj"), ls(fit$cache)),
       envir = fit$cache)
  }
  attr(fit, "marginaleffects_modeldata") <- me_modeldata(frame)
  fit
}

#' The data marginaleffects reads for a fit whose data hold a matrix
#' column, such as a `multinomial()` response, with that column split
#' into one column per matrix column (`Y.a`, `Y.b`), as
#' [data.frame()] splits it. marginaleffects 1.0.0 puts the fit's data
#' in a data.table, which cannot hold a matrix column, so `predictions()`
#' stopped with "Column 3 \['Y'\] is length 600 but column 1 is length
#' 200". It reads this attribute before it asks insight for the data
#' (`set_modeldata()` sets the same one); insight's `get_data()`, which
#' `get_response()` reads, keeps the matrix. `NULL` for any other fit,
#' which carries nothing.
#'
#' A factor matrix, such as the nodes of `s(node, by = weight, bs =
#' "mrf")`, is split into factor columns first: [data.frame()] reads it
#' as one long factor and drops its `dim`, so the fit of that model
#' stopped here with "invalid 'row.names' length".
#'
#' @noRd
me_modeldata <- function(frame) {
  mf <- frame[["data_frame"]]
  if (is.null(mf)) return(NULL)
  wide <- vapply(mf, function(v) length(dim(v)) == 2L && ncol(v) > 1L, NA)
  if (!any(wide)) return(NULL)
  d <- fit_refit_data(list(frame = frame)) %||% mf
  cols <- lapply(unclass(d), function(v) {
    if (!is.factor(v) || length(dim(v)) != 2L) return(v)
    codes <- matrix(unclass(v), nrow(v))
    out <- lapply(seq_len(ncol(codes)), function(j) {
      factor(levels(v)[codes[, j]], levels = levels(v),
             ordered = is.ordered(v))
    })
    names(out) <- colnames(v) %||% seq_len(ncol(codes))
    as.data.frame(out, check.names = FALSE)
  })
  out <- do.call(data.frame, c(cols, check.names = FALSE,
                               stringsAsFactors = FALSE))
  rownames(out) <- rownames(d)
  out
}

#' The unfitted counterpart of a `frmtmb_fit`: the same spec, frame and
#' taped objective, with the STARTING values in the `estimates` slot and
#' no `opt`, no sdreport and no convergence check.
#'
#' It carries `frmtmb_fit` as a second class on purpose. Everything that
#' reads only `spec`, `frame` and `estimates` - `eval_dpars()`,
#' `predict()`, the whole draws surface through `draws_fit_at()` - is
#' correct on it once a real parameter vector has been written in, which
#' is exactly what a posterior draw does. What is NOT correct is reading
#' the slot as an estimate, so `require_fitted()` guards the accessors
#' that would.
#'
#' @noRd
unfitted_object <- function(spec, frame, obj, template, bform, cl, REML,
                            prior, data2, control, lower, upper) {
  est <- template
  for (nm in names(frame[["par_template"]])) {
    names(est[[nm]]) <- names(frame[["par_template"]][[nm]])
  }
  structure(
    list(spec = spec, frame = frame, obj = obj, opt = NULL, sdr = NULL,
         REML = REML, estimates = est, prior = prior,
         bform = bform, call = cl, data = frame[["data_frame"]],
         data2 = data2,
         control = control, quadrature = FALSE, importance = NULL,
         lower = lower, upper = upper, par_units = NULL,
         cache = new.env(parent = emptyenv())),
    class = c("frmtmb_unfitted", "frmtmb_fit")
  )
}

#' The object really is a fit, before anything reaches into its slots.
#'
#' Without this the first reach lands inside `sdreport()` and the reader
#' gets a message from three packages down that names neither the
#' argument nor the fault.
#'
#' @noRd
require_frmtmb_fit <- function(fit, what) {
  if (inherits(fit, "frmtmb_fit")) return(invisible(NULL))
  frm_stop(what, " needs a model fitted by frm(), not ", arg_desc(fit),
           call. = FALSE)
}

#' Refuse a method that reports a maximum-likelihood quantity on an
#' object that has none. `what` names the method, so the one message
#' still tells the user which call to change.
#'
#' @noRd
require_fitted <- function(fit, what) {
  if (!inherits(fit, "frmtmb_unfitted")) return(invisible(NULL))
  frm_stop(what, " needs a fitted model. This object was assembled by ",
           "frm_sample() from a formula, for sampling only: it holds the ",
           "objective and the starting values, but no optimizer result, no ",
           "mode and no sdreport, so there is no estimate to report. Use ",
           "the draws (summary(), fixef(), VarCorr(), hypothesis(), ",
           "posterior_*()), or fit the model with frm() first",
           call. = FALSE)
}

#' parList() at an outer parameter vector with the inner problem solved
#' there first. fn() runs the inner Newton solve and leaves the
#' conditional modes in last.par, which is parList's default `par`.
#'
#' @noRd
solved_par_list <- function(obj, par) {
  obj$fn(par)
  obj$env$parList(par)
}

#' Route quadrature by the number of random-effect blocks a row reads.
#'
#' The Gauss-Kronrod rule integrates one scalar effect at a time. With
#' two blocks on a row, nested or crossed, TMBad's marginal_gk
#' integrates only the effects whose integrand splits into
#' one-dimensional factors and leaves the rest to the Laplace
#' approximation: over `(1 | ga/gb)` the objective equaled the Laplace
#' one to 1e-8, and summary() failed because sdreport() cannot mix the
#' two methods. So a row that reads two blocks goes to the nested rule
#' of R/quadrature-nested.R, and quad_nest_plan() refuses what that rule
#' cannot integrate (crossed blocks, more than two blocks).
#'
#' The count is per row, so a by-split `gr(g, by = f)`, whose blocks
#' each read rows of their own, and an `mvbf()` with one block per
#' response stay on the Gauss-Kronrod route.
#'
#' Returns NULL for that route, and the nested plan otherwise.
#'
#' @noRd
quad_check_blocks <- function(frame) {
  blocks <- frame[["re_blocks"]]
  # a row that reads several levels of one scalar block (mm()) gives an
  # integrand that does not split into one-dimensional ones; TMB left
  # those effects to the Laplace approximation, which the fit found only
  # after its Laplace warm start
  for (lp in frame[["linpreds"]]) {
    Z <- lp[["Z"]]
    if (is.null(Z)) next
    for (bk in blocks) {
      cols <- intersect(bk[["c_idx"]], seq_len(ncol(Z)))
      if (bk[["dim"]] != 1L || !length(cols)) next
      if (max(Matrix::rowSums(Z[, cols, drop = FALSE] != 0)) > 1L) {
        frm_stop("quadrature = TRUE integrates one level of a block per ",
                 "row, and ", bk[["term_label"]] %||% "a term", " reads ",
                 "several on some rows. Fit with quadrature = FALSE, the ",
                 "Laplace approximation", call. = FALSE,
                 class = "frmtmb_quad_refused")
      }
    }
  }
  if (length(blocks) < 2L) return(invisible())
  hits <- list()
  for (lp in frame[["linpreds"]]) {
    Z <- lp[["Z"]]
    if (is.null(Z)) next
    r <- lp[["resp"]]
    touch <- vapply(blocks, function(bk) {
      cols <- intersect(bk[["c_idx"]], seq_len(ncol(Z)))
      if (!length(cols)) return(rep(FALSE, nrow(Z)))
      Matrix::rowSums(abs(Z[, cols, drop = FALSE])) > 0
    }, logical(nrow(Z)))
    touch <- matrix(touch, nrow(Z))
    hits[[r]] <- if (is.null(hits[[r]])) touch else hits[[r]] | touch
  }
  per_row <- lapply(hits, rowSums)
  depth <- max(0L, vapply(per_row, max, 1))
  if (depth <= 1L) return(invisible())
  quad_nest_plan(frame, depth)
}

#' Which of two quadrature candidates quad_fit() keeps. A stationary one
#' wins outright (the loop stops there); among non-stationary ones the
#' lowest objective is the best point reached, not the first that
#' happened to tape and optimize without breaking. A candidate whose end
#' a rule can be taped at (`anchored`) wins over one whose end none can:
#' the latter's objective is read on a rule anchored elsewhere, which
#' read ALPHAX's run-off ends 0.27 high, and keeping such an
#' end over alpha's stall left 9 of 21 roundings unanchored, where the
#' stall's escape reaches a point a rule reads.
#'
#' @noRd
quad_keep_best <- function(best, a) {
  if (is.null(a) || is.null(a$obj)) return(best)
  if (isTRUE(a$stationary)) return(a)
  if (is.null(best)) return(a)
  ua <- isFALSE(a$anchored)
  ub <- isFALSE(best$anchored)
  if (ua != ub) return(if (ua) best else a)
  if (a$opt$objective < best$opt$objective) a else best
}

#' Build and optimize the Gauss-Kronrod (integrate=) objective.
#'
#' TMBad's marginal_gk transform rescales each integrand ONCE: it finds
#' the mode and curvature of the log-integrand by finite differences and
#' bakes that (mu, sigma) pair into the tape as constants, at whichever
#' parameter values `template` happens to hold. Everything downstream
#' depends on that one calibration, so this function has to do two
#' things the transform does not do for itself.
#'
#' 1. Tape at a sensible point. From the cold start the frozen rescaling
#'    sits far from the real conditional mode, and for every family
#'    whose inverse link exponentiates the linear predictor the rescaled
#'    integrand then overflows: obj$fn() is NaN before the optimizer
#'    takes a step (poisson, Gamma and Beta over nested scalar blocks,
#'    Beta over a single one). Gaussian responses survive it only
#'    because their integrand is quadratic wherever it is sampled. So
#'    fit the plain Laplace objective first and tape the marginalized
#'    one at that optimum: the two optima maximize the same marginal
#'    likelihood, one exactly and one to O(n^-1).
#'
#' 2. Recalibrate when the tape expires. A frozen rescaling is only
#'    trustworthy near the point it was made at, so it can run out in
#'    two ways. The optimizer can walk far enough that the rescaled
#'    integrand breaks (RTMB then raises "NA/NaN gradient evaluation"
#'    from inside nlminb), or it can stop somewhere the tape's own
#'    gradient does not vanish - a mixture whose Laplace fit collapses a
#'    mixing weight to exp(-35) does that, and the reported objective is
#'    then a value no neighborhood shares. Either way the answer is to
#'    tape again at the best point reached and carry on, and to keep the
#'    cold template as a last anchor when the Laplace optimum is the bad
#'    one. Each candidate costs a tape, so they are tried in order and
#'    the first stationary result wins; if none is stationary the
#'    candidate with the lowest objective does.
#'
#' 3. Displace the widths when neither anchor holds. What the transform
#'    freezes is a width per random effect, so a calibration that expires
#'    within a step or two is one whose widths are wrong, and the
#'    parameter that sets them is theta. Half a log-SD either way, then a
#'    whole one, is enough where displacement helps at all - it recovers
#'    single-block fits whose every un-displaced calibration dies inside
#'    the optimizer. It cannot recover a nested block, where the outer
#'    integrand is the inner rescaling's output and the objective is NaN
#'    before the optimizer takes a step.
#'
#' @noRd
quad_fit <- function(nll, template, random, map, integrate, lap_obj,
                     control, bounds, par_units, frame = NULL, vb = 0L,
                     rounds = 3L) {
  if (vb) t0 <- vb_now()
  lap_opt <- optimize_obj(lap_obj, control, bounds, par_units)
  if (vb) vb_stage("quadrature warm start", t0, vb_opt_detail(lap_opt))
  # the rule is anchored at this optimum, so a stall on a family's
  # declared stationary point is escaped here, on the Laplace objective:
  # an escape on the frozen rule afterwards landed 1.0e-2 short (skew
  # normal with (1 | g))
  if (!is.null(frame)) {
    lap_opt <- escape_stationary(lap_obj, lap_opt, frame, control, bounds,
                                 par_units, verbose = vb)
  }

  # A template holding the outer values `par` plus the conditional
  # modes there, which is what MakeADFun needs to calibrate the tape.
  anchor <- function(par) solved_par_list(lap_obj, par)[names(template)]

  # One build-and-optimize pass. Returns the fit, or - when the tape
  # broke mid-optimization - the best point it reached, so the caller
  # can recalibrate there.
  inner_ctl <- predictor_inner_control(
    if (is.null(frame)) numeric(0) else predictor_units(frame))
  # the last tape a reader only took a value from (value_at()), handed
  # to the next caller that asks for its point: a fit scores a point and
  # then goes on from it, and a tape costs 1 s and more on a run-off
  # skew normal. It leaves the store with its caller, which moves its
  # state, so no two hold one tape
  kept <- new.env(parent = emptyenv())
  key_of <- function(par) paste(sprintf("%a", par), collapse = ",")
  tape_at <- function(par) {
    hit <- if (identical(kept$key, key_of(par))) kept$obj
    kept$obj <- kept$key <- NULL
    if (!is.null(hit)) return(hit)
    o <- tryCatch(RTMB::MakeADFun(nll, anchor(par), random = random,
                                  map = map, integrate = integrate,
                                  silent = TRUE, inner.control = inner_ctl),
                  error = function(e) NULL)
    if (is.null(o) || length(o$env$random)) NULL else o
  }
  # the value at `par` of the rule taped there, NA where none tapes
  value_at <- function(par) {
    o <- tape_at(par)
    if (is.null(o)) return(NA_real_)
    kept$obj <- o
    kept$key <- key_of(par)
    v <- tryCatch(as.numeric(o$fn(par)), error = function(e) NA_real_)
    if (length(v) == 1L && is.finite(v)) v else NA_real_
  }
  attempt <- function(tpl) {
    if (vb) t0 <- vb_now()
    o <- RTMB::MakeADFun(nll, tpl, random = random, map = map,
                         integrate = integrate, silent = TRUE,
                         inner.control = inner_ctl)
    # quad_check_blocks() should leave nothing here; a structure it does
    # not see must still not reach a fit that is half Laplace
    if (length(o$env$random)) {
      frm_stop("quadrature = TRUE left ", length(o$env$random),
               " random effects that the Gauss-Kronrod rule could not ",
               "integrate one at a time. Fit with quadrature = FALSE, the ",
               "Laplace approximation", call. = FALSE,
               class = "frmtmb_quad_refused")
    }
    f0 <- try(o$fn(o$par), silent = TRUE)
    if (inherits(f0, "try-error") || !is.finite(f0)) return(NULL)
    if (vb) vb_stage("quadrature tape", t0)
    op <- tryCatch(optimize_obj(o, control, bounds, par_units,
                                verbose = vb),
                   error = function(e) NULL)
    if (is.null(op) || !is.finite(op$objective)) {
      pb <- o$env$last.par.best
      if (is.null(pb) || length(pb) != length(o$par) || anyNA(pb)) {
        return(NULL)
      }
      return(list(retry = stats::setNames(as.numeric(pb),
                                          names(o$par))))
    }
    g <- try(max(abs(o$gr(op$par) * (par_units %||% 1))), silent = TRUE)
    if (inherits(g, "try-error")) g <- NA_real_
    st <- isTRUE(g < control$grad_tol)
    # whether a rule tapes at a non-stationary end (quad_keep_best())
    anchored <- NULL
    if (!st) anchored <- is.finite(value_at(op$par))
    list(obj = o, opt = op, stationary = st, anchored = anchored)
  }

  # Calibration points, in the order they are tried. The Laplace optimum
  # first; then the untouched template, because the anchor itself can be
  # the problem (the Laplace optimum can sit on a singular variance
  # component); then the anchor with the integrand widths displaced.
  lap_tpl <- anchor(lap_opt$par)
  seeds <- list(lap_tpl, template)
  if (length(lap_tpl$theta)) {
    seeds <- c(seeds, lapply(c(-0.5, 0.5, -1), function(s) {
      tpl <- lap_tpl
      tpl[["theta"]] <- tpl[["theta"]] + s
      tpl
    }))
  }

  best <- NULL
  for (seed in seeds) {
    tpl <- seed
    for (i in seq_len(rounds)) {
      a <- attempt(tpl)
      best <- quad_keep_best(best, a)
      if (is.null(a) || isTRUE(a$stationary) || is.null(a$retry)) break
      # the frozen rescaling expired where the optimizer walked to:
      # tape again at the best point it managed
      tpl <- anchor(a$retry)
    }
    if (!is.null(best) && isTRUE(best$stationary)) break
  }
  if (is.null(best)) {
    frm_stop(quad_breakdown_message(frame, lap_tpl$theta), call. = FALSE,
             class = if (length(quad_kinked_mu(frame))) {
               "frmtmb_quad_kinked"
             })
  }
  out <- quad_settle(best$obj, best$opt, tape_at, control, bounds,
                     par_units, vb)
  # the escape's record, which escape_stationary() keeps measurable
  out$opt$stationary_escape <- lap_opt$stationary_escape
  # what fit_assembled() calls again after a restart moved the estimate
  out$settle <- function(obj, opt) {
    quad_settle(obj, opt, tape_at, control, bounds, par_units, vb)
  }
  # the objective at `par` by a rule anchored there, NA where none tapes:
  # what the rule's escape ranks its endings by (escape_stationary())
  # memoized by point, as quad_reanchored_fn() is: each call costs a
  # tape (1.26 s on ALPHAX), and 2 or 3 of the 11 in a run-off SYMSMALL
  # fit repeated a point already scored
  scored <- new.env(parent = emptyenv())
  out$score <- function(par) {
    key <- key_of(par)
    if (is.null(scored[[key]])) scored[[key]] <- value_at(par)
    scored[[key]]
  }
  # the other parameters re-optimized with the coordinates `hold` fixed,
  # on a rule taped at `par`; the point and its score, or NULL. A point
  # escape_pullback() keeps can lie on a segment between two points of
  # the run, every parameter interpolated, and quad_settle() then
  # rejected every step from it: SYMSMALL k = 6 stayed 0.291 below the
  # half-normal limit, its rule gradient 8.1
  # `off_only`: only where the rule taped at `par` is not stationary in
  # the other parameters (an ending the optimizer reached on its own)
  out$hold <- function(par, hold, toward = par, off_only = FALSE) {
    # each evaluation of a rule costs an adaptive integral per group: a
    # short run per round, since the next round tapes the rule again
    # (167 s of a SYMSMALL fit, 87 s of it here, with the fit's own limits)
    hctl <- control
    hctl$optCtrl <- utils::modifyList(control$optCtrl %||% list(),
                                      list(iter.max = 25L, eval.max = 50L))
    hctl$restarts <- 0L
    if (!length(hold)) return(NULL)
    v0 <- out$score(par)
    if (!is.finite(v0)) return(NULL)
    if (off_only) {
      o <- tape_at(par)
      g <- if (is.null(o)) NA_real_ else {
        tryCatch(as.numeric(o$gr(par)) * (par_units %||% 1),
                 error = function(e) NA_real_)
      }
      free <- setdiff(seq_along(par), hold)
      if (length(g) == length(par) && all(is.finite(g[free])) &&
            max(abs(g[free]), 0) <= (control$grad_tol %||% 1e-3)) {
        return(NULL)
      }
    }
    best <- NULL
    # the held coordinates a quarter of the way from `toward` (the stall)
    # to where the pullback left them, or a sixteenth when that tapes no
    # rule or gains nothing: next to the wall the rule taped at the point
    # is finite only within about 1e-4 of it in the other coordinates
    # (SYMSMALL k = 6, alpha 32003), so no step leaves it, and holding
    # them there gained at most 5e-4 on SYMSMALL k = 0..6, while a little
    # way back the rule is robust and the likelihood is level.
    # Trying both each time
    # doubled the hold's cost;
    # a sixteenth first left WEAK's layout with true alpha 3 (seed 4)
    # 8.9e-3 below its limit, against 7.9e-4
    for (shrink in c(1 / 4, 1 / 16)) {
      if (!is.null(best)) break
      p <- par
      p[hold] <- toward[hold] + shrink * (par[hold] - toward[hold])
      v <- out$score(p)
      if (!is.finite(v)) next
      lo <- rep_len(bounds$lower %||% -Inf, length(par))
      hi <- rep_len(bounds$upper %||% Inf, length(par))
      lo[hold] <- p[hold]
      hi[hold] <- p[hold]
      # each round keeps the run's lowest point with a finite gradient,
      # as the escape's restarts keep theirs, and the next round tapes the
      # rule there
      for (r in seq_len(3L)) {
        o <- tape_at(p)
        if (is.null(o)) break
        tr <- escape_track(o)
        op <- tryCatch(optimize_obj(tr$obj, hctl,
                                    list(lower = lo, upper = hi), par_units,
                                    start_par = p),
                       error = function(e) tr$best(e))
        if (is.null(op) || !all(is.finite(op$par))) break
        p2 <- stats::setNames(as.numeric(op$par), names(par))
        v2 <- out$score(p2)
        if (!is.finite(v2) || !(v2 < v - quad_settle_tol)) break
        p <- p2
        v <- v2
      }
      if (v < v0 - quad_settle_tol &&
            (is.null(best) || v < best$value)) {
        best <- list(par = p, value = v)
      }
    }
    best
  }
  # a restart from another outer vector (quad_sd_up_escape()): a rule
  # taped there, optimized from there and settled; the caller decides
  # whether it is kept, so an unsettled rule's warning is left to it
  out$restart <- function(par) {
    o <- tape_at(par)
    if (is.null(o)) return(NULL)
    op <- tryCatch(optimize_obj(o, control, bounds, par_units,
                                start_par = par),
                   error = function(e) NULL)
    if (is.null(op) || !is.finite(op$objective)) return(NULL)
    quad_settle(o, op, tape_at, control, bounds, par_units, vb, warn = FALSE)
  }
  out
}

#' Re-anchor the Gauss-Kronrod rule at the estimate until it is
#' stationary there.
#'
#' A tape is a rule for the integral near the point it was calibrated
#' at, and its optimum is the optimum of the integral only if the rule
#' taped at that optimum is stationary too. Two ways it is not:
#'
#' - A spike narrower than the frozen nodes' spacing. On a runaway (a
#'   likelihood that rises without bound as a scale falls) the frozen
#'   rule stops at a false maximum with code 0.
#' - Calibration points that disagree. quad_fit() keeps the candidate
#'   with the lowest objective among rules calibrated at different
#'   points, which selects a rule that underestimates the negative
#'   log-likelihood: 0.81.0 overstated the log-likelihood by up to
#'   4.5e-2 at the default `grad_tol` and 3.78 at 1e-5, with no warning.
#'
#' So the rule is taped again at the estimate, as the nested route does
#' (quad_nest_fit()); while its gradient there exceeds `grad_tol` it is
#' optimized from there and taped again at the stop. A round ends the
#' loop as settled when the optimizer converges without moving (a step
#' below 1e-8 in the optimizer's units, code 0: the gradient is then the
#' rule's own calibration noise, not a missing maximum; at `grad_tol =
#' 1e-4` such fits spent 10 rounds of step 0 and then warned), or when
#' it converges and the rules taped at the round's two ends differ by no
#' more than `quad_settle_tol`, which the rule cannot resolve. The
#' estimate is then the stop of the rule the round optimized, which is
#' stationary there, so the convergence check does not read the noise
#' either. A round that gains more than that is kept. One that loses more
#' is rejected and retried inside a box of a quarter of its step, as the
#' nested route does. The loop warns (class `frmtmb_quad_unsettled`) when
#' it is still gaining after `rounds` rounds, after three rejections in a
#' row, or when the optimizer stops without converging and without a step
#' the rule can resolve, where a Newton step on the rule taped at the
#' estimate would still gain more than the fit end allows a stop on a
#' failure code (quad_newton_gain(), quad_newton_tol()).
#'
#' Returns `list(obj, opt, info)`: the tape the estimate is reported on
#' (taped at the estimate, or at the start of the round that ended the
#' loop within the rule's resolution), the optimum with the objective
#' that rule gives there, and how the
#' loop ended. An anchor that cannot be taped keeps `obj` and `opt`, and
#' warns (class `frmtmb_quad_unanchored`) that the value is a rule's
#' anchored elsewhere.
#'
#' @noRd
quad_settle <- function(obj, opt, tape_at, control, bounds, par_units,
                        vb = 0L, rounds = quad_settle_rounds, warn = TRUE) {
  units <- par_units %||% 1
  tol <- control$grad_tol %||% 1e-3
  ntol <- quad_newton_tol(control)
  grad_at <- function(o, at) {
    g <- try(max(abs(o$gr(at) * units)), silent = TRUE)
    if (inherits(g, "try-error")) NA_real_ else g
  }
  value_at <- function(o, at) {
    v <- try(o$fn(at), silent = TRUE)
    if (inherits(v, "try-error")) NA_real_ else v
  }
  par <- opt$par
  fz <- tape_at(par)
  f_at <- if (is.null(fz)) NA_real_ else value_at(fz, par)
  if (!is.finite(f_at)) {
    # the estimate keeps the value of the rule it was optimized on, which
    # is anchored elsewhere; said, since that value is not the integral
    # at the estimate
    away <- max(abs((par - obj$par) * units))
    msg <- quad_unanchored_message(away)
    opt$quad_unanchored <- c(distance = away)
    if (warn) quad_unanchored_warn(msg)
    return(list(obj = obj, opt = opt,
                info = list(rounds = 0L, settled = NA, msg = msg,
                            warn = quad_unanchored_warn)))
  }
  opt$quad_unanchored <- NULL
  np <- length(par)
  lo <- rep_len(bounds$lower %||% -Inf, np)
  hi <- rep_len(bounds$upper %||% Inf, np)
  f_first <- f_at
  grad <- grad_at(fz, par)
  settled <- isTRUE(grad < tol)
  k <- 0L
  step <- 0
  radius <- Inf
  rejected <- 0L
  why <- "rounds"
  last <- NA_real_
  newton <- NA_real_
  while (!settled && k < rounds && rejected < 3L) {
    k <- k + 1L
    if (vb) t0 <- vb_now()
    box <- open_end_box(bounds, pmax(lo, par - radius / units),
                        pmin(hi, par + radius / units))
    op <- tryCatch(optimize_obj(fz, control, box, par_units,
                                start_par = par),
                   error = function(e) NULL)
    if (is.null(op) || !all(is.finite(op$par))) {
      why <- "failed"
      break
    }
    s <- max(abs((op$par - par) * units))
    if (!is.finite(s) || s < 1e-8) {
      # the optimizer called the rule taped here stationary. One that
      # stopped on a failure code is settled only if a Newton step on the
      # rule would gain no more than the fit end allows such a stop
      # (quad_newton_gain(), quad_newton_tol()): a
      # runaway's rule, gradient 3e5, stopped at "false convergence"
      # without a step, but so can a true maximum
      settled <- isTRUE(op$convergence == 0L)
      if (!settled) {
        newton <- quad_newton_gain(fz, par, units, ntol)
        settled <- isTRUE(newton <= ntol)
      }
      why <- "stuck"
      break
    }
    fz_new <- tape_at(op$par)
    f_new <- if (is.null(fz_new)) NA_real_ else value_at(fz_new, op$par)
    gain <- f_at - f_new
    if (vb) {
      vb_stage("quadrature re-anchor", t0,
               paste0("step ", format(s, digits = 3), ", gain ",
                      format(gain, digits = 3)))
    }
    last <- gain
    if (is.finite(gain) && abs(gain) <= quad_settle_tol) {
      # the two rules agree to their own error, so the gradient there is
      # calibration noise: report the stop of the rule this round
      # optimized, which is stationary at it, rather than a point where a
      # rule reads a gradient of noise (poisson, sd 2, groups of 3: 1.06e-3
      # and a convergence warning). Inside a box the stop can be the box's
      # edge, so the estimate stays where it was. A stop on a failure code
      # is settled only by quad_newton_gain(), read where the rule was
      # taped, so the estimate stays there: a runaway's rule stopped at
      # "false convergence" after a step of 1.4e-8 with the two rules
      # 5.6e-7 apart and a gradient of 3.7e5 (the mi() runaway, one ulp
      # draw in five)
      settled <- isTRUE(op$convergence == 0L)
      if (!settled) {
        newton <- quad_newton_gain(fz, par, units, ntol)
        settled <- isTRUE(newton <= ntol)
        why <- "stuck"
        break
      }
      if (!is.finite(radius)) {
        par <- op$par
        f_at <- value_at(fz, par)
        keep <- setdiff(names(opt), names(op))
        opt <- c(op, opt[keep])
        grad <- grad_at(fz, par)
      }
      break
    }
    if (!is.finite(gain) || gain < 0) {
      rejected <- rejected + 1L
      radius <- s / 4
      why <- "rejected"
      next
    }
    rejected <- 0L
    radius <- Inf
    why <- "rounds"
    step <- s
    par <- op$par
    fz <- fz_new
    f_at <- f_new
    # what an earlier stage recorded on the optimum (an escape's gain)
    # describes this fit still
    keep <- setdiff(names(opt), names(op))
    opt <- c(op, opt[keep])
    grad <- grad_at(fz, par)
    settled <- isTRUE(grad < tol)
  }
  # the tape's state at the estimate, where every reader expects it
  value_at(fz, par)
  opt$par <- par
  opt$objective <- f_at
  # measurable, as an escape's record is: the rounds a fit needed
  opt$quad_settle <- c(rounds = k, gain = f_first - f_at, grad = grad,
                       last = last)
  msg <- if (!settled) {
    paste0("quadrature = TRUE did not settle the Gauss-Kronrod rule: ",
           "after ", k, " re-anchoring(s) the rule taped at the ",
           "estimate still has a gradient of ", format(grad, digits = 3),
           " there, ",
           if (why == "rounds") {
             paste0("and the log-likelihood was still rising (by ",
                    format(f_first - f_at, digits = 3), " over them, ",
                    format(step, digits = 3), " in the last step)")
           } else if (why == "rejected") {
             paste0("and three steps in a row lowered the ",
                    "log-likelihood of the rule taped at their end, or ",
                    "ended where no rule could be taped")
           } else if (why == "stuck") {
             paste0("and the optimizer stopped there without ",
                    "converging (", op$message %||% "no message",
                    ") and without a step the rule could resolve")
           } else "and the last round's optimizer failed",
           ". The reported estimate is not the maximum of the ",
           "integral. A log-likelihood that keeps rising as a ",
           "standard deviation falls has no maximum; otherwise ",
           "compare with quadrature = FALSE, the Laplace approximation")
  }
  # a trial restart (quad_sd_up_escape()) warns only if it is kept
  if (!is.null(msg) && warn) quad_unsettled_warn(msg)
  list(obj = fz, opt = opt,
       info = list(rounds = k, settled = settled, grad = grad,
                   gain = f_first - f_at, newton = newton, msg = msg))
}

#' The warning of a Gauss-Kronrod rule quad_settle() could not settle.
#' A verdict of the certificate's short level, of class
#' `frmtmb_quad_unsettled` as before: as a plain warning it left the fit
#' "certified" unless the gradient check also fired.
#'
#' @noRd
quad_unsettled_warn <- function(msg) {
  cert_signal(msg, "quad_unsettled")
}

#' The warning of an estimate no Gauss-Kronrod rule can be taped at, so
#' that the reported log-likelihood is a rule's anchored `away` from it
#' (in the optimizer's units). TMBad calibrates the rule's width by
#' differences with a step of 1 (upstream TMB-7), which at a wall in the
#' integrand, as a skew normal's alpha near 1e6 puts at each row, reads
#' a curvature near alpha^2 and makes the rule NaN (alpha 1e4 read the
#' exact value to 2e-6, 1e5 to 3.5e-3, 1e6 NaN).
#'
#' @noRd
quad_unanchored_message <- function(away) {
  paste0("quadrature = TRUE could not tape the Gauss-Kronrod rule at the ",
         "estimate (the rule calibrated there is not finite), so the ",
         "log-likelihood reported is that of a rule anchored ",
         format(away, digits = 3), " away (in the optimizer's units) and ",
         "is not the integral at the estimate: where a skew normal's ",
         "alpha ran off past 1e5 it read 0.27 to 0.55 too high. A ",
         "parameter that runs off toward a limit has no finite maximum ",
         "there; bound it (a prior's `lb`, `ub`) to fit near the limit, ",
         "or fit the limiting model")
}

#' Raise quad_unanchored_message()'s warning.
#'
#' @noRd
quad_unanchored_warn <- function(msg) {
  # short, as quad_unsettled_warn(): the value is not the integral at
  # the estimate
  cert_signal(msg, "quad_unanchored")
}

#' The warning of a quadrature fit whose kept restart ran past where any
#' rule tapes and was ranked at a point of its run (escape_pullback()).
#' The estimate is then where a rule could still be read, not where the
#' run stopped, and the log-likelihood can rise beyond it: SYMSMALL and
#' WEAK have no finite maximum in alpha, the
#' supremum is the half-normal limit, and 4 to 7 of 21 fits per BLAS
#' build ended 1e-3 to 0.012 below it with code 0 and no warning,
#' two of them not stationary in the other parameters either.
#'
#' @noRd
quad_runoff_warn <- function() {
  # short, as quad_unsettled_warn(): the log-likelihood can rise beyond
  # the estimate
  cert_say(
    "quadrature = TRUE: a restart off a stationary point (a skew ",
    "normal's alpha = 0, for one) ran on to where no Gauss-Kronrod rule ",
    "can be taped, or where one tapes but misreads the likelihood, and ",
    "the estimate is the point of that run where a rule could still be ",
    "read. The log-likelihood can rise further along ",
    "it: the parameter that ran off may have no finite maximum (alpha's ",
    "is the half-normal limit), and the other estimates are read short ",
    "of it. Bound the parameter (a prior's `lb`, `ub`) to fit near its ",
    "limit, or fit the limiting model", cert = "quad_runoff")
}

#' Re-anchorings quad_settle() makes before it gives up while still
#' gaining. A runaway gains at every round and never settles.
#'
#' @noRd
quad_settle_rounds <- 10L

#' How far apart the rules taped at the two ends of a round may be and
#' still be read as equal: the order of the rule's own error at its
#' anchor. Rounds that "gained" 2.6e-7 and 2.8e-7 moved to points whose
#' exact log-likelihood was lower, and
#' the boundary check reads the likelihood to `se_edge_tol`, 1e-6, too.
#'
#' @noRd
quad_settle_tol <- 1e-5

#' The log-likelihood a Newton step would gain on the rule `obj` taped at
#' `par`: `g' H^+ g / 2` over the directions of `H` that are not flat,
#' plus what the flat ones could gain at most (newton_room() at `tol`),
#' with `g` and `H` the rule's gradient and Hessian there in the
#' optimizer's units (the gain does not depend on the units). The AD
#' Hessian, else central differences of the gradient, since a
#' Gauss-Kronrod tape's AD Hessian is NaN on poisson fits. NA when `g` or
#' `H` is not finite, `H` curves upward, or a flat direction could gain
#' more than `tol`: the quadratic then predicts nothing, and quad_settle()
#' keeps the rule unsettled.
#'
#' quad_settle() reads it where the optimizer stops on a failure code
#' without a step the rule resolves. nlminb can return a failure code at
#' a true maximum, so the code alone does not tell a maximum the
#' optimizer could not polish from one it never reached. With RTMB built
#' on TMB 1.9.27's headers, a skew normal with a group sd restarted off
#' zero stopped at "false convergence" after 4 iterations, with the rule's
#' gradient 0.005 along a nearly flat direction, and warned that the
#' estimate was not the maximum. Its log-likelihood was 3.8e-8 above that
#' of the same fit built on 1.9.25's headers, which ran 27 iterations to
#' "relative convergence". There the gain is 3.2e-7. On a runaway (the
#' mi() runaway on 15 ulp draws, each build) it is 5.3e8 or more, or NA.
#'
#' @noRd
quad_newton_gain <- function(obj, par, units = 1, tol = conv_at_max_tol) {
  np <- length(par)
  u <- rep_len(units, np)
  # the differences move the objective's best point, which readers of
  # the tape expect at the estimate
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  g <- tryCatch(as.numeric(obj$gr(par)) * u, error = function(e) NULL)
  if (length(g) != np || !all(is.finite(g))) return(NA_real_)
  h <- outer_hessian_ad(obj, par)
  H <- if (!is.null(h)) h$H * outer(u, u) else
    tryCatch(fd_hessian(par / u, function(q) obj$gr(q * u) * u)$H,
             error = function(e) NULL)
  if (!is.matrix(H) || !all(dim(H) == np) || !all(is.finite(H))) {
    return(NA_real_)
  }
  # the gain and the allowance for flat directions that the fit end reads
  # at a stop with a failure code (newton_room()), so that the two judge
  # one quantity by one bound
  room <- newton_room(H, g, tol)
  if (!is.finite(room)) return(NA_real_)
  as.numeric(room) + (attr(room, "flat_bound") %||% 0)
}

#' The Newton gain at or below which quad_settle() calls a stop on a
#' failure code settled: the fit end's bound for the same quantity,
#' `min(conv_at_max_tol, grad_tol)` (check_convergence()). With two
#' bounds (1e-5 here), a gain between them read "not the maximum" in the
#' unsettled warning while the certificate called the point a maximum.
#'
#' @noRd
quad_newton_tol <- function(control) {
  min(conv_at_max_tol, control$grad_tol %||% 1e-3)
}

#' TMB's `integrate =` spec for the one-block route, replicated from
#' TMB's GK().
#'
#' @noRd
quad_gk_integrate <- function() {
  list(b = structure(list(dim = 1, adaptive = FALSE, debug = FALSE,
                          method = "marginal_gk"),
                     class = "GK"))
}

#' The objective of a quadrature fit at an outer vector `q`, by a rule
#' anchored at `q`, for the standard-error check's probes and the start
#' check's ends away from the estimate. The fit's own tape is frozen at
#' the estimate and reads garbage there: on a bernoulli `(1 | g)` fit with
#' the sd at 4.8e-5 it moved by +2.5, -6.8 and +41 at sds of 0.01, 0.03
#' and 1, where a rule taped at each point moved by 4e-4, 3.7e-3 and 4.2.
#' The one-block rule is a tape per call, 0.01 to 0.04 s
#' there; the nested rule is evaluated on doubles. Either is calibrated
#' from the conditional modes at `q`, solved on the Laplace objective, as
#' the fit's own rule is (quad_fit(), quad_nest_fit()).
#' From the fit's modes the calibration has to find them itself: on a skew
#' normal `(1 | g)` it was 0.19 off at a log sd of -20 and 3e6 off at -29,
#' where from the modes at `q` it held 1e-8 to -60.
#'
#' Attribute `obj_at` gives the tape of the rule at a point. NULL for a
#' fit without quadrature.
#'
#' @noRd
quad_reanchored_fn <- function(fit) {
  if (!isTRUE(fit$quadrature)) return(NULL)
  cached <- is.environment(fit$cache)
  hit <- if (cached) fit$cache$quad_fn
  if (!is.null(hit) && identical(hit$est, fit[["estimates"]])) {
    return(hit$fn)
  }
  frame <- fit[["frame"]]
  nll0 <- build_objective(frame)
  ent <- fit_prior_entries(fit)
  nlp <- if (length(ent)) neg_log_prior_fn(ent)
  nll <- if (is.null(nlp)) nll0 else function(pars) nll0(pars) + nlp(pars)
  est <- fit[["estimates"]]
  map <- frame[["map"]]
  inner_ctl <- predictor_inner_control(predictor_units(frame))
  # the boundary checks ask the same points more than once (the
  # estimate, its move toward zero), and each answer costs a rule
  seen <- new.env(parent = emptyenv())
  # imp_par_list() places the values by name, and a vector without names
  # (a matrix product) would read the estimate itself at every point
  pn <- names(fit$obj$par)
  # taped at the first question: most fits ask none
  lap <- new.env(parent = emptyenv())
  lap_obj <- function() {
    if (is.null(lap$obj)) {
      lap$obj <- RTMB::MakeADFun(nll, est, random = "b", map = map,
                                 silent = TRUE, inner.control = inner_ctl)
    }
    lap$obj
  }
  if (is.null(fit[["quad_nested"]])) {
    obj_at <- function(q) {
      q <- stats::setNames(as.numeric(q), pn)
      tpl <- imp_par_list(est, q, map)
      b <- tryCatch(se_quiet(solved_par_list(lap_obj(), q))[["b"]],
                    error = keep_missing(NULL))
      if (length(b) == length(tpl[["b"]]) && all(is.finite(b))) {
        tpl[["b"]][] <- b
      }
      o <- RTMB::MakeADFun(nll, tpl, random = "b", map = map,
                           integrate = quad_gk_integrate(), silent = TRUE,
                           inner.control = inner_ctl)
      if (length(o$env$random)) NULL else o
    }
    value_at <- function(q) {
      o <- obj_at(q)
      if (is.null(o)) NA_real_ else o$fn(o$par)
    }
  } else {
    nodes <- fit$quad_nested$nodes
    plan <- quad_check_blocks(frame)
    rule_at <- function(q) {
      q <- stats::setNames(as.numeric(q), pn)
      pl <- imp_par_list(est, q, map)
      qo <- quad_nest_objective(frame, plan,
                                quad_nest_anchor(lap_obj(), plan, q), nodes,
                                pl, nlp)
      qo$prime(pl)
      list(fn = qo$fn, pl = pl)
    }
    obj_at <- function(q) {
      r <- rule_at(q)
      otpl <- imp_template(r$pl, "b")
      omap <- map[intersect(names(map), names(otpl))]
      RTMB::MakeADFun(r$fn, otpl, map = if (length(omap)) omap,
                      silent = TRUE)
    }
    value_at <- function(q) {
      r <- rule_at(q)
      as.numeric(r$fn(r$pl))
    }
  }
  fn <- function(q) {
    key <- paste(sprintf("%a", q), collapse = ",")
    if (is.null(seen[[key]])) seen[[key]] <- value_at(q)
    seen[[key]]
  }
  # the tape itself, for a curvature read near `q` (se_limit_curv())
  attr(fn, "obj_at") <- obj_at
  if (cached) fit$cache$quad_fn <- list(fn = fn, est = est)
  fn
}

#' The objective the standard-error check's probes evaluate at an outer
#' vector: the fit's own, or under quadrature a rule taped there.
#'
#' @noRd
se_probe_fn <- function(fit) {
  quad_reanchored_fn(fit) %||% fit$obj$fn
}

#' The refusal message when every calibration point breaks down. A bare
#' "the objective was non-finite" tells a user nothing they can act on,
#' so it names the shape that applies: a variance component so narrow
#' that the transform's unit-step finite differences cannot measure it.
#' (Nested blocks, its other shape, are refused before any tape by
#' quad_check_blocks().)
#'
#' @noRd
quad_breakdown_message <- function(frame, theta) {
  blocks <- frame[["re_blocks"]] %||% list()
  desc <- function(b) paste0("'", b$term_label, "' (", b$n_levels,
                             " levels)")
  sds <- vapply(blocks, function(b) {
    v <- tryCatch(cs_entry(b[["covstruct"]])$vcov(
      theta[b$theta_idx], b), error = keep_missing(NULL))
    if (is.null(v)) NA_real_ else sqrt(v[1L, 1L])
  }, 1)
  why <- character(0)
  sing <- which(is.finite(sds) & sds < 1e-3)
  if (length(sing)) {
    why <- c(why, paste0("the Laplace optimum leaves ",
                         paste(vapply(blocks[sing], desc, ""),
                               collapse = ", "),
                         " on a singular variance component (sd ",
                         paste(format(sds[sing], digits = 2),
                               collapse = ", "),
                         "), which the transform measures by finite ",
                         "differences with a step of 1"))
  }
  kinked <- quad_kinked_mu(frame)
  if (length(kinked)) {
    why <- c(paste0("the log density of ", paste(kinked, collapse = ", "),
                    " is piecewise linear in mu, so each group's ",
                    "integrand has a kink at every row, and the rule, ",
                    "accurate at the point it is taped at, is not finite ",
                    "once mu's coefficients move a few hundredths ",
                    "from it"), why)
  }
  if (!length(why)) {
    why <- paste0("the calibration expired on ",
                  paste(vapply(blocks, desc, ""), collapse = ", "),
                  " at every point tried")
  }
  paste0("quadrature = TRUE could not marginalize this model: the ",
         "Gauss-Kronrod objective broke down (a non-finite objective ",
         "or gradient) at every calibration point - the Laplace ",
         "optimum, the best point the optimizer reached, the cold ",
         "start, and the optimum with the integrand widths displaced. ",
         "Here ", paste(why, collapse = "; "), ". ",
         if (length(kinked)) {
           paste0("The Laplace approximation has no maximum for a ",
                  "group-level term in such a mu (see ?asym_laplace). ",
                  "quantile_elf() is the smooth alternative and has one")
         } else {
           paste0("Refit with quadrature = FALSE: the Laplace ",
                  "approximation fits this model (it is what the warm ",
                  "start above already did)")
         })
}

#' The responses whose family's log density is piecewise linear in mu
#' (ald_laplace_families) and whose mu reads a random effect. Under
#' quadrature their integrand has a kink at each row: on 10 fits of
#' asym_laplace() with (1 | g) (80 rows, groups of 4), the rule taped at
#' the Laplace warm start read the exact marginal to 2e-4 with TMB's
#' widths of 0.22 to 0.66, and its value or gradient was not finite
#' once mu's coefficients moved 0.01 to 0.03 (0.1 along one of them),
#' so 9 of the 10 broke down.
#' The breakdown names this
#' cause and does not point to the Laplace approximation, which
#' check_ald_laplace() refuses there.
#'
#' @noRd
quad_kinked_mu <- function(frame) {
  out <- character()
  for (lp in frame[["linpreds"]]) {
    if (!identical(lp[["dpar"]], "mu")) next
    Z <- lp[["Z"]]
    if (is.null(Z) || !NCOL(Z) || !any(Z != 0)) next
    r <- lp[["resp"]]
    fam <- frame[["spec"]]$responses[[r]]$family[["family"]] %||% ""
    if (fam %in% ald_laplace_families) out <- c(out, fam)
  }
  unique(out)
}

#' The joint precision is the covariance source for parameters outside
#' cov.fixed: REML (beta random) and control profile = TRUE (beta inner).
#'
#' @noRd
needs_jp <- function(fit) {
  fit$REML || isTRUE(fit$control$profile)
}

#' Memoized sdreport: the standard-error machinery (summary, vcov,
#' confint, predict se.fit, diagnose) triggers it on first use.
#'
#' @noRd
sdr_of <- function(fit) {
  require_fitted(fit, paste("The standard-error machinery (summary(),",
                            "vcov(), confint(), frm_linpred(se.fit =))"))
  require_model_packages(fit)
  require_structure_packages(fit)
  cache <- fit$cache
  if (is.null(cache$sdr)) cache$sdr <- autoscale_sdreport(fit)
  # a fit whose check waited reports at its first standard-error use,
  # which may come after one that ran under suppressWarnings()
  if (!is.null(cache$se_deferred)) {
    se_deferred_report(fit, cache$sdr)
  } else if (!is.null(cache$fit_end_deferred) && !se_muffled_inside()) {
    # a check left by fit_end_defer() on a fit whose standard-error check
    # returned early (a stop short of the maximum) and so never waited
    fit_end_deferred_checks(fit)
  }
  cache$sdr
}

#' Control parameters for frmtmb fits
#'
#' @param optimizer `"nlminb"` (default), `"optim"` (L-BFGS-B), or a
#'   function with signature `(par, fn, gr, lower, upper, control)`
#'   returning a list with elements `par`, `objective`, `convergence`
#'   (0 = success), and optionally `message` - the hook for optimx,
#'   nloptr, and friends without frmtmb depending on them. Example:
#'   ```
#'   nlopt <- function(par, fn, gr, lower, upper, control) {
#'     r <- nloptr::nloptr(par, fn, gr, lb = lower, ub = upper,
#'                         opts = list(algorithm = "NLOPT_LD_LBFGS",
#'                                     xtol_rel = 1e-10, maxeval = 2000))
#'     list(par = r$solution, objective = r$objective,
#'          convergence = as.integer(r$status < 0), message = r$message)
#'   }
#'   frm(..., control = frmtmb_control(optimizer = nlopt))
#'   ```
#'
#'   The start check (see `starts`) runs nlminb from its starts, whatever
#'   the optimizer, and can return a fit from a higher point than this
#'   optimizer reached. The restarts (`restarts`) also move the point.
#'   To get the point that one run of this optimizer returns, set
#'   `restarts = 0` and `starts = 0`.
#' @param optCtrl Control list passed to the built-in optimizers
#'   ([stats::nlminb()] / [stats::optim()]). `optimizer = "optim"` runs
#'   the `"L-BFGS-B"` method, and passes `maxit`, `factr`, `pgtol`,
#'   `trace`, `REPORT`, `lmm`, `parscale`, `fnscale` and `ndeps`. It
#'   reads nlminb's `iter.max` as `maxit` when `maxit` is not given, and
#'   it does not read `eval.max`. It refuses every other name, such as
#'   `method` or `reltol`. For another [stats::optim()] method, pass a
#'   function as `optimizer`.
#' @param restarts Number of times to restart the optimizer from the
#'   current optimum while the gradient remains above `grad_tol`.
#' @param grad_tol How close to its optimum a fit has to stop. Read
#'   twice, in this order.
#'
#'   As a GRADIENT, it restarts the optimizer while the maximum absolute
#'   gradient is above it, and it is the trip-wire on the convergence
#'   warning: a fit whose largest gradient component stays under it says
#'   nothing further.
#'
#'   As a LOG LIKELIHOOD, it decides the warning. A fit that trips the
#'   trip-wire is measured again, this time by how much log likelihood one
#'   exact Newton step from the stopping point would still buy, over the
#'   parameters no bound holds in place, and it warns only when that is
#'   above `grad_tol` as well. The second reading is what makes the
#'   default mean the same thing on every design: an absolute gradient
#'   grows with the sample size, because the optimizer stops on a
#'   RELATIVE change in an objective that grows with it, while the
#'   remaining log likelihood does not. Measured over 720 correct fits on
#'   nine designs at four sample sizes, the
#'   gradient alone warned on 289 of them and the two readings together
#'   on none.
#'
#'   WHAT IT DOES NOT COVER. The first reading gates the second, so a fit
#'   whose largest gradient never reaches `grad_tol` is never looked at,
#'   however far short of its optimum it is. A predictor column scaled far
#'   below one does exactly that: it keeps the gradient small while the
#'   coefficient stalls near zero. Measured, with `autoscale = FALSE`: at
#'   a column spread of 1e-7 a gaussian fit reports convergence, a maximum
#'   absolute gradient of 1.6e-5, and a log likelihood 297 units below the
#'   standardized fit of the same data, with no warning of any kind. The
#'   default `autoscale` rule is what closes that gap, which is why it
#'   engages at a spread of 1e-3 (see `autoscale`), and `diagnose()`
#'   reports badly scaled columns whether or not the gradient noticed.
#'
#'   Such a fit is certified by its local checks: `fit$cert$scope` names
#'   the checks that ran. On a model of tier T3 the start check also
#'   compares the fit with the ends of 16 starts around the default one
#'   (`starts`), and reads two points within 1e-3 of each other as the
#'   same maximum; on the other tiers no check compares several starts
#'   unless `starts` asks (see [`frmtmb-certificate`]).
#'
#'   Lower it for a stricter fit and a stricter warning; both readings
#'   move together. `diagnose()` reports every number the verdict used.
#' @param profile Experimental: move the primary (`beta`) coefficients
#'   into the inner (Laplace) problem, TMB's `profile` argument - the
#'   analog of `glmmTMBControl(profile = TRUE)` and `glmer(nAGQ = 0)`.
#'   Speeds up models with many fixed effects, and like those it is an
#'   approximation: estimates differ slightly from the exact fit.
#'   Coefficient covariance comes from the joint precision. Not
#'   compatible with `REML = TRUE` or `quadrature = TRUE`;
#'   profile/uniroot `confint()` and `hypothesis(method = "profile")`
#'   need a non-profiled fit.
#' @param sparse_x Build the parametric fixed-effect design matrices as
#'   sparse [Matrix::sparse.model.matrix()] objects, the analog of
#'   `glmmTMB(sparseX =)`. Worth it when a many-level fixed factor makes
#'   the dense design dominate memory; estimates are identical either
#'   way. `model.matrix()` on the fit then returns a sparse matrix.
#' @param autoscale Standardize badly scaled continuous predictors
#'   internally (the lme4 >= 1.1.37 feature): fit a copy of the model
#'   with each qualifying fixed-effect column centered and scaled
#'   (centered on the intercept and on the other columns that do not
#'   qualify, such as factor contrasts; scaled only, in a linear
#'   predictor without such columns), map
#'   that optimum back to the original parameterization exactly, and
#'   warm-start the ordinary fit there. Reported results are always on
#'   the original scale, so every downstream method works unchanged;
#'   the cost is a second (cheap) optimization. Columns qualify when
#'   they are parametric and take more than two distinct values;
#'   intercepts, factor contrasts, smooth bases, and mo()/mi() columns
#'   are never touched, and the whole step is a silent no-op when
#'   nothing qualifies. Compatible with `profile = TRUE`. Under
#'   `prior` or bounds, the first stage applies them to the scaled
#'   coefficients; the second stage is the fit that is reported.
#'   A random-effect column with more than two distinct values is
#'   rescaled whether or not a fixed effect reads the same column
#'   (`(1 + x | g)` and `y ~ 1 + (0 + x | g)` alike). In a term with an
#'   intercept whose structure holds every covariance matrix (`us()`,
#'   `cs()` of two columns, `gr()` with `cov`, `prec`, `by` or
#'   `dist = "student"`), the column is centered on the term's columns
#'   that do not qualify and divided by the standard deviation that
#'   leaves, and the term's covariance and effects are mapped back
#'   exactly. Elsewhere it is divided by its root mean square, and its
#'   log standard deviation and its effects are mapped back exactly.
#'   This is done where it is an exact reparameterization: in a
#'   structure with a standard deviation per column (`us()`, `||`,
#'   `cs()`, `toep()`, `hetar1()`, `gr()` with `cov`, `prec`, `cor =
#'   FALSE` or `dist = "student"`), and in a structure with one standard
#'   deviation (`ar1()`, `homdiag()`, `homcs()` and the rest) when each
#'   of its columns qualifies. A structure that another package
#'   registers is rescaled when its density passes the same test. A
#'   slope that is not rescaled keeps its column. A message names it
#'   under `TRUE`, or when a fixed effect on the same column is
#'   rescaled. The pre-fit's own
#'   warnings are not shown. Under the default, a pre-fit that errors
#'   or does not converge in its coefficients never makes the reported
#'   fit less diagnostic than `autoscale = FALSE`: the default then
#'   reports the plain fit, unless the fit from the pre-fit has the
#'   better likelihood and either warns at least as often or is a
#'   verified optimum. Under `TRUE` the pre-fit's error stands and its
#'   non-convergence is a warning. `TRUE` always does this, `FALSE` never
#'   does. The default, `NULL`, does it when a qualifying column has a
#'   standard deviation below 1e-3 and its coefficient is optimized
#'   directly (not a `mu` coefficient under `REML = TRUE` or
#'   `profile = TRUE`, which the inner solver integrates), or when a
#'   random-effect column that the plan rescales has a standard
#'   deviation of its nonzero values below 0.05, or a root mean square
#'   above 2 times the standard deviation that the term's columns that
#'   do not qualify leave of it, over the rows its term covers (with an
#'   intercept alone, a mean more than 1.73 standard deviations from 0,
#'   such as a calendar year; with a treatment indicator too, a year on
#'   the treated rows). Without
#'   it such a fit can stop short and report convergence: a poisson
#'   `y ~ 0 + x` with `x` on a 1e-6 scale lost 62.6 log-likelihood
#'   units against [stats::glm()], and a random slope on a column
#'   spread 0.01 lost up to 14.4, and a poisson random slope with no
#'   fixed effect on a column spread 1e-4 up to 111, and a random slope
#'   on a calendar year up to 41.1. Under `autoscale = FALSE` such a fit
#'   can stop at a lower maximum with no warning: a calendar-year slope
#'   in a `gr(g, by = h)` term of three levels did on 10 of 10 fits, by
#'   up to 62.9 units.
#'
#'   Under the default, a fit with a random slope that is centered as
#'   above, whatever its ratio, is also fitted from up to two more starts,
#'   and the best is reported: the plain fit or the fit from the pre-fit
#'   (whichever the rule above did not run), and the fit from a pre-fit
#'   centered on the column's median and scaled by its median absolute
#'   deviation. The likelihood of such a slope can have more than one
#'   maximum, and which one a fit reaches depends on where it starts: a
#'   dose of 5 + 0.1 z with 3 of 300 rows at 50, under the rule alone,
#'   stopped on 29 of 40 seeds below the best of the fits from these
#'   starts, by up to 35.2 units, 28 of them with no warning. Another
#'   start's fit is kept only where it is higher by more than `grad_tol`;
#'   a message of class `frmtmb_cert_moved` then gives the gap.
#'   This costs a median of 3.0 times the single fit's time, at the same
#'   memory. Over fits of 0.05 seconds or more it costs at worst 5.7 times
#'   (gaussian, poisson and REML fits, one or two slopes, 200 to 5000 rows,
#'   one fit at a time). `autoscale = FALSE`
#'   keeps the single fit. Every other fit, and every fit whose own start
#'   reaches the best, is the fit `autoscale = FALSE` or the rule above
#'   gives, bit for bit. A fixed-effect column that
#'   is far from zero against its spread, such as `x + 1e6`, does not
#'   need this option: whatever its value, the optimizer steps in
#'   coordinates in which each ill-conditioned fixed design has
#'   orthogonal columns. A random slope on such a column does. Where a
#'   centered slope's ratio is above 2, the outer Hessian of its term's
#'   covariance parameters, and with it the standard errors and the
#'   convergence checks, is taken in the centered coordinates, whatever
#'   `autoscale` is: in the column's own units the correlation is near
#'   -1 or 1 and its curvature is below what the Hessian can measure.
#'   So is the joint covariance of the group effects, which in-sample
#'   predictions and the `Est.Error` of `ranef()` and `coef()` read,
#'   except under a
#'   prior, a bound, REML, `profile = TRUE` or quadrature, where a
#'   warning says that it can lose digits. When the pre-fit of a model
#'   with such a term reaches an interior maximum under `"nlminb"`,
#'   without a prior, a bound,
#'   REML, `profile = TRUE` or quadrature, the fit is reported at the
#'   pre-fit's optimum mapped back exactly, with the pre-fit's
#'   log-likelihood, curvature and gradient, unless the fit on the model
#'   as written gains more than 10 times its objective's measured noise
#'   from there. [refit()] and [frm_bootstrap()] start from the fit's
#'   estimates and run no pre-fit, so they take the ordinary fit.
#'   A structure that does not hold every covariance matrix (`||`,
#'   `cs()` of three or more columns, `homdiag()` and the rest) is not
#'   centered, because the centered model would be another model.
#' @param check_nlev_1 What to do about a scalar random-effect term
#'   whose grouping factor has a single level: `"warning"` (default),
#'   `"ignore"`, or `"stop"`, following lme4's `lmerControl()` check
#'   vocabulary. Such a term has no variance to estimate - the single
#'   level is absorbed by the intercept - and its standard deviation
#'   collapses to zero. It is checked only where the fixed design of the
#'   term's predictor holds the term's column (an intercept, or a factor
#'   coded without one): under `0 + x` the one level is a shift of its
#'   own, and its standard deviation is estimated. In a nonlinear model,
#'   it is also checked where the formula reads the term's nlpar and
#'   another nlpar only through their sum (`a + b`, `exp(a + b)`). The
#'   fixed design of the other nlpar must then hold the term's column.
#'   Structured blocks over several terms per level
#'   (`ar1()`, `us()`, the spatial covariance structures) are never
#'   flagged: one grouping level there is a single realization of a
#'   field, which is the normal way to write them.
#' @param check_olre What to do about an observation-level random
#'   effect (one level per row) on a gaussian or lognormal response:
#'   `"warning"` (default), `"ignore"`, or `"stop"`. Where the check
#'   fires, the variance of the effect is confounded with the residual
#'   standard deviation. Only their sum is identified, and the split
#'   between them is arbitrary. The check fires only where all of these
#'   are true:
#'   - the link of the predictor that the effect enters is the identity;
#'   - the fixed design of `sigma` is saturated over its distinct rows,
#'     so its rank is the number of distinct rows. Such a design is an
#'     intercept, factors or their interactions. A numeric predictor
#'     with only two values is in effect a factor. An intercept and one
#'     `mo()` term also qualify, and the cells are then the levels of
#'     the `mo()` variable;
#'   - `sigma` has no other term of its own;
#'   - `w * exp(-2 * o)` is the same on every row of a cell, where `w`
#'     is the weight and `o` is the offset of `sigma`. With a `mo()`
#'     term, it is the same on every row, so that the trade keeps the
#'     order of the cell variances;
#'   - the weights of each cell sum to its rows with a positive weight.
#'     A weight multiplies the log-likelihood of its row, so other
#'     weights identify the split.
#'
#'   Then each cell identifies only the sum of the two variances.
#'   Elsewhere the check is skipped, because the two are separately
#'   identified. A random effect on `sigma` (`sigma ~ 1 + (1 | g)`) or
#'   another term of its own also separates them. But it does so only
#'   through the distribution of that term, so the split can be weakly
#'   identified. A student response is not checked. Where `nu` is small,
#'   its tails tell the two apart. As `nu` grows, the two become almost
#'   confounded and their standard errors become large. A `nu` that goes
#'   to its upper limit is reported with the standard errors that it
#'   loses. The check is skipped where `sigma` is not free to absorb the
#'   effect: a `se()` response or a constant `sigma`. That is the
#'   random-effects meta-analysis. The check is also skipped for
#'   discrete families, where an observation-level term is the usual
#'   overdispersion model. It is also skipped for the known-structure
#'   blocks `gr(cov = )`, `gr(prec = )` and `equalto()`. Their level
#'   covariance is not proportional to the identity, so the block and
#'   the residual are separately identified. That is the animal model
#'   with one measurement per individual.
#' @param check_mi What to do when the Laplace approximation of a read `mi()`
#'   value moves an estimate: `"warning"` (default), `"ignore"`, or `"stop"`.
#'   See [bf()], section "Missing values under `mi()`". `"ignore"` skips the
#'   check.
#' @param check_se What to do when a converged fit has parameters with
#'   no standard error: `"warning"` (default), `"ignore"`, or `"stop"`.
#'   [frm()] looks at the Hessian at the optimum to find out, so the
#'   cost grows with the number of parameters. Without random effects
#'   it reads the exact Hessian, about one gradient per coefficient,
#'   with no limit. With random effects it builds the finite-difference
#'   Hessian, two gradients per outer parameter, which `summary()` then
#'   reuses, when the model has at most 10 outer parameters or those
#'   gradients are at most a quarter of the objective and gradient
#'   evaluations the optimizer made. Otherwise the check waits for the
#'   first standard-error use (`summary()`, `fixef()`, `vcov()`,
#'   `confint()`, a prediction's standard error) and warns there; under
#'   `"stop"` it does not wait, so that [frm()] itself stops. The
#'   rule counts work and does not read the clock, so the same call warns
#'   in the same place on any machine. Measured against `"ignore"`: 8 to
#'   23 percent on seven small models and on mixed models with 14 to 23
#'   outer parameters, 19 to 24 percent on a glm with 301 coefficients,
#'   and 3 percent or less on mixed models with 42 to 403 outer
#'   parameters, where the check waited. `"ignore"` skips it. A model
#'   without random effects then builds the exact Hessian at the first
#'   standard-error use. That is faster than the finite differences it
#'   replaces but takes more memory: on a bernoulli model with 10,000
#'   rows the peak working set rose by 350 MB with 200 coefficients and
#'   by 870 MB with 500. The
#'   warning names each parameter and the reason: a bound holds it, the
#'   data separate the outcomes, the likelihood is flat along it (a
#'   standard deviation at 0, a `mo()` simplex split by a category no
#'   row is in, parameters that enter only through a combination), a
#'   step along it raises the
#'   log-likelihood, or its Hessian row is not finite. The other
#'   parameters keep their standard errors, and a prediction, emmean or
#'   [hypothesis()] that moves along a lost direction gets none, with
#'   one warning per call. A fit that did not converge warns about that
#'   instead. A covariance parameter at the edge of its parameter space
#'   (a group standard deviation at zero, a correlation or mixing
#'   parameter at its limit) is reported as lme4 reports a singular fit,
#'   with a message, "Boundary (singular) fit", of class
#'   `frmtmb_cert_edge`; `"stop"` makes it an error too. When the
#'   optimizer stops with a non-zero code there (nlminb's "singular
#'   convergence") but the gradient is within `grad_tol` and every lost
#'   parameter is at its edge, the fit gets this message and not the
#'   convergence warning, as lme4's checkConv() does. A smooth,
#'   `gp()` or `hsgp()` term at its own limit loses those standard errors
#'   without a message, as mgcv reports a smoothing parameter at
#'   infinity. The exception is an approximate `gp(k = )` at the white
#'   limit of its basis, where `sdgp` and the length scales are not apart
#'   determined: it gets a message of class `frmtmb_cert_edge` (see
#'   [`frmtmb-gp`]).
#' @param importance_seed Seed for the standard normal draws of
#'   `frm(importance =)`. The draws are taken from a private random
#'   stream, so the fit neither reads nor disturbs the session's random
#'   state: the same seed gives the same answer to the last bit,
#'   whatever else has drawn random numbers.
#' @param importance_rounds Cap on the number of times
#'   `frm(importance =)` refreezes its proposal. Each round rebuilds
#'   the proposal at the current estimate and optimizes again, and the
#'   loop stops as soon as either the estimates move less than `1e-3`
#'   or the freshly anchored objective is stationary at them to
#'   `grad_tol`. Over 648 measured fits of six families that took one
#'   round in 398, two in 237, three in 12 and four in 1, so
#'   the default leaves one in hand; an unused round costs nothing, and
#'   each round actually taken costs one tape. A fit that uses every
#'   round warns.
#' @param importance_ess Effective sample size, as a fraction of the
#'   draw count, below which `frm(importance =)` warns and names the
#'   groups. The default `0.25` separates two measured regimes rather
#'   than clearing every design. A proposal that is working sits near
#'   the top of the range: the probe design behind this correction (60
#'   groups of 8 Bernoulli rows, correlated slope) holds a worst group
#'   of `0.95` at 1000 draws, and a gaussian response, where the
#'   correction has nothing to correct, holds exactly `1` at any draw
#'   count. The designs the warning is FOR sit below that, and draws
#'   are what move them: a correlated slope in `mu` plus a `sigma` block
#'   over 12 groups of 10 rows holds a worst group of `0.14` at 500 draws
#'   and `0.35` at 2000.
#' @param mo_search After the fit, refit each `mo()` term whose simplex
#'   has a weight at 0 with its scale coefficient held at the other sign,
#'   and keep the better fit (see "Monotonic effects" in [frm()]). Each
#'   sign of the coefficient has its own local maximum, and on
#'   brms_monotonic's `ls ~ mo(income) * age` the search took the fits
#'   at the maximum likelihood from 174 of 200 data sets to 199. It
#'   costs up to two refits of the whole model per such term, and so
#'   grows with the model: with it the fit took 2.0 times the objective
#'   evaluations it took without it on that model, and 3.3 to 3.8 times
#'   those of frmtmb 0.68.1 on a model of 5000 rows with a random
#'   intercept over 100 groups. A weight at 0 of a simplex that a
#'   family declares (`frmtmb_family(simplex_pars =)`, as the baseline
#'   of frmtmb.survival's `cox()` does) is checked the same way, at one
#'   objective value per such weight, and the model refitted from off
#'   the boundary when the likelihood rises from it. `FALSE` turns both
#'   off. A model without `mo()` terms or such a simplex is not
#'   affected.
#' @param verbose Report fit progress through [message()], one terse
#'   line per stage with its elapsed seconds, so a slow fit shows where
#'   the time went. `FALSE` (default) is silent and costs nothing.
#'   `TRUE` (or `1`) reports parsing, frame assembly, the autoscale
#'   pre-fit, tape construction, each optimizer run and restart,
#'   `sdreport()` when `se = TRUE`, and a closing line with the
#'   objective, the maximum absolute gradient, and the number of
#'   convergence warnings. The fit itself opens with a line naming the
#'   family, the mode (ML or REML, plus profile, quadrature, autoscale,
#'   prior), and the optimizer. `2` adds the optimizer's own trace, by
#'   setting `optCtrl$trace` unless you set it yourself. That trace is
#'   printed by [stats::nlminb()] / [stats::optim()] to standard
#'   output, not through `message()`, and a custom optimizer function
#'   receives `optCtrl` unchanged, so `verbose` does not reach it.
#'
#'   Use `suppressMessages()` to silence a verbose fit. The refit loops
#'   in [frm_bootstrap()], [influence()], and [frm_allfit()] force
#'   `verbose` off, so a verbose fit does not make them print hundreds
#'   of lines; [refit()] and [frm_multiple()] report normally.
#' @param quad_nodes Gauss-Hermite nodes per level for `frm(quadrature =
#'   TRUE)` over two nested blocks: one count for both levels, or the
#'   outer level's count and then the inner level's, from 1 to 50. The
#'   default `c(11, 15)` gives more nodes to the inner level, whose small
#'   groups are the least Gaussian. On 12 groups of 6 weighted Bernoulli
#'   rows in 24 inner groups, the log-likelihood error was 7e-6 at the
#'   default, 2.5e-7 at 21 nodes per level and 6e-10 at 31, against 0.85
#'   for the Laplace approximation. Memory and time grow with the rows
#'   times the product of the two counts. A model with one block per row
#'   does not read this setting: its rule is adaptive Gauss-Kronrod.
#' @param starts The number of starts of the start check, and of the
#'   jittered starts of a [mixture()] of ordinal families. `NULL`
#'   (default) runs the start check with 16 starts on a model of tier T3
#'   (a nonlinear body, a `gp()` term, a random slope or a `mo()` term on
#'   a family that states its tier, or a family whose likelihood can have
#'   several maxima; see "Scope" in [frmtmb-certificate]) and no start
#'   check on the other tiers, and no jittered starts. A positive number
#'   runs the start check with that many starts on a model of tier T1, T2
#'   or T3, and that many jittered starts on an ordinal mixture. `0` turns
#'   off the start check, the jittered starts and the swapped start
#'   (below). A model of tier U (a [mixture()], `custom_family()`, most
#'   extension families, an ODE body) runs no start check whatever this
#'   says: such a model can have a degenerate limit, such as a mixture
#'   component's collapse, that the check would rank as the highest point.
#'
#'   The start check. After the fit, [frm()] runs the optimizer from the
#'   start the fit uses when `start` is not given. It also runs it from
#'   `starts - 1` points of a Halton sequence in a box around that start.
#'   On each outer parameter the box is plus or minus `2 * max(1, u)` on
#'   the optimizer's scale, where `u` is the parameter's unit
#'   (`par_units`). On a centered model (below) the box is plus or minus 2
#'   centered units. The points stay inside the fit's bounds and come from
#'   a private random stream. A `start` of your own is not among them:
#'   starts around it stay on its plateau.
#'
#'   Where an end is higher than the fit by more than 1e-3 in
#'   log-likelihood, [frm()] fits the model again from that end. Where
#'   that fit ends above the first and its own checks place it at a
#'   maximum (a converged code or gradient, and a Laplace approximation
#'   that holds), [frm()] returns it, with its own standard
#'   errors and verdicts, and says so in a message of class
#'   `frmtmb_cert_moved`. In each of these cases the first fit is returned
#'   with a warning of class `frmtmb_cert_short`:
#'   * the fit from the higher end fails;
#'   * it does not end above the first fit;
#'   * it ends above the first fit, but its own checks do not place it at
#'     a maximum, and the first fit passes those checks (where the first
#'     fails them too, the higher fit is returned with its own verdicts).
#'
#'   Where an end is higher and no other of the fit and the ends reaches
#'   its point (within 1e-3), the fit returned, the higher one where it
#'   was kept, carries a warning of class `frmtmb_cert_short`, reason
#'   "starts_disagree". It says only that one start found that point, so
#'   the search may be thin there and another start may find a higher
#'   one. It does not say that the fit is wrong.
#'
#'   Starts that all end below the fit are not evidence against it, and
#'   say nothing. On a quadrature fit an end is read with the rule
#'   anchored at it, and that rule can misread a point where a standard
#'   deviation is near 0. So there a higher end that its fit does not
#'   reach is not evidence either: the first fit is returned and nothing
#'   is said. A higher end whose fit [frm()] would refuse is not
#'   returned: in a gap that a nonlinear body's poles leave, where the
#'   data do not place the pole, the first fit is returned with its own
#'   verdicts. Where the fit's own objective cannot be read at its point,
#'   no end can be compared with it, and a warning of class
#'   `frmtmb_cert_undetermined` says so.
#'
#'   A fit whose own verdict says that it runs toward a limit or an edge
#'   (separation, a nonlinear body's pole wall, an asymmetric Laplace
#'   quantile that runs out, and the like) runs no start check. A start
#'   would only follow such a fit to that limit, and the verdict stands.
#'   A `gp()` length scale at its white limit is not such a verdict: the
#'   likelihood is level along that length scale only. Nor is a nonlinear
#'   body's ridge to its linear limit: the ridge has no maximum, but the
#'   body can have a higher maximum inside, which the starts can find.
#'
#'   On a model with centered coordinates and no prior (a random slope
#'   that autoscale centers), the starts run in those coordinates, where
#'   the fit itself was found, and the values are compared there. They
#'   keep the digits that the user's coordinates lose near a singular
#'   covariance. With a finite bound, the starts run in the user's
#'   coordinates. An end outside the region that a family or a covariance
#'   structure states (`frmtmb_family(admissible =)`) is not reported.
#'   The warnings and messages of the first fit wait until the check has
#'   chosen the fit, and only the returned fit's are said. On T3 the
#'   certificate's "certified" then means "searched": no higher point was
#'   found from these starts. It does not mean that the point is the
#'   global maximum.
#'
#'   The cost. The check runs the optimizer again from each start, with
#'   the fit's own caps of 1000 iterations and 1000 evaluations as nlminb
#'   counts them. These are not a hard limit: a start can take more
#'   evaluations of the likelihood than that. Where it finds a higher end,
#'   it fits once more from that end. So a fit that runs the check takes
#'   several times as long as the fit alone. The extra time is largest where one
#'   evaluation of the likelihood is slow (large data, many random
#'   effects, a slow family). A fit that runs no start check costs what it
#'   did.
#'
#'   For a slow model that you have already checked, you can set a smaller
#'   `starts` (such as 4 or 8), or `starts = 0`, when you fit it again to
#'   the same data. Do this only where the check with the default did not
#'   move the fit (no `frmtmb_cert_moved` message). Where it did, a fit
#'   with fewer starts can return the shorter fit again, and say nothing.
#'   A check on one data set does not cover another. Each new data set,
#'   such as each replicate of a bootstrap or a simulation, can need its
#'   own check: similar data sets can have different maxima. Fewer starts
#'   also search less. In the package's measurements, a higher maximum
#'   was often found only by one of the last starts, and fewer starts
#'   missed it. `starts = 0` turns the check off.
#'
#'   The jittered starts. After the fit from the default start, the
#'   model is refitted from each jittered start, every outer parameter
#'   moved by a normal draw with standard deviation 0.5 (a coefficient by
#'   0.5 over the root mean square of its column). The fit keeps the best
#'   of these converged points at which no component is degenerate.
#'   Maximum likelihood for an ordinal mixture often has its supremum at
#'   a step function, a degenerate boundary where a component's slopes
#'   and thresholds run off, so the best start ranked by the likelihood
#'   alone picks it more often than it escapes it. Only runs that the
#'   optimizer calls converged are ranked. A point counts as degenerate
#'   when a component is a step function, when its thresholds collapse
#'   or one has no row near it, or when a threshold the data place has a
#'   standard error above 100 on the latent scale or none at all. The
#'   rule:
#'
#'   * A fit from the default start with no degenerate component is
#'     replaced only by a better maximum, by more than `grad_tol` in
#'     log-likelihood, with no degenerate component either.
#'   * A fit whose thresholds collapsed, or ran off where no row is near,
#'     is kept as it is, and no jittered starts run: which of two points
#'     of one likelihood carries that flag is decided by how far the
#'     optimizer ran. A fit flat only by a threshold's standard error (or
#'     a lost one) is replaced by a better maximum without a degenerate
#'     component, as above.
#'   * A step function, or a component whose sharpening cannot be
#'     measured, is replaced by the best converged point without one,
#'     whatever its likelihood. When the optimizer did not call the
#'     default fit converged, only a point the degenerate check passes
#'     replaces it, and a fit with no step function that did not converge
#'     is kept as it is.
#'   * When a start reached a step function above the point returned,
#'     [frm()] says so in a message of class
#'     `frmtmb_cert_moved`, not a warning: the point returned is
#'     the better answer. `logLik()` and the information criteria are
#'     those of the point returned.
#'
#'   The swapped start. A fit from scratch (no `start` of your own, not a
#'   refit) of a mixture whose components are of different families,
#'   such as `mixture(cumulative(), sratio())`, is refitted once from the
#'   default fit with the parameters of the components swapped between
#'   the families: each other assignment of the components to the
#'   families is one refit. The fit returns that refit when it converged,
#'   is higher by more than `grad_tol` per unit of mean case weight, and
#'   has no degenerate component; then four refits from it, each
#'   parameter moved by a normal draw with standard deviation 0.1, check
#'   it, and the best of these ends without a degenerate component is
#'   returned. [frm()] says so in a message of class
#'   `frmtmb_cert_moved`. A swapped start at which the objective equals
#'   the fit's, to rounding, is the same model, and no refit runs: two
#'   components of one family, link and terms with the same priors
#'   (`mixture(cumulative(), cumulative())`), or `sratio()` and `cratio()`
#'   under the logit. Three components try every other assignment (5
#'   refits), four or more the pairwise swaps only. `update()` is a fit
#'   from scratch and runs the swap.
#'
#'   On 320 fits of `mixture(cumulative(), cumulative())` and
#'   `mixture(cumulative(), sratio())` with a random intercept or slope
#'   (300 rows and 20 groups, 1000 rows and 50 groups), the default ended
#'   below a better clean maximum without a warning on 19 fits before
#'   the swap and on 3 after it; the 3 are two fits of one family, which
#'   no swap can help, and one 0.04 short. No fit moved down. The swap
#'   cost a median 2.0 to 3.8 times the fit on the mixtures of two
#'   families (6.9 times where it was kept, for its four checking runs)
#'   and a median 1.0 on the others. Without random effects, on two families
#'   with 300 and 1000 rows, the swap was kept on 5 and 15 of 40 fits,
#'   and the fit ended above the 10 jittered starts' answer on 16 and 15
#'   of 40 and below it on 4 and 3.
#'
#'   No fit runs jittered starts by default. With random effects they
#'   cost a median 18 times the fit (5.2 to 95.8) on 320 fits with a
#'   random intercept or slope over 20 or 50 groups, and 5.6 to 7.1 times
#'   without random effects; they moved 3 to 7 of 40 fits up without
#'   random effects, and 0 to 11 off a step function. A point the
#'   degenerate check passes is not always a clean maximum, and the answer
#'   is the best of the points these starts reach, not the best there is:
#'   check the standard errors of a fit that moved. Under brms 2.23.0's
#'   default priors, the posterior density at two step functions was 53
#'   to 56 units below that at the proper point, and
#'   `rstan::optimizing()` reached a posterior mode near that point.
#'
#'   Refits that warm-start from a fit, [frm_bootstrap()],
#'   [influence()] and [refit()] among them, run no swapped start and no
#'   jittered starts unless `starts` is a number: then every replicate
#'   runs that many, as costly as the fit's: on 4 fits with `(1 | g)`
#'   and 300 rows, [influence()] over the groups took 3185 seconds with
#'   `starts = 10` and 52 without. Without them a replicate starts at
#'   the fit's point and often stops short of a better proper maximum:
#'   12 of 40 bootstrap replicates and 47 of 80 deletion refits of 8 such
#'   fits ended below the same replicate with `starts = 10`.
#'   [frm_allfit()] runs neither,
#'   so that its optimizers' spread still shows a second maximum. Under
#'   `autoscale` they run in the fit that is reported, not in its
#'   pre-fit. The draws come from a private stream with a named generator
#'   and a fixed seed, so a fit neither reads nor changes the session's
#'   random state, and the same call gives the same fit under any
#'   [RNGkind()]. A model of other families is not affected.
#' @param nl_starts Whether a fit with a nonlinear body runs the sign
#'   probe and the pole restart. The sign probe, from the default start
#'   only, fits from each sign pattern of the body's coefficients (message
#'   class `frmtmb_cert_moved`). The pole restart fits from beyond a
#'   pole of the body that holds the fit, and from inside gaps of the data
#'   where a pole of the body can sit between rows: gaps much wider than
#'   the gaps around them, and gaps across which the response of a body of
#'   the mean jumps much further than around them, at most two of each
#'   kind for each coefficient and denominator (message class
#'   `frmtmb_cert_moved`; from a `start` of your own, a warning of class
#'   `frmtmb_cert_short` that the point is not the maximum). A pole between
#'   two rows whose responses differ by no more than the noise does not
#'   start a run, so such a maximum is not sought; an outlying row can
#'   start one, and the maximum found can then fit that row alone: frm()
#'   keeps it, and a warning of class `frmtmb_cert_short` names the
#'   one or two rows that carry its gain: with them left out, the choice
#'   between the two starts flips or is left open, as far as the refits
#'   without them reached. For a named row whose wall borders the gap the
#'   pole sits in, or is cut off from it only by the other named row, and
#'   which the kept fit gains on, the warning also says that the pole
#'   fits that row and that the standard errors at such a spike are not
#'   reliable. The
#'   warning also comes on a weak pole whose gain over the fit without it
#'   is at the level of the noise, since that choice then rests on one or
#'   two rows: on 60 rows of `0.2 / (x - 2)` plus normal noise of sd 2,
#'   with no rows near 2, 12 of 21 fits that kept a gap start warn, 6 of
#'   them naming a row beside the pole. A pole that three or more rows
#'   carry is flagged only where leaving out one or two of them flips the
#'   choice: with three adjacent rows moved by 40 noise sd under
#'   `c + a / (x + b)`, one fit of three kept the pole with only the
#'   `frmtmb_cert_moved` message, and one warned, naming two of the
#'   rows. Give `start` in a gap to fit from there. Where a run from a
#'   gap rises
#'   toward the pole of a row, the likelihood has no maximum there, and
#'   a warning of class `frmtmb_cert_short` says so. `TRUE` (default)
#'   runs both. `FALSE` turns off the sign probe and the pole restart. A
#'   fit can still restart from a saddle point (message class
#'   `frmtmb_cert_moved`); this switch does not change that, nor the
#'   warning that a fit is on a ridge to a limit of its body
#'   (`frmtmb_cert_undetermined`).
#' @param smooth_sd_refit Whether a fit with a smooth (`s()`, `t2()`,
#'   `ps()`) runs the optimizer again from where it stopped, once for
#'   each smooth's standard deviation, with that sd moved across its
#'   boundary: down to the boundary when the fit stopped with it inside,
#'   up to its term's scale when the fit stopped with it at the boundary.
#'   The higher maximum is kept, when it gains more than `grad_tol`. The
#'   likelihood of a smooth's sd can have a local maximum on one side of
#'   the boundary below a higher one on the other, and the optimizer can
#'   stop at the lower one with code 0 and no warning: `bf(y ~ s(x1),
#'   sigma ~ s(x2))` on `mgcv::gamSim(6)` data stopped 0.14 to 0.59 below
#'   the maximum on 3 of 20 data sets. Each run costs about one more
#'   optimization of the whole model: over ten designs of one to four
#'   smooths the median fit took 0.48 s with the runs and 0.24 s without
#'   them, and a fit of 500 rows with eight smooths took 24 s against 5
#'   s. `TRUE` (default) runs them. `FALSE` turns them off, for speed,
#'   and can leave a fit short of the maximum in silence. It does not
#'   turn off the restart from a larger sd of a variance component that
#'   stopped near zero, nor the Newton steps from the stop. The runs need
#'   the default optimizer (`"nlminb"`) and an `optCtrl` that does not
#'   stop earlier than the default's, and do not run under `importance`.
#'   A model without a smooth is not affected.
#' @param quad_max_gb Limit, in GB, on the memory that `frm(quadrature =
#'   TRUE)` over two nested blocks may add. The fit predicts that memory
#'   before the Laplace warm start, from three small probe tapes and a
#'   cost per family measured on 20 families, and stops with a message
#'   that gives the prediction and the remedies when it is above the
#'   limit. On those families the prediction was 1.22 to 1.61 times the
#'   measured peak. A family not measured is predicted with the largest
#'   measured cost, so its prediction can be several times its peak. At
#'   the default nodes, 3000 Bernoulli rows took about 0.5 GB, 3000
#'   Student rows 5.3 GB, and 40 censored Beta rows 3.7 GB.
#' @return A list of control settings.
#'
#' @srrstats {RE2.0} Data transformations are documented and can be turned
#'   off. `autoscale` is the only transformation of predictor values,
#'   `FALSE` turns it off, its default engages it only for a column
#'   spread below 1e-3 (0.05 for a random slope), and the
#'   documentation states exactly which
#'   columns qualify, which are never touched (intercepts, factor
#'   contrasts, smooth bases, `mo()`/`mi()` columns), and that results are
#'   always mapped back and reported on the original scale. `sparse_x`
#'   changes only the storage of the design and is documented as leaving
#'   estimates identical. Factor handling is delegated to
#'   `stats::model.matrix()` with the contrasts frozen at fit time and
#'   reapplied to `newdata`.
#' @srrstats {RE2.3} `autoscale = TRUE` centers and scales qualifying
#'   continuous fixed-effect columns, that is, converts them to z-scores.
#'   Centering is applied only where an intercept exists to absorb the
#'   shift, and the effect is exercised in `tests/testthat/test-autoscale.R`,
#'   which checks that the scaled and unscaled fits agree.
#' @srrstats {RE3.2} Convergence thresholds have documented defaults:
#'   `grad_tol = 1e-3` on the maximum absolute gradient at the optimum
#'   and on the log likelihood one Newton step from it would still buy,
#'   and `optCtrl = list(iter.max = 1000, eval.max = 1000)` for the
#'   built-in optimizers. Both appear in the usage section of the manual
#'   page with an `@param` describing them.
#' @srrstats {RE3.3} Those thresholds can be set explicitly:
#'   `grad_tol` for the gradient criterion, `optCtrl` for the optimizer's
#'   own tolerances and iteration caps, `restarts` for how many times to
#'   restart from the current optimum while the gradient is still above
#'   `grad_tol`, and `optimizer` to substitute another optimizer
#'   altogether.
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' dd <- data.frame(x = rnorm(n), g = factor(rep(1:10, 20)))
#' dd$y <- rnorm(n, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#'
#' # another optimizer, with its own control list
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd,
#'            control = frmtmb_control(optimizer = "optim",
#'                                     optCtrl = list(maxit = 500)))
#' fit$opt$convergence
#'
#' # a tighter gradient criterion, with restarts from the current
#' # optimum until it is met
#' frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd,
#'     control = frmtmb_control(grad_tol = 1e-4, restarts = 3))
#'
#' # badly scaled predictors: fit an internally standardized copy first,
#' # then warm-start the reported fit from it
#' dd$xbig <- dd$x * 1e5
#' frm(bf(y ~ xbig + (1 | g)) + gaussian(), data = dd,
#'     control = frmtmb_control(autoscale = TRUE))
#'
#' # the object is a plain list, so it can be built once and reused
#' ctrl <- frmtmb_control(check_nlev_1 = "ignore")
#' ctrl$optimizer
#' @export
frmtmb_control <- function(optimizer = "nlminb",
                           optCtrl = list(iter.max = 1000, eval.max = 1000),
                           restarts = 1, grad_tol = 1e-3,
                           profile = FALSE, sparse_x = FALSE,
                           autoscale = NULL,
                           check_nlev_1 = c("warning", "ignore", "stop"),
                           check_olre = c("warning", "ignore", "stop"),
                           check_se = c("warning", "ignore", "stop"),
                           check_mi = c("warning", "ignore", "stop"),
                           importance_seed = 1L, importance_rounds = 5L,
                           importance_ess = 0.25, mo_search = TRUE,
                           verbose = NULL, quad_nodes = c(11L, 15L),
                           quad_max_gb = 4, starts = NULL,
                           nl_starts = TRUE,
                           smooth_sd_refit = TRUE) {
  # The three flags below reach isTRUE() later, which reads a
  # string or a length-2 vector as FALSE; checking here refuses the
  # mistake instead of quietly turning the option off.
  check_flag(profile, "profile")
  check_flag(sparse_x, "sparse_x")
  check_flag(mo_search, "mo_search")
  check_flag(nl_starts, "nl_starts")
  check_flag(smooth_sd_refit, "smooth_sd_refit")
  # NULL is the default rule (autoscale_decide()), not a third flag value
  if (!is.null(autoscale)) check_flag(autoscale, "autoscale")
  check_count(restarts, "restarts", min = 0L)
  check_positive(grad_tol, "grad_tol")
  check_count(importance_seed, "importance_seed", min = 0L)
  check_count(importance_rounds, "importance_rounds", min = 1L)
  check_positive(importance_ess, "importance_ess")
  # one count for both levels, or outer then inner
  if (!is.numeric(quad_nodes) || !length(quad_nodes) %in% 1:2 ||
        anyNA(quad_nodes) || any(quad_nodes != round(quad_nodes)) ||
        any(quad_nodes < 1) || any(quad_nodes > 50)) {
    frm_stop("`quad_nodes` must be one or two whole numbers from 1 to 50 ",
             "(the Gauss-Hermite nodes of the outer and the inner level), ",
             "not ", arg_desc(quad_nodes), call. = FALSE)
  }
  quad_nodes <- rep_len(as.integer(quad_nodes), 2L)
  check_positive(quad_max_gb, "quad_max_gb")
  # NULL is the default rule (mixture_starts_count()), not a count
  if (!is.null(starts)) starts <- check_count(starts, "starts", min = 0L)
  if (importance_ess > 1) {
    frm_stop("`importance_ess` is an effective sample size as a FRACTION ",
             "of the draw count, so it lies in (0, 1]; ",
             format(importance_ess), " asks for more effective draws than ",
             "there are draws", call. = FALSE)
  }
  # Only the SHAPE of `optimizer` is checked here. Which names are
  # known is settled at fit time, on purpose: that refusal carries the
  # family and mode of the fit it was raised from ("raised while
  # fitting: gaussian, ML, nope"), which a check in this constructor
  # could not know. A length-2 value has no such excuse - it used to
  # reach switch() and report "EXPR must be a length 1 vector" once per
  # element.
  if (!is.function(optimizer) &&
        !(is.character(optimizer) && length(optimizer) == 1L &&
            !is.na(optimizer))) {
    frm_stop("`optimizer` must be a single optimizer name or a function, ",
             "not ", arg_desc(optimizer), call. = FALSE)
  }
  if (!is.list(optCtrl)) {
    frm_stop("`optCtrl` must be a list of options for the optimizer, e.g. ",
             "optCtrl = list(iter.max = 1000), not ", arg_desc(optCtrl),
             call. = FALSE)
  }
  # refused here as at the fit, before any work
  if (identical(optimizer, "optim")) optim_lbfgsb_ctrl(optCtrl)
  # verbose stays NULL when unset, which is how frm(verbose =) knows an
  # explicit control value must win over its own shortcut
  list(optimizer = optimizer, optCtrl = optCtrl, restarts = restarts,
       grad_tol = grad_tol, profile = isTRUE(profile),
       sparse_x = isTRUE(sparse_x), autoscale = autoscale,
       check_nlev_1 = frm_match_arg(check_nlev_1),
       check_olre = frm_match_arg(check_olre),
       check_se = frm_match_arg(check_se),
       check_mi = frm_match_arg(check_mi),
       importance_seed = as.integer(importance_seed),
       importance_rounds = as.integer(importance_rounds),
       importance_ess = importance_ess, mo_search = isTRUE(mo_search),
       verbose = verbose, quad_nodes = quad_nodes,
       quad_max_gb = quad_max_gb, starts = starts,
       nl_starts = isTRUE(nl_starts),
       smooth_sd_refit = isTRUE(smooth_sd_refit))
}

#' lme4's lmerControl runs a battery of structural checks before the fit
#' and gives each one an ignore/warning/stop setting; these are the two
#' that change what a frmtmb fit MEANS rather than how fast it runs.
#' Both currently fit silently to an answer the user did not ask for.
#' `[lme4 lmerControl checks]`
#'
#' @noRd
re_check_act <- function(what, msg, cert = NULL, pars = character(0)) {
  # the standard-error check's own verdicts are the certificate's
  # (R/cert.R), and keep its class under "stop"
  if (!is.null(cert)) {
    return(switch(what %||% "warning",
                  ignore = invisible(NULL),
                  stop = cert_signal(msg, cert, pars = pars, kind = "error"),
                  cert_signal(msg, cert, pars = pars)))
  }
  switch(what %||% "warning",
         ignore = invisible(NULL),
         stop = frm_stop(msg, call. = FALSE),
         frm_warning(msg, call. = FALSE))
}

#' Runs those two checks over the assembled random-effect blocks, before
#' any fitting starts: a scalar term whose grouping factor has one level,
#' and an observation-level term on a response whose residual sd already
#' holds that variance. Each check reports through `re_check_act()`, so
#' the control setting decides between silence, a warning, and an error.
#'
#' Returns the checks that found something, or `NULL`: either structure
#' leaves a variance with no standard error, which se_check() then does
#' not report a second time.
#'
#' @noRd
check_re_structure <- function(spec, frame, control) {
  gaussian_like <- c("gaussian", "lognormal")
  found <- list()
  # the outer names of a block's variances, as outer_par_map() gives them
  # once there is a fit, for the verdict's record
  tpl <- frame[["par_template"]]
  outer_of <- function(cp, idx) {
    v <- names(tpl[[cp]]) %||% paste0(cp, "_", seq_along(tpl[[cp]]))
    v[idx]
  }
  for (bk in frame[["re_blocks"]]) {
    # smooth / gp / hsgp blocks carry a synthetic n_levels of 1 and no
    # grouping levels at all; only real grouping factors are checked
    if (is.null(bk[["levels"]])) next
    lp <- frame[["linpreds"]][[bk[["components"]][[1L]]$lp_key]]
    term <- re_check_term(spec, bk, lp)
    # A structured block over several terms per level (ar1, us, the
    # spatial covstructs) is a single realization of a field, and one
    # group level is the normal way to write it; only a SCALAR term
    # loses its variance to a single level, and only where the fixed
    # design of its predictor holds the term's one column too (an
    # intercept): under `0 + x` the one shift is a datum of its own, and
    # its sd has a maximum (1.0065, SE 0.71, on one such fit)
    if (bk[["n_levels"]] == 1L && bk[["dim"]] == 1L) {
      # in a nonlinear model the shift can also be another nlpar's,
      # where the body reads the two only through their sum
      own <- re_col_in_fixed(lp, bk)
      via <- if (!own) nlev1_body_partner(frame, lp, bk)
      if (!own && is.null(via)) next
      re_check_act(
        control$check_nlev_1,
        paste0("Grouping factor '", bk[["group_name"]], "' in ",
               term, " has a single level, so its variance is ",
               "not identified and collapses to zero. Drop the term (it ",
               if (is.null(via)) {
                 "is absorbed by the intercept"
               } else {
                 paste0("is absorbed by nlpar '", via, "', which the ",
                        "nonlinear formula adds to it")
               },
               "), or set ",
               "frmtmb_control(check_nlev_1 = \"ignore\")"),
        cert = "nlev_1", pars = outer_of("theta", bk[["theta_idx"]]))
      if (identical(control$check_nlev_1 %||% "warning", "warning")) {
        found[[length(found) + 1L]] <- list(
          kind = "nlev_1", theta_idx = bk[["theta_idx"]])
      }
      next
    }
    resp <- spec$responses[[lp[["resp"]]]]
    fam <- resp$family
    if (is.null(fam)) next
    # se() supplies the residual sd row by row and a constant dpar pins
    # it outright; either way sigma is no longer free to absorb the
    # observation-level variance, so the two are identified. That is
    # exactly the random-effects meta-analysis, where the
    # observation-level term IS the between-study variance.
    sigma_free <- is.null(resp$aterms[["se"]]) &&
      is.null(frame[["linpreds"]][[linpred_key(lp[["resp"]],
                                  "sigma")]]$constant)
    # a row's variance is tau^2 + sigma_i^2 / w_i. Where sigma is free in
    # each cell of its design and the weights do not differ inside a
    # cell, tau^2 trades with the cells' sigmas at every point: only the
    # sums are identified. A sigma that moves inside a cell (a slope, an
    # offset or weights that differ there) separates them, and so do a
    # nonlinear link and student's tails. olre_confounded() is the costly
    # test (1.2 s per block at 1e6 rows), so it runs last, below.
    # A known-structure block is not an OLRE even with one row per
    # level. Its levels are correlated through a fixed matrix
    # (cs_levels_coupled(): gr(cov = A), gr(prec = Q), car(), spde(), a
    # registered field) or its covariance is fixed outright (equalto),
    # so the block covariance is no longer proportional to the identity
    # and the residual sd is not a reparameterization of it. That is the
    # animal model: the additive genetic variance and the residual
    # variance are separately identified precisely BECAUSE A is not the
    # identity.
    structured <- cs_levels_coupled(bk) ||
      identical(bk[["covstruct"]], "equalto")
    sig <- frame[["linpreds"]][[linpred_key(lp[["resp"]], "sigma")]]
    if (sigma_free && !structured &&
        bk[["n_levels"]] == frame[["n_obs"]] && bk[["dim"]] == 1L &&
        fam[["family"]] %in% gaussian_like &&
        bk[["dpar"]] %in% (fam[["primary_dpars"]] %||% "mu") &&
        olre_confounded(frame, lp)) {
      re_check_act(
        control$check_olre,
        paste0(term, " gives every observation its own ",
               "random effect, and for a ", fam[["family"]], " response that ",
               "variance is confounded with the residual sd: only their ",
               "sum is identified, so the split between them is ",
               "arbitrary. Observation-level random effects are ",
               "meaningful for discrete families (overdispersion), not ",
               "here. Set frmtmb_control(check_olre = \"ignore\") to ",
               "keep it"),
        cert = "olre",
        pars = c(outer_of("theta", bk[["theta_idx"]]),
                 if (identical(sig[["par"]], "betad")) {
                   outer_of("betad", sig[["idx"]])
                 },
                 # a mo() term moves its simplex along with the cells
                 unlist(lapply(sig[["mo"]], function(m) {
                   outer_of(m$zeta, seq_along(tpl[[m$zeta]]))
                 }))))
      if (identical(control$check_olre %||% "warning", "warning")) {
        found[[length(found) + 1L]] <- list(
          kind = "olre", theta_idx = bk[["theta_idx"]],
          resp = lp[["resp"]])
      }
    }
  }
  invisible(if (length(found)) found)
}

#' Whether a scalar block's one column lies in the span of its
#' predictor's fixed design, so that one level of it is a shift the
#' fixed coefficients already make.
#'
#' @noRd
re_col_in_fixed <- function(lp, bk) {
  X <- lp[["X"]]
  Z <- lp[["Z"]]
  if (is.null(Z) || !length(bk[["c_idx"]])) return(TRUE)
  z <- as.numeric(Z[, bk[["c_idx"]][1L]])
  if (is.null(X) || !NCOL(X)) return(FALSE)
  X <- as.matrix(X)
  qr(cbind(X, z))$rank == qr(X)$rank
}

#' The nlpar that takes a one-level scalar block's shift through the
#' nonlinear formula, or `NULL`. Where every formula of the response
#' that reads the block's nlpar `b` or another nlpar `a` has the same
#' derivative in each (`D()` gives identical expressions), the formulas
#' read the two only through `a + b`, and a shift of `b` by `u * z` is
#' undone by one of `a` by `-u * z` wherever `z` lies in `a`'s fixed
#' design. A formula `D()` cannot read is taken as not confounded.
#'
#' @noRd
nlev1_body_partner <- function(frame, lp, bk) {
  Z <- lp[["Z"]]
  b <- bk[["dpar"]]
  if (is.null(Z) || !length(bk[["c_idx"]]) || !is.character(b)) {
    return(NULL)
  }
  z <- as.numeric(Z[, bk[["c_idx"]][1L]])
  same <- Filter(function(l) identical(l[["resp"]], lp[["resp"]]),
                 frame[["linpreds"]])
  bodies <- lapply(Filter(function(l) !is.null(l[["nl_body"]]), same),
                   `[[`, "nl_body")
  if (!any(vapply(bodies, function(e) b %in% all.vars(e), NA))) {
    return(NULL)
  }
  deriv_same <- function(e, a) {
    v <- all.vars(e)
    if (!(a %in% v) && !(b %in% v)) return(TRUE)
    if (!(a %in% v) || !(b %in% v)) return(FALSE)
    isTRUE(tryCatch(identical(stats::D(e, a), stats::D(e, b)),
                    error = function(err) FALSE))
  }
  for (l in same) {
    a <- l[["dpar"]]
    # is.null() first: NCOL(NULL) is 1 before R 4.4.0
    if (identical(a, b) || !is.null(l[["nl_body"]]) ||
        is.null(l[["X"]]) || !NCOL(l[["X"]])) next
    if (!all(vapply(bodies, deriv_same, NA, a = a))) next
    # a mo() column of X is not a column the coefficient multiplies
    mo_cols <- unlist(lapply(l[["mo"]], `[[`, "col"))
    X <- as.matrix(l[["X"]])
    if (length(mo_cols)) X <- X[, -mo_cols, drop = FALSE]
    if (NCOL(X) && nrow(X) == length(z) &&
        qr(cbind(X, z))$rank == qr(X)$rank) {
      return(a)
    }
  }
  NULL
}

#' Whether an observation-level effect on `lp` is confounded with its
#' response's sigma at every point: an identity link on `lp`; sigma's
#' fixed design saturated over its distinct rows (its rank is the number
#' of distinct rows: an intercept, factors and their interactions), so
#' each cell of rows has a sigma of its own, or an intercept and one
#' `mo()` term, whose cells are its codes; no other term of sigma's own;
#' and `w * exp(-2 * offset)` the same on every row of a cell with a
#' positive weight (on every such row, for `mo()`), with the cell's
#' weights summing to its rows with a positive weight. Then tau^2 + sigma_c^2 *
#' exp(2 o) / w is one number per cell, tau^2 moves along it, and the
#' weights' (1 - w) * log(sigma_c) terms cancel.
#'
#' @noRd
olre_confounded <- function(frame, lp) {
  lk <- lp[["link"]]
  if (is.list(lk)) lk <- lk[["name"]]
  if (!is.null(lk) && !identical(lk, "identity")) return(FALSE)
  sig <- frame[["linpreds"]][[linpred_key(lp[["resp"]], "sigma")]]
  if (is.null(sig) || !identical(sig[["par"]], "betad") ||
        !length(sig[["idx"]]) || !is.null(sig[["nl_body"]])) {
    return(FALSE)
  }
  # a random effect, smooth or other term on sigma ties the cells'
  # sigmas through its own distribution, so they do not trade freely
  # (the frame keeps a random effect's columns in Z, not in a list)
  extra <- c("smooths", "gps", "mo_mm", "me", "mi", "cs")
  # is.null() first: NCOL(NULL) is 1 before R 4.4.0
  if (any(lengths(sig[extra]) > 0L) ||
        (!is.null(sig[["Z"]]) && ncol(sig[["Z"]]) > 0L)) {
    return(FALSE)
  }
  X <- as.matrix(sig[["X"]])
  n <- nrow(X)
  if (!NCOL(X) || !n) return(FALSE)
  mo <- sig[["mo"]]
  if (length(mo)) {
    # one mo() term beside an intercept, a + b * m_c with m_c monotone
    # from 0 at the lowest code to 1 at the highest, reaches every
    # monotone vector of cell values. tau^2 moves every cell's sigma^2
    # by the same amount, which keeps their order, so the cells are
    # saturated inside the constraint
    m <- mo[[1L]]
    if (length(mo) != 1L || !is.null(m[["mult"]]) ||
          length(m[["col"]]) != 1L || length(m[["codes"]]) != n) {
      return(FALSE)
    }
    x0 <- X[, -m[["col"]], drop = FALSE]
    if (NCOL(x0) != 1L || x0[1L] == 0 || any(x0 != x0[1L])) return(FALSE)
    cell <- as.integer(factor(m[["codes"]]))
  } else {
    cell <- match(do.call(paste, c(as.data.frame(X), sep = "\r")),
                  unique(do.call(paste, c(as.data.frame(X), sep = "\r"))))
    if (qr(X)$rank != max(cell)) return(FALSE)
  }
  w <- rep_len(as.numeric(
    frame[["aterm_values"]][[lp[["resp"]]]][["weights"]] %||% 1), n)
  o <- as.numeric(sig[["offset"]] %||% 0)
  s <- w * exp(-2 * rep_len(o, n))
  live <- s > 0
  if (!any(live)) return(FALSE)
  # the trade keeps the order of the mo() cells only where every cell
  # moves its sigma^2 by the same amount, so s is one number on every
  # row there, not only inside each cell
  if (length(mo)) cell[live] <- 1L
  rng <- vapply(split(s[live], cell[live]), function(v) {
    diff(range(v)) / max(abs(v))
  }, 0)
  if (!all(rng <= 1e-12)) return(FALSE)
  # a weight multiplies its row's log-likelihood, so with the effect
  # integrated out a row adds (1 - w) * log(sigma) besides the normal
  # term of variance tau^2 + sigma^2 / w. The trade moves the cell's
  # log(sigma), which leaves the likelihood flat only where the cell's
  # weights sum to its rows with a positive weight
  if (length(mo)) cell <- as.integer(factor(mo[[1L]][["codes"]]))
  gap <- vapply(split(w[live], cell[live]), function(v) {
    abs(sum(v) - length(v)) / length(v)
  }, 0)
  all(gap <= 1e-12)
}

#' A block's term as check_re_structure() names it: in backticks, as the
#' formula writes it. A multivariate model's frame labels the block with
#' its response ("y 1 | obs"), which no formula holds, so the prefix
#' goes and the response is named after the term instead.
#'
#' @noRd
re_check_term <- function(spec, bk, lp) {
  lab <- bk[["term_label"]] %||% ""
  r <- lp[["resp"]]
  if (length(spec$responses) < 2L || is.null(r)) {
    return(paste0("`", lab, "`"))
  }
  rn <- spec$responses[[r]]$resp_name %||% r
  pre <- paste0(rn, " ")
  if (startsWith(lab, pre)) lab <- substring(lab, nchar(pre) + 1L)
  paste0("`", lab, "` of response ", rn)
}

#' The objective as nlminb sees it: a NaN at a TRIAL point becomes +Inf.
#'
#' A link whose inverse is undefined on part of the line (`1/mu^2` below
#' zero, `inverse` for a positive mean, `identity` or `log` for a
#' probability) makes the objective NaN wherever a line search overshoots
#' into that part. PORT treats NaN and +Inf alike, backtracking from
#' either, but R's nlminb warns "NA/NaN function evaluation" for each
#' NaN, so a correct `inverse.gaussian()` fit on its default link warned
#' every time. Measured on the same tape, the two values give the same
#' iterates to the last bit and differ only in the warning.
#'
#' The START is passed through unchanged: an objective that is NaN
#' where the optimizer begins is a broken model, not an overshoot, and
#' keeps its warning. Every mapped trial is counted into
#' `nonfinite_trials` on the result, so the event stays measurable.
#'
#' `tally`, an environment holding `n`, is counted into as each trial is
#' mapped rather than when nlminb returns: optimize_obj() keeps one total
#' across its restarts, and a run that raises (and is retried from its
#' best point) never returns a result that could carry its count.
#'
#' It also remembers the last point tried and the best finite one, for
#' `nlminb_best_par()`.
#'
#' @noRd
nlminb_trial_fn <- function(fn, tally = NULL) {
  st <- new.env(parent = emptyenv())
  st$n_eval <- 0L
  st$n_mapped <- 0L
  st$last_par <- NULL
  st$last_val <- NA_real_
  st$best_par <- NULL
  st$best_val <- Inf
  list(
    fn = function(par) {
      v <- fn(par)
      st$n_eval <- st$n_eval + 1L
      st$last_par <- par
      st$last_val <- if (length(v) == 1L) as.numeric(v) else NA_real_
      if (length(v) == 1L && is.finite(v) && v < st$best_val) {
        st$best_val <- as.numeric(v)
        st$best_par <- par
      }
      if (st$n_eval > 1L && length(v) == 1L && is.nan(v)) {
        st$n_mapped <- st$n_mapped + 1L
        if (!is.null(tally)) tally$n <- tally$n + 1L
        return(Inf)
      }
      v
    },
    count = function() st$n_mapped,
    last = function() list(par = st$last_par, val = st$last_val),
    best = function() list(par = st$best_par, val = st$best_val)
  )
}

#' The point nlminb's result should report.
#'
#' When PORT stops on a trial it rejected (a mapped NaN or an infinite
#' objective, typically with "false convergence (8)"), `par` is that
#' trial while `objective` is the best value seen, so the two describe
#' different points. Every caller reads the estimates off `par`, and
#' frm()'s restart starts from it: on a cs() ordinal mixture whose
#' thresholds crossed at the last trial the restart's first gradient
#' was NaN and the fit died with "NA/NaN gradient evaluation" (7 of 20
#' seeds).
#'
#' PORT also stops on a FINITE trial it rejected: on that mixture, 10
#' of 100 runs (seeds 1 to 20, starts a few ulps apart) returned a
#' `par` whose objective was 1 to 9 ulps above the reported one.
#' The ubuntu runners met it on seed 12, where
#' `fn(par)` was 374.16747089090501 against an `objective` of
#' 374.16747089090489. So the best finite point replaces `par` whenever
#' `par` is the last trial and that trial's value is not the reported
#' objective; a run that ended on the point it reports is returned as
#' it was.
#'
#' @noRd
nlminb_best_par <- function(res, fnw) {
  last <- fnw$last()
  best <- fnw$best()
  if (is.null(last$par) || is.null(best$par) ||
        identical(last$val, as.numeric(res$objective)) ||
        !identical(unname(as.numeric(res$par)),
                   unname(as.numeric(last$par)))) {
    return(res)
  }
  res$par <- stats::setNames(as.numeric(best$par), names(res$par))
  res$objective <- best$val
  res$rejected_last <- TRUE
  res
}

#' The control list `optimizer = "optim"` hands to L-BFGS-B: every name
#' L-BFGS-B reads, `iter.max` (the default `optCtrl`'s nlminb name) as
#' `maxit` when `maxit` is not given, and `eval.max` read by nobody.
#' Any other name is refused by name. Through 0.86.0
#' every name but five was dropped in silence, so `method = "BFGS"` and
#' `reltol = 1e-14` gave the default L-BFGS-B fit bit for bit, with no
#' word.
#'
#' @noRd
optim_lbfgsb_ctrl <- function(control) {
  reads <- optim_lbfgsb_reads
  nm <- names(control) %||% character(0)
  bad <- setdiff(nm, optim_lbfgsb_names())
  if (length(bad)) {
    frm_stop("optimizer = \"optim\" runs optim()'s L-BFGS-B, which does ",
             "not read optCtrl ", paste0("`", bad, "`", collapse = ", "),
             ". It reads ", paste0("`", reads, "`", collapse = ", "),
             ". For another optim() method, pass a function as ",
             "`optimizer` (see ?frmtmb_control)", call. = FALSE)
  }
  ctl <- control[intersect(nm, reads)]
  ctl$maxit <- ctl$maxit %||% control[["iter.max"]] %||% 1000
  ctl
}

#' The names L-BFGS-B reads, and every name optim_lbfgsb_ctrl() accepts
#' (those plus nlminb's `iter.max` and `eval.max`). allFit() filters a
#' fit's optCtrl by optim_lbfgsb_names(), so the list it keeps and the
#' list the refusal reads cannot drift apart.
#'
#' @noRd
optim_lbfgsb_reads <- c("maxit", "factr", "pgtol", "trace", "REPORT", "lmm",
                        "parscale", "fnscale", "ndeps")
optim_lbfgsb_names <- function() c(optim_lbfgsb_reads, "iter.max", "eval.max")

#' One optimizer invocation, normalized to nlminb's result shape.
#' par_units (autoscale) carries per-parameter magnitudes into nlminb's
#' scaling hook; the custom-optimizer contract is unchanged.
#'
#' @noRd
run_optimizer <- function(optimizer, par, fn, gr, lower, upper, control,
                          par_units = NULL, tally = NULL) {
  if (is.function(optimizer)) {
    res <- optimizer(par, fn, gr, lower, upper, control)
    need <- c("par", "objective", "convergence")
    if (!all(need %in% names(res))) {
      frm_stop("A custom optimizer must return par, objective, and ",
               "convergence", call. = FALSE)
    }
    res$message <- res$message %||% ""
    return(res)
  }
  switch(optimizer,
    nlminb = {
      fnw <- nlminb_trial_fn(fn, tally)
      res <- stats::nlminb(par, fnw$fn, gr, control = control,
                           # PORT iterates in scale * par units
                           scale = if (is.null(par_units)) 1 else
                             1 / par_units,
                           lower = lower, upper = upper)
      res <- nlminb_best_par(res, fnw)
      # the objective's state (its last point, and with random effects
      # their inner modes, which parList() reads) is the rejected trial's
      if (isTRUE(res$rejected_last)) fn(res$par)
      res$nonfinite_trials <- fnw$count()
      res
    },
    optim = {
      ctl <- optim_lbfgsb_ctrl(control)
      r <- stats::optim(par, fn, gr, method = "L-BFGS-B",
                        lower = lower, upper = upper, control = ctl)
      list(par = r$par, objective = r$value,
           convergence = r$convergence, message = r$message %||% "")
    },
    frm_stop("Unknown optimizer '", optimizer,
             "' (use \"nlminb\", \"optim\", or a function)", call. = FALSE)
  )
}

#' A fit's final stop at a non-finite objective is not a converged fit,
#' whatever code the optimizer gave: nlminb returns 0 where a prior's
#' density is 0 (lognormal() on a slope boxed at lb = 0, or a caller's
#' start at the end of beta()'s support), with the objective Inf. The
#' code is set to 1, so the fit warns as for any other stop the
#' optimizer did not certify.
#' It reads the final stop only, in fit_assembled(): a nested-quadrature
#' stage ends at -Inf on its trust box and the rounds after it recover,
#' and marking the stage gave that fit a non-convergence it did not
#' have.
#'
#' @noRd
nonfinite_not_converged <- function(res) {
  if (isTRUE(res$convergence == 0) && !isTRUE(is.finite(res$objective))) {
    res$convergence <- 1L
    res$message <- paste0("the objective is ", format(res$objective),
                          " at the reported optimum, not finite")
  }
  res
}

#' A parameter list flattened into the outer vector the optimizer
#' iterates on: the components of names(obj$par), in that order, with
#' the dpars that se() maps to constants removed. Same loop
#' autoscale_units() walks, and the inverse of the one that fills
#' `estimates` from opt$par.
#'
#' @noRd
outer_from_template <- function(tpl, obj, frame) {
  pn <- names(obj$par)
  out <- numeric(0)
  for (cp in unique(pn)) {
    v <- tpl[[cp]]
    if (is.null(v)) return(NULL)
    if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
      v <- v[-frame[["betad_fixed_idx"]]]
    }
    out <- c(out, unname(v))
  }
  if (length(out) != length(pn)) return(NULL)
  stats::setNames(out, pn)
}

#' Starting points to try when the optimizer could not get through at
#' all. Both only ever run after a failure, so a healthy fit pays
#' nothing.
#'
#' The start itself can be unusable. The autoscale pre-fit hands back a
#' warm start, and when the standardized fit ran a correlated block to a
#' perfect correlation the mapped-back template has an infinite
#' objective and a NaN gradient - nlminb dies before its first step,
#' while the cold start make_start() would have built fits the same
#' model. So offer the cold start whenever the fit did not begin there.
#'
#' Or the path from a usable start crosses a hole. Under profile = TRUE
#' beta moves into the inner problem, and the outer objective left
#' behind can be undefined where the optimizer must pass (a Gamma shape
#' intercept on its way to exp(34) does it). The plain Laplace objective
#' over the same model - the one every other mode optimizes - has no
#' such barrier, so its optimum is a starting point on the far side of
#' the hole. Same recipe quad_fit() uses to calibrate the Gauss-Kronrod
#' tape at the Laplace optimum.
#'
#' @noRd
fit_recovery_starts <- function(obj, nll, template, random, map, frame,
                                start, control, bounds, par_units,
                                prior_entries = NULL) {
  out <- list()
  differs <- function(p) {
    !is.null(p) && length(p) == length(obj$par) && all(is.finite(p)) &&
      !isTRUE(all.equal(unname(as.numeric(p)), unname(as.numeric(obj$par))))
  }
  cold <- outer_from_template(make_start(frame, start, prior_entries),
                              obj, frame)
  if (differs(cold)) out[["the cold starting values"]] <- cold
  # A prior's location places every coefficient of a nonlinear
  # parameter, its slopes too, and a slope at a class-wide location can
  # put the predictor outside the family's domain: fit2's normal(2, 2)
  # on `a ~ Age` made mu = 2 + 2 Age, negative on Gamma("identity")
  # (brms's test brmsfit-methods:955). The intercepts
  # keep their placed values and the slopes start at zero. Only ever
  # tried after a failure, so no fit that converged moves.
  placed <- prior_nl_starts(frame, prior_entries)
  if (length(placed) && is.null(start[["beta"]])) {
    nms <- par_template_names(frame[["par_template"]][["beta"]], "beta")
    slope <- vapply(placed, function(p) {
      !grepl("(Intercept)", nms[p$idx], fixed = TRUE)
    }, NA)
    if (any(slope)) {
      tpl2 <- make_start(frame, start, prior_entries)
      for (p in placed[slope]) tpl2[["beta"]][p$idx] <- 0
      flat <- outer_from_template(tpl2, obj, frame)
      if (differs(flat) && is.finite(tryCatch(obj$fn(flat),
                                              error = function(e) NA))) {
        out[["the placed intercepts with the nonlinear slopes at zero"]] <-
          flat
      }
    }
  }
  if (isTRUE(control$profile)) {
    plain <- tryCatch({
      o <- gp_tape_scope(frame, RTMB::MakeADFun(
        nll, gp_tape_order(frame, template), random = random, map = map,
        silent = TRUE,
        inner.control = predictor_inner_control(predictor_units(frame))))
      # bounds and units are resolved for the profiled parameterization,
      # which has no beta in it; this fit only supplies a starting point
      # and the real optimization below applies both
      op <- optimize_obj(o, control)
      outer_from_template(o$env$parList(op$par), obj, frame)
    }, error = function(e) NULL)
    if (differs(plain)) out[["the Laplace optimum"]] <- plain
  }
  # a start outside the model's bounds is rejected by the optimizer
  lapply(out, function(p) pmin(pmax(p, bounds$lower), bounds$upper))
}

#' The single entry point to the optimizer for every fit mode: it runs
#' the objective to an optimum, restarts from there while the gradient
#' stays above `grad_tol`, and keeps the better result. Bounds and autoscale
#' units are applied here, so no caller has to repeat them.
#'
#' The result's `nonfinite_trials` is the total over EVERY optimizer run
#' here, not the count of the run that was kept: a restart that replaces
#' `opt` maps few or no trials, so its own count would erase the ones
#' that got the fit there. `tally` lets a caller that retries a failed
#' call (fit_assembled()'s recovery starts) keep counting across calls.
#'
#' A restart is a second chance, not a requirement: when it raises, or
#' ends worse than the run it started from, the run before it is kept
#' and the objective's state is put back at that run's optimum
#' (`obj_settle()`). A restart that raised used to take the whole fit
#' with it although the first run had a finite optimum (fuzz seed
#' 20379118).
#'
#' Where the objective carries a basis (opt_basis()), the optimizer
#' steps in its coordinates, and the result is mapped back: `par` is in
#' the natural coordinates either way.
#'
#' @noRd
optimize_obj <- function(obj, control,
                         bounds = list(lower = -Inf, upper = Inf),
                         par_units = NULL, verbose = 0L,
                         start_par = obj$par, tally = NULL) {
  optimizer <- control$optimizer %||% "nlminb"
  # A model with no free outer parameters - every dpar pinned by a
  # constant and every design zero-column, e.g. y | trials(n) ~ 0 - is
  # already at its optimum. nlminb's PORT front end rejects the empty
  # start vector with "'d' must be a nonempty numeric (double) vector",
  # which names nothing the user wrote, so evaluate the template
  # instead and report a converged degenerate fit. [glmmTMB#1325, #1317]
  if (!length(obj$par)) {
    if (verbose) vb_say("no free parameters; evaluating the template")
    return(list(par = obj$par, objective = as.numeric(obj$fn(obj$par)),
                convergence = 0L,
                message = "no free parameters (degenerate model)"))
  }
  if (is.null(tally)) {
    tally <- new.env(parent = emptyenv())
    tally$n <- 0L
  }
  # the evaluations the optimizer asks for, counted rather than timed:
  # se_check_at_fit() weighs the fit-time Hessian against them, and a
  # count gives the same answer on an idle machine and a loaded one
  tally$evals <- tally$evals %||% 0L
  fn_c <- function(x) {
    tally$evals <- tally$evals + 1L
    obj$fn(x)
  }
  gr_c <- function(x) {
    tally$evals <- tally$evals + 1L
    obj$gr(x)
  }
  cs <- opt_coords(obj, optimizer, bounds, par_units)
  if (verbose && !is.null(cs$basis)) {
    vb_say("the optimizer steps in the coordinates of the fixed design, ",
           "which is ill-conditioned; its trace shows those coordinates")
  }
  fn_q <- if (is.null(cs$basis)) fn_c else function(q) fn_c(cs$to_p(q))
  gr_q <- if (is.null(cs$basis)) gr_c else {
    function(q) cs$grad(gr_c(cs$to_p(q)))
  }
  # nlminb's path moves with the objective's scale: from one start,
  # cum_sratio at weights 1/1000 ended 0.226 per unit of weight below its
  # end at weights 1, and the objective divided by 1/1000 retraced the
  # weights-1 run, 68 iterations to 3.4e-7.
  # Only below weights 1 (opt_fn_scale())
  fs <- opt_fn_scale(obj, optimizer)
  fn_s <- if (fs == 1) fn_q else function(q) fn_q(q) / fs
  gr_s <- if (fs == 1) gr_q else function(q) gr_q(q) / fs
  run <- function(par) {
    q <- cs$to_q(par)
    res <- run_optimizer(optimizer, q, fn_s, gr_s, cs$lower, cs$upper,
                         control$optCtrl, cs$units, tally)
    res$par <- cs$to_p(res$par)
    if (fs != 1) res$objective <- res$objective * fs
    res
  }
  held <- open_end_hold(bounds, length(start_par), optimizer)
  run_box <- run
  run <- function(par) withCallingHandlers(run_box(par),
                                           warning = held$catch)
  if (verbose) t0 <- vb_now()
  # a box run that fails beside a box end where the prior's density is 0
  # or infinite goes to open_end_rescue() before the error is raised
  opt <- tryCatch(run(start_par),
                  error = function(e) open_end_failed(start_par, e, bounds,
                                                      optimizer))
  if (verbose) vb_stage("optimize", t0, vb_opt_detail(opt))
  for (i in seq_len(control$restarts)) {
    if (!is.null(opt$rescue_error)) break
    g <- max(abs(cs$grad(obj$gr(opt$par)) * (cs$units %||% 1))) / fs
    if (is.finite(g) && g < control$grad_tol) break
    if (verbose) t0 <- vb_now()
    saved <- obj_state_save(obj)
    opt2 <- tryCatch(run(opt$par), error = function(e) e)
    if (verbose) {
      vb_stage(paste0("restart ", i), t0,
               if (inherits(opt2, "error")) {
                 paste0("failed (", conditionMessage(opt2),
                        "); kept the run before it")
               } else {
                 paste0(vb_opt_detail(opt2), ", from max|grad| ",
                        format(g, digits = 3))
               })
    }
    kept <- if (!inherits(opt2, "error")) {
      restart_result(opt, opt2, control, par_units,
                     any_move = !is.null(cs$basis))
    }
    if (!is.null(kept)) {
      opt <- kept
      next
    }
    obj_settle(obj, opt, opt, saved)
    if (inherits(opt2, "error")) break
  }
  if (!is.null(cs$basis) && !isTRUE(opt$convergence == 0) &&
        grepl("false convergence", opt$message %||% "", fixed = TRUE)) {
    opt <- withCallingHandlers(
      natural_finish(obj, opt, optimizer, fn_c, gr_c, bounds, control,
                     par_units, tally, verbose),
      warning = held$catch)
  }
  # a stop on a box end where the prior's density is 0 or infinite is
  # refitted where that end is out of reach (open_end_rescue())
  opt <- withCallingHandlers(
    open_end_rescue(obj, opt, optimizer, fn_c, gr_c, cs, bounds, control,
                    tally, verbose),
    error = function(e) held$release(NULL))
  held$release(opt)
  opt$open_refit <- NULL
  # only the nlminb path maps trials; optim and a custom optimizer have
  # no count to report, and NULL says so where 0 would claim a measurement
  if (identical(optimizer, "nlminb")) opt$nonfinite_trials <- tally$n
  opt$evals <- tally$evals
  opt
}

#' The scale optimize_obj() and newton_polish() divide the objective by:
#' the frame's mean case weight (`frame_weight_scale()`), which frm()
#' puts on the objective, where it is below 1. 1 for a custom optimizer,
#' which gets the objective as it is, and for an objective that carries
#' none.
#'
#' The PORT routines behind nlminb() test convergence relative to the
#' objective, but their path depends on its scale as well: from one
#' start the same cum_sratio mixture took 46 iterations at weights 1,
#' 74 at weights 1/1000 and 72 at weights 10, and from another start the
#' run at 1/1000 ended at another maximum.
#' Above 1 the objective is left as it is, because the convergence check
#' reads it as it is: a run per unit of weight is only as accurate as the
#' fit at weights 1, and at a mean weight of 1.6e4 such runs stopped 0.02
#' to 0.7 short of 0.84.0 and warned.
#' Below 1 that run is the more accurate one.
#'
#' @noRd
opt_fn_scale <- function(obj, optimizer) {
  s <- if (is.environment(obj$env)) obj$env$.frmtmb_fn_scale
  if (user_optimizer(optimizer) || !is.numeric(s) || length(s) != 1L ||
        !is.finite(s) || s <= 0) {
    return(1)
  }
  min(s, 1)
}

#' The mean case weight of a frame, averaged over its responses (1 for a
#' response without weights): the unit of the objective that constant
#' weights leave the model unchanged in. Only positive weights count: a
#' weight of 0 takes its row out of the likelihood, and a fit with such
#' rows is the fit without them, which must step as that fit does
#' (test-mi-rows-read.R, "a reader's weight of 0 does not read", parted
#' by 1.2e-5 relative when the zeros entered the mean).
#'
#' @noRd
frame_weight_scale <- function(frame) {
  w <- vapply(names(frame[["y"]]), function(r) {
    v <- as.numeric(frame[["aterm_values"]][[r]][["weights"]])
    v <- v[is.finite(v) & v > 0]
    if (!length(v)) 1 else mean(v)
  }, 0)
  m <- if (length(w)) mean(w) else 1
  if (is.finite(m) && m > 0) m else 1
}

#' Coordinates for the optimizer in which each ill-conditioned fixed
#' design has orthogonal columns: the basis `M` of reparam_basis(), with
#' the outer parameters `p = M q`. NULL when no design gets a block.
#'
#' A covariate far from zero against its spread, `x + 1e6` with sd 1,
#' leaves its column and the intercept's nearly collinear. Along the
#' direction that moves both, the gradient is that of the log-likelihood
#' per unit of the intercept, about 1e-12 of its curvature per unit of
#' the slope, so nlminb's relative test passes at the start: poisson
#' `y ~ (x + 1e6) + (1 | g)` stopped at code 0 after 2 to 4 iterations
#' with the slope near 0, 20 to 47 log-likelihood units below the same
#' model on `x`, on 5 of 5 data seeds, 4 of them with no warning; Gamma
#' did the same, bernoulli stopped 0.4 to 3.7 short from an offset of
#' 1e5, and gaussian without a group term 50 short on 1 of 5.
#' In these coordinates a unit step moves the
#' predictor by about one unit per row whatever the offset, as on `x`.
#' They are the ones the standard errors and newton_polish() take for
#' such a design, by the same rule (design_whitener()), so a design that
#' is not ill-conditioned keeps its natural coordinates and its fit bit
#' for bit.
#'
#' `units` are the optimizer's units in the new coordinates: the
#' response's unit (predictor_units()) for a coordinate of a design's
#' block, since a unit step there moves the predictor by about one, and
#' `par_units` for every other parameter.
#'
#' Only where the optimizer and the steps are frmtmb's: a caller's
#' optimizer function keeps the coordinates it was handed, and a fit
#' with more than `se_reparam_np` outer parameters is not looked at.
#' `options(frmtmb.opt_basis = FALSE)` keeps the natural coordinates
#' everywhere, so that the tests can still reach the Newton steps
#' newton_polish() takes from a stop short of the maximum.
#'
#' @noRd
opt_basis <- function(frame, obj, optimizer = "nlminb", est = NULL,
                      min_kappa = opt_basis_kappa) {
  pn <- names(obj$par)
  np <- length(pn)
  if (np < 2L || np > se_reparam_np || user_optimizer(optimizer) ||
        isFALSE(getOption("frmtmb.opt_basis", TRUE))) {
    return(NULL)
  }
  # a covariance block's centered coordinates are the standard errors'
  # (autoscale_re_basis()); the optimizer keeps its natural ones there
  M <- tryCatch(reparam_basis(frame, pn, est = est, min_kappa = min_kappa,
                              mo = TRUE, recov = FALSE),
                error = keep_missing(NULL))
  if (is.null(M) || !all(dim(M) == np)) return(NULL)
  pos <- attr(M, "pos")
  Mi <- attr(M, "inv")
  if (is.null(Mi) || !all(dim(Mi) == np) || !all(is.finite(Mi))) {
    return(NULL)
  }
  # the response's unit of each coordinate in a design's block
  ru <- rep(NA_real_, np)
  pu <- tryCatch(predictor_units(frame), error = keep_missing(numeric(0)))
  for (key in names(frame[["linpreds"]])) {
    lp <- frame[["linpreds"]][[key]]
    ix <- tryCatch(outer_index_of(lp, pn, frame), error = keep_missing(NULL))
    ix <- intersect(ix, pos)
    if (length(ix)) ru[ix] <- if (key %in% names(pu)) pu[[key]] else 1
  }
  ru[pos[is.na(ru[pos])]] <- 1
  blocks <- lapply(attr(M, "blocks"), function(b) {
    b$M <- unname(M[b$pos, b$pos, drop = FALSE])
    b$Mi <- unname(Mi[b$pos, b$pos, drop = FALSE])
    b$center <- if (identical(b$kind, "design")) {
      tryCatch(opt_center(frame, b$key, b$pos, pn),
               error = keep_missing(NULL))
    }
    b
  })
  list(M = matrix(as.numeric(M), np, np),
       Mi = matrix(as.numeric(Mi), np, np), pos = pos, unit = ru,
       blocks = blocks,
       nl = any(vapply(blocks, function(b) identical(b$kind, "nl"), NA)))
}

#' The condition number of a fixed design from which the optimizer
#' steps in that design's coordinates (opt_basis()). The standard errors
#' take theirs from 1e4 (se_reparam_kappa); the optimizer engages
#' earlier, since just below 1e4 a shifted column still left a fit short
#' with no warning: bernoulli `y ~ (x + 5250) + (1 | g)` 0.10 standard
#' errors off, Gamma at `x + 4500` 0.042.
#'
#' @noRd
opt_basis_kappa <- 1e3

#' Is `optimizer` a caller's own function? frmtmb's built-in wrappers
#' (allfit_optimizers(), marked `frmtmb_builtin`) are frmtmb's steps and
#' take its coordinates like nlminb.
#'
#' @noRd
user_optimizer <- function(optimizer) {
  is.function(optimizer) && !isTRUE(attr(optimizer, "frmtmb_builtin"))
}

#' The centering map of a design block, for a call whose bounds reach
#' it (opt_coords()): its intercept's position `icpt` and the means `m`
#' of its other columns, aligned with `pos`, so that `q` keeps every
#' coefficient but the intercept, which is centered: `p_icpt = q_icpt -
#' sum(m q)`. A box on a coefficient then stays a box. `kappa` is the
#' centered design's condition number (lp_design_kappa()), `cols` the
#' columns that lie far from zero against their spread, for a warning.
#' NULL for a design without an intercept.
#'
#' @noRd
opt_center <- function(frame, key, pos, pn) {
  lp <- frame[["linpreds"]][[key]]
  X <- as.matrix(lp[["X"]])
  full <- outer_index_of(lp, pn, frame)
  j <- match(pos, full)
  if (anyNA(j)) return(NULL)
  X <- X[, j, drop = FALSE]
  ic <- match("(Intercept)", colnames(X))
  if (is.na(ic)) return(NULL)
  m <- colMeans(X)
  m[ic] <- 0
  Xc <- X - rep(m, each = nrow(X))
  sdv <- apply(X, 2L, stats::sd)
  far <- which(abs(m) > opt_center_far * sdv & seq_along(m) != ic)
  list(icpt = ic, m = unname(m),
       kappa = lp_design_kappa(list(X = Xc)),
       cols = colnames(X)[if (length(far)) far else setdiff(seq_along(m), ic)],
       key = key)
}

#' A column whose mean is this many standard deviations from zero is
#' named in the warning of opt_coords_note().
#'
#' @noRd
opt_center_far <- 100

#' The coordinates one optimize_obj() call iterates in: the basis the
#' objective carries (`obj$env$.frmtmb_opt_basis`, set by
#' fit_assembled() from opt_basis()), or the natural ones.
#'
#' Block by block. A block no bound reaches takes the design's
#' coordinates. A bound on a coefficient of a block would be a general
#' linear constraint there, which the optimizer's box cannot hold, so a
#' design block with an intercept that no bound holds takes the centering
#' map instead (opt_center()): every coefficient but the intercept stays
#' natural, and its box stays a box. Through 0.79.1 and on the first
#' build of this change, any `lb` or `ub` on class `b` sent such a fit
#' back to natural coordinates in silence: `normal(0, 10)` with `lb = -5`
#' on poisson `y ~ (x + 1e6) + (1 | g)` stopped 6.3 to 9.4 standard
#' errors off, 4 of 5 data seeds with no warning, and `lb = 0.45`
#' stopped with "NA/NaN gradient evaluation".
#' A block that keeps its natural coordinates (a bound on its
#' intercept, no intercept, or a centered design still ill-conditioned)
#' is noted on the objective (`.frmtmb_basis_note`), and the fit warns
#' (opt_coords_warn()). An nl body's block is not noted: its Jacobian
#' says nothing about a column far from zero.
#'
#' A caller's optimizer function keeps the coordinates it is handed.
#'
#' Returns `to_q` and `to_p` (the maps between the coordinates), `grad`
#' (a natural gradient taken to the new coordinates), the box and the
#' units in the new coordinates, and `basis` (NULL for the natural
#' coordinates, where every map is the identity).
#'
#' @noRd
opt_coords <- function(obj, optimizer, bounds, par_units) {
  np <- length(obj$par)
  natural <- list(basis = NULL, to_q = identity, to_p = identity,
                  grad = identity, lower = bounds$lower,
                  upper = bounds$upper, units = par_units)
  B <- if (is.environment(obj$env)) obj$env$.frmtmb_opt_basis
  if (is.null(B) || user_optimizer(optimizer) || nrow(B$M) != np) {
    return(natural)
  }
  lower <- rep_len(bounds$lower %||% -Inf, np)
  upper <- rep_len(bounds$upper %||% Inf, np)
  boxed <- is.finite(lower) | is.finite(upper)
  units <- rep_len(par_units %||% 1, np)
  M <- diag(1, np)
  Mi <- diag(1, np)
  any_blk <- FALSE
  for (b in B$blocks) {
    p <- b$pos
    if (!any(boxed[p])) {
      M[p, p] <- b$M
      Mi[p, p] <- b$Mi
      units[p] <- B$unit[p]
      any_blk <- TRUE
      next
    }
    ce <- b$center
    why <- if (identical(b$kind, "nl")) NA_character_ else
      if (is.null(ce)) "no intercept" else
        if (boxed[p[ce$icpt]]) "intercept" else
          if (!(ce$kappa < opt_basis_kappa)) "centered"
    if (!is.null(ce) && !boxed[p[ce$icpt]]) {
      i0 <- p[ce$icpt]
      M[i0, p] <- -ce$m
      M[i0, i0] <- 1
      Mi[i0, p] <- ce$m
      Mi[i0, i0] <- 1
      any_blk <- TRUE
    }
    if (length(why) && !is.na(why) && is.environment(obj$env)) {
      note <- obj$env$.frmtmb_basis_note %||% list()
      note[[b$key]] <- list(why = why, cols = ce$cols)
      obj$env$.frmtmb_basis_note <- note
    }
  }
  if (!any_blk) return(natural)
  pn <- names(obj$par)
  B2 <- list(M = M, Mi = Mi)
  list(basis = B2,
       to_q = function(p) drop(Mi %*% as.numeric(p)),
       to_p = function(q) stats::setNames(drop(M %*% as.numeric(q)), pn),
       grad = function(g) drop(crossprod(M, as.numeric(g))),
       lower = ifelse(boxed, lower, -Inf), upper = ifelse(boxed, upper, Inf),
       units = if (all(units == 1)) NULL else units)
}

#' The warning of a fit whose bounds kept a design block of an
#' ill-conditioned fixed design in its natural coordinates
#' (opt_coords()), where the optimizer can stop short of the maximum and
#' say nothing. Class `frmtmb_ill_design`. Once per fit.
#'
#' @noRd
opt_coords_warn <- function(obj) {
  note <- if (is.environment(obj$env)) obj$env$.frmtmb_basis_note
  if (!length(note)) return(invisible(NULL))
  for (key in names(note)) {
    n <- note[[key]]
    cols <- paste(n$cols %||% character(0), collapse = ", ")
    frm_warning(
      "The fixed design of '", key, "' is ill-conditioned",
      if (nzchar(cols)) paste0(" (", cols, ")"), ", and ",
      switch(n$why,
        intercept = "a bound on its intercept",
        "no intercept" = paste0("a bound on one of its coefficients, ",
                                "with no intercept to center on,"),
        centered = paste0("a bound on one of its coefficients, with ",
                          "columns that centering does not condition,")),
      " keeps the optimizer in the natural coordinates, where it can ",
      "stop short of the maximum without converging there. Center the ",
      "columns before the fit, or remove the bound",
      call. = FALSE, class = "frmtmb_ill_design")
  }
  invisible(NULL)
}

#' One run in the natural coordinates from where a run in the design's
#' coordinates (opt_coords()) stopped at "false convergence (8)", kept
#' when it reports convergence and ends no higher; otherwise `opt`
#' stands, with the objective's state put back at it. Only that stop:
#' after an iteration limit the natural run converged where the limit
#' had left the fit 0.14 short, and the limit's warning was gone on 8 of
#' 200 fits with `iter.max` of 1 to 4.
#'
#' In the design's coordinates the objective carries the rounding of
#' the natural intercept, and nlminb's relative tests, which compare a
#' step with the size of the coordinates, can find no step at the
#' maximum: a gaussian raw polynomial of degree 8 on `[1, 2]` stopped there
#' at "false convergence (8)" and warned, where the natural run of 0.79.1
#' reported convergence (test-curve-illcond.R). From that point the
#' natural coordinates' tests can pass. nlminb takes a step only where
#' the objective falls, so the run ends no higher than it starts.
#'
#' @noRd
natural_finish <- function(obj, opt, optimizer, fn, gr, bounds, control,
                           par_units, tally, verbose = 0L) {
  saved <- obj_state_save(obj)
  o <- tryCatch(run_optimizer(optimizer, opt$par, fn, gr, bounds$lower,
                              bounds$upper, control$optCtrl, par_units,
                              tally),
                error = keep_missing(NULL))
  keep <- !is.null(o) && isTRUE(o$convergence == 0) &&
    all(is.finite(o$par)) && isTRUE(o$objective <= opt$objective)
  if (verbose) {
    vb_say("the run in the design's coordinates stopped at code ",
           opt$convergence, "; a run in natural coordinates from there ",
           if (keep) "converged and is kept" else "did not, and is dropped")
  }
  if (!keep) {
    obj_settle(obj, opt, opt, saved)
    return(opt)
  }
  o$par <- stats::setNames(as.numeric(o$par), names(opt$par))
  o$natural_finish <- list(convergence = opt$convergence,
                           message = opt$message)
  o
}

#' A second descent for a model with a nonlinear body, in coordinates
#' that also whiten the body's Jacobian at the first descent's stop
#' (opt_basis() with `est`, reparam_nl_jacobian()), kept when it ends
#' lower; otherwise `opt` stands, with the objective's state and basis
#' put back.
#'
#' A body has no design before the fit, so the first descent's basis
#' covers only the plain designs. On a body linear in a column far from
#' zero the Jacobian is that design: `b0 + b1 * w` with `w = x + 1e6`
#' and `b0 ~ 1 + (1 | g)` stopped 7.6 and 9.9 standard errors off, 24
#' and 37 log-likelihood units short, the first with no warning.
#' A Jacobian that is not ill-conditioned at the
#' stop gets no block, and the fit is left bit for bit.
#'
#' @noRd
nl_basis_descent <- function(obj, opt, frame, control, bounds, par_units,
                             tally, verbose = 0L) {
  bodies <- vapply(frame[["linpreds"]] %||% list(),
                   function(lp) !is.null(lp[["nl_body"]]), NA)
  if (!any(bodies) || !all(is.finite(opt$par)) ||
        !is.finite(opt$objective)) {
    return(opt)
  }
  est <- tryCatch(obj$env$parList(opt$par), error = keep_missing(NULL))
  if (is.null(est)) return(opt)
  for (nm in intersect(names(frame[["par_template"]]), names(est))) {
    if (length(est[[nm]]) == length(frame[["par_template"]][[nm]])) {
      names(est[[nm]]) <- names(frame[["par_template"]][[nm]])
    }
  }
  ob <- opt_basis(frame, obj, control$optimizer, est = est)
  if (is.null(ob) || !isTRUE(ob$nl)) return(opt)
  old <- obj$env$.frmtmb_opt_basis
  saved <- obj_state_save(obj)
  obj$env$.frmtmb_opt_basis <- ob
  # a body's own solver warns at trial points (deSolve's "Excessive
  # precision requested" in frmtmb.ode's test-ode-events.R and
  # test-ode-nlf.R, 8 warnings on the first build of this step); the
  # fit's checks speak to the point it keeps, so they are muffled here
  o <- tryCatch(withCallingHandlers(
    optimize_obj(obj, control, bounds, par_units, start_par = opt$par,
                 tally = tally),
    warning = function(w) invokeRestart("muffleWarning")),
    error = keep_missing(NULL))
  better <- !is.null(o) && all(is.finite(o$par)) &&
    is.finite(o$objective) &&
    o$objective < opt$objective - 1e-10 * max(1, abs(opt$objective))
  if (verbose) {
    vb_say("a second descent in the coordinates of the nonlinear body's ",
           "Jacobian ", if (better) {
             paste0("gained ", format(opt$objective - o$objective,
                                      digits = 3))
           } else "gained nothing and is dropped")
  }
  if (better) return(o)
  obj$env$.frmtmb_opt_basis <- old
  obj_settle(obj, opt, opt, saved)
  opt
}

#' What a restart's result `opt2` leaves of the run `opt` it started
#' from: `opt2`, `opt2` relabeled with `opt`'s convergence code and
#' message, or `NULL` (keep `opt`).
#'
#' A restart that ends higher is dropped, and one that ends no higher is
#' kept. It is relabeled only where all of these hold: the run converged
#' and the restart did not; the restart lowered the objective by no more
#' than the optimizer's relative function tolerance
#' (restart_rel_tol()); and it moved no coordinate by more than the
#' optimizer's relative step tolerance (`x.tol`, 1.5e-8 by default) of
#' that coordinate's size or its natural unit (`par_units`). Such a
#' restart ended where the converged run ended, so the run's code
#' describes the point; its own stop, usually "false convergence (8)",
#' says only that it could not move. The relabeled result carries the
#' run's code, message, iterations and evaluations, so it describes the
#' run, with the restart's point (within the two tolerances of the
#' run's). The restart's own code, message, iterations and evaluations
#' are kept in `opt2$restart`, which diagnose() shows. A restart that moved
#' or gained more keeps its own code: it is a different stop, and the
#' run's code says nothing about it.
#'
#' On a group sd 1000 times the residual sd (20 groups of 5)
#' the first run stopped at lme4's maximum
#' at relative convergence, its gradient in natural units (0.0021) was
#' above `grad_tol`, and the restart stopped in one iteration at "false
#' convergence (8)" at the same objective and the same point, and warned:
#' 2 of 20 fits on 0.70.0, and a different 1 of 20 with the
#' least-squares start. Every relabel on the
#' suites and the measured batteries moved by exactly 0. Keeping the
#' run's point instead of the restart's (the first version of this rule)
#' left test-bcm-simple.R's SIMPLE_1 with a gradient of 0.0025 under
#' OpenBLAS 0.3.26, above that test's bound.
#'
#' `any_move` drops the test on the move, for a run in the coordinates
#' of an ill-conditioned design (opt_basis()). There the objective
#' carries the rounding of the natural intercept, `x + 1e6` times the
#' slope: about 1e-9 on a poisson fit of 150 rows, against a curvature
#' near 300 per unit of the coordinates, so the restart's steps wander
#' over about 3e-6 where the objective is flat to rounding. On `y ~ (x +
#' 1e6)` (one data seed) the run stopped at code 0 at
#' the maximum, and its restart moved 5e-6, gained nothing and stopped at
#' "false convergence (8)". The gain alone says
#' whether a restart found anything.
#'
#' @noRd
restart_result <- function(opt, opt2, control = list(), par_units = NULL,
                           any_move = FALSE) {
  if (!isTRUE(opt2$objective <= opt$objective)) return(NULL)
  if (!isTRUE(opt$convergence == 0) || isTRUE(opt2$convergence == 0)) {
    return(opt2)
  }
  ctl <- control$optCtrl %||% list()
  rt <- restart_rel_tol(control$optimizer %||% "nlminb", ctl)
  gained <- opt$objective - opt2$objective
  xt <- ctl[["x.tol"]]
  if (!(is.numeric(xt) && length(xt) == 1L && is.finite(xt))) xt <- 1.5e-8
  p1 <- as.numeric(opt$par)
  p2 <- as.numeric(opt2$par)
  u <- if (length(par_units) == length(p1)) par_units else rep(1, length(p1))
  still <- length(p2) == length(p1) && all(is.finite(p2)) &&
    (any_move || all(abs(p2 - p1) <= xt * pmax(abs(p1), u)))
  if (gained <= rt * max(1, abs(opt$objective)) && still) {
    opt2$restart <- list(convergence = opt2$convergence,
                         message = opt2$message,
                         iterations = opt2$iterations,
                         evaluations = opt2$evaluations)
    opt2$convergence <- opt$convergence
    opt2$message <- opt$message
    opt2$iterations <- opt$iterations
    opt2$evaluations <- opt$evaluations
  }
  opt2
}

#' The relative function tolerance of the optimizer a fit ran, for
#' restart_result(): nlminb's `rel.tol` (1e-10 by default); for
#' `optimizer = "optim"`, L-BFGS-B's `factr` times machine epsilon (its
#' default 1e7 gives 2.2e-9; L-BFGS-B does not read `reltol`, which
#' optim_lbfgsb_ctrl() refuses); for an optimizer function, `rel.tol` or
#' `reltol` as given, and nlminb's default otherwise.
#'
#' @noRd
restart_rel_tol <- function(optimizer, ctl) {
  num <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (identical(optimizer, "optim")) {
    if (num(ctl[["factr"]])) return(ctl[["factr"]] * .Machine$double.eps)
    return(1e7 * .Machine$double.eps)
  }
  if (num(ctl[["rel.tol"]])) return(ctl[["rel.tol"]])
  if (!identical(optimizer, "nlminb") && num(ctl[["reltol"]])) {
    return(ctl[["reltol"]])
  }
  1e-10
}

#' Where a linear predictor's coefficients sit in the outer parameter
#' vector the optimizer iterates on, one index per column of its design,
#' or NULL when they are not there at all (`beta` under
#' `profile = TRUE`, or a component whose length does not line up).
#'
#' Same bookkeeping outer_from_template() and autoscale_units() walk:
#' the components of `names(obj$par)` in order, with the `betad` entries
#' that se() maps to constants removed.
#'
#' @noRd
outer_index_of <- function(lp, par_names, frame) {
  cp <- lp[["par"]]
  off <- which(par_names == cp)
  if (!length(off)) return(NULL)
  keep <- seq_along(frame[["par_template"]][[cp]])
  if (identical(cp, "betad") && length(fx <- frame[["betad_fixed_idx"]])) {
    keep <- setdiff(keep, fx)
  }
  if (length(off) != length(keep)) return(NULL)
  pos <- match(lp[["idx"]], keep)
  if (anyNA(pos)) return(NULL)
  off[pos]
}

#' Coefficients that put a linear predictor at a constant `value`
#' everywhere, or NULL when the design cannot be solved.
#'
#' An intercept takes the value and the other columns take zero, which
#' is the exact answer and keeps such a design bit-for-bit where it
#' was. WITHOUT an intercept there is no single coefficient to carry
#' the value, and skipping the design entirely is what let
#' `alpha ~ 0 + grp` start on the stationary point and never leave it:
#' cell-means syntax spans the same columns as `alpha ~ grp` and lost
#' tens of log-likelihood units to it. The least-squares solution of
#' `X b = value` is the generalization: on `0 + grp` it sets every cell
#' to `value`, and on a design with an intercept it returns exactly the
#' intercept answer.
#'
#' A design whose column space cannot represent a constant gets the
#' closest predictor it can, which the caller checks before using.
#'
#' @noRd
predictor_at <- function(X, value) {
  # a sparse() design is a Matrix and not a base matrix, so the shape
  # is judged by dim(): an is.matrix() gate here silently dropped the
  # initializer of every sparse model
  if (!design_ok(X) || length(value) != 1L || !is.finite(value)) {
    return(NULL)
  }
  icpt <- match("(Intercept)", colnames(X))
  if (!is.na(icpt)) {
    b <- rep(0, ncol(X))
    b[icpt] <- value
    return(b)
  }
  Xd <- tryCatch(as.matrix(X), error = function(e) NULL)
  if (!is.matrix(Xd)) return(NULL)
  b <- tryCatch(base::qr.coef(base::qr(Xd), rep(value, nrow(Xd))),
                error = function(e) NULL)
  if (is.null(b) || length(b) != ncol(X)) return(NULL)
  # an aliased column gets NA from qr.coef; it contributes nothing
  b[is.na(b)] <- 0
  if (!all(is.finite(b))) return(NULL)
  as.numeric(b)
}

#' Is this a usable two-dimensional design? Base matrix or Matrix
#' alike, because `sparse()` predictors are the latter.
#'
#' @noRd
design_ok <- function(X) {
  d <- dim(X)
  !is.null(X) && length(d) == 2L && d[1L] > 0L && d[2L] > 0L
}

#' A linear predictor as a plain numeric vector, for a base matrix or a
#' Matrix. `as.vector()` alone does not flatten a Matrix product.
#'
#' @noRd
predictor_eta <- function(X, b) {
  tryCatch(as.numeric(as.matrix(X %*% b)), error = function(e) NULL)
}

#' Coefficients that move a linear predictor AWAY from zero by `value`
#' in root mean square, for a design whose columns cannot represent a
#' constant at all (`alpha ~ 0 + x` with a centred x is the case).
#'
#' There `predictor_at()` returns the least-squares fit of a constant,
#' which on such a design is the zero vector, so the escape would start
#' on the very point it is escaping. Moving along the design's largest
#' column instead gives a start that is genuinely elsewhere, scaled so
#' the predictor's spread is the size the family asked for.
#'
#' @noRd
predictor_away <- function(X, value) {
  if (!design_ok(X) || length(value) != 1L || !is.finite(value) ||
        value == 0) {
    return(NULL)
  }
  nrm <- tryCatch(as.numeric(sqrt(Matrix::colSums(X^2))),
                  error = function(e) NULL)
  if (is.null(nrm) || length(nrm) != ncol(X) ||
        !any(is.finite(nrm) & nrm > 0)) {
    return(NULL)
  }
  j <- which.max(ifelse(is.finite(nrm), nrm, -Inf))
  s <- nrm[j] / sqrt(nrow(X))
  if (!is.finite(s) || s <= 0) return(NULL)
  b <- rep(0, ncol(X))
  b[j] <- value / s
  if (!all(is.finite(b))) return(NULL)
  b
}

#' The starting points that a family's declared stationary points ask
#' for, given where the optimizer actually stopped.
#'
#' A `post$stationary` entry says the likelihood has a stationary point
#' at a known place, at every sample. The skew normal's alpha = 0 is the
#' case this exists for: the information is singular there, so the
#' gradient AND the curvature vanish and a converged fit is
#' indistinguishable from a maximum by any test of the optimum itself.
#' The only way to tell is to look from somewhere else.
#'
#' Empty unless the fit landed on a declared point, so a fit that did
#' not pays one comparison per declaration and nothing else.
#'
#' @noRd
stationary_escapes <- function(obj, opt, frame) {
  out <- list()
  n_on <- 0L
  par_names <- names(obj$par)
  for (lp in frame[["linpreds"]]) {
    if (!is.null(lp[["constant"]]) || !is.null(lp[["equate"]])) next
    resp <- frame[["spec"]]$responses[[lp[["resp"]]]]
    # `[[` on an ATOMIC declaration raises "subscript out of bounds",
    # so the shape of the whole field is checked before it is indexed:
    # post$stationary = "alpha" used to kill the fit outright
    st_all <- resp$family[["post"]][["stationary"]]
    if (!is.list(st_all)) next
    st <- st_all[[lp[["dpar"]]]]
    # a malformed declaration from a third-party family must not reach
    # the parameter vector: a character `from` would coerce the whole
    # start, and a non-finite `tol` would fire on every fit
    if (!is.list(st)) next
    from <- st[["from"]]
    at <- st[["at"]] %||% 0
    tol <- st[["tol"]] %||% 0.05
    if (!is.numeric(from)) next
    # A non-finite restart is dropped HERE rather than failing later
    # inside predictor_at(): `from = c(Inf, -2)` then yields one start
    # by decision and not by accident, which is what the Rd says.
    from <- from[is.finite(from)]
    if (!length(from) ||
          !is.numeric(at) || length(at) != 1L || !is.finite(at) ||
          !is.numeric(tol) || length(tol) != 1L || !is.finite(tol) ||
          tol <= 0) next
    idx <- outer_index_of(lp, par_names, frame)
    if (is.null(idx)) next
    X <- lp[["X"]]
    if (!design_ok(X) || ncol(X) != length(idx)) next
    # The stationary point is a property of the PREDICTOR, not of the
    # coefficients: `alpha ~ 0 + grp` sits on it with every cell at
    # zero and no coefficient named "(Intercept)" to read. Judging the
    # fitted predictor covers both spellings, and on an intercept-only
    # design it is the same comparison as before.
    eta <- predictor_eta(X, opt$par[idx])
    if (is.null(eta) || !all(is.finite(eta)) ||
          max(abs(eta - at)) >= tol) next
    # A start counts as an escape when it moves the predictor a fair
    # share of what the family asked for. The yardstick is the
    # requested move and NOT `tol`: a family that declares a wide
    # window would otherwise reject every start it asked for.
    moved <- function(b, v) {
      if (is.null(b)) return(FALSE)
      e <- predictor_eta(X, b)
      if (is.null(e) || !all(is.finite(e))) return(FALSE)
      max(abs(e - at)) >= 0.5 * abs(v - at)
    }
    n0 <- length(out)
    for (v in from) {
      b <- predictor_at(X, v)
      # a design that cannot represent a constant would "escape" to the
      # point it is already on, which is the one start that never
      # leaves; move along the design's own largest column instead
      if (!moved(b, v)) b <- predictor_away(X, v - at)
      if (!moved(b, v)) next
      p <- opt$par
      p[idx] <- b
      out[[length(out) + 1L]] <- p
    }
    if (length(out) > n0) n_on <- n_on + 1L
  }
  # how many predictors sit on their point, which bounds the passes of
  # escape_stationary()
  attr(out, "n_on") <- n_on
  out
}

#' Outer positions of the coefficients of every predictor whose dpar
#' declares a stationary point (stationary_escapes()): the coordinates an
#' escape restart moves off the point, and the ones that run toward the
#' family's limit when the likelihood has no finite maximum there.
#'
#' @noRd
stationary_coef_idx <- function(obj, frame) {
  out <- integer()
  par_names <- names(obj$par)
  for (lp in frame[["linpreds"]]) {
    if (!is.null(lp[["constant"]]) || !is.null(lp[["equate"]])) next
    resp <- frame[["spec"]]$responses[[lp[["resp"]]]]
    st_all <- resp$family[["post"]][["stationary"]]
    if (!is.list(st_all) || !is.list(st_all[[lp[["dpar"]]]])) next
    idx <- outer_index_of(lp, par_names, frame)
    if (!is.null(idx)) out <- c(out, idx)
  }
  sort(unique(out))
}

#' Refit from each escape start and keep the best optimum.
#'
#' Silent. The optimizer's restarts say nothing either, and this one
#' would speak on roughly half of all skew-normal fits of symmetric
#' data, where alpha = 0 is reached legitimately. `verbose = TRUE`
#' reports it with the other optimizer stages, and the result carries
#' `stationary_escape` so the event stays measurable.
#'
#' `score`, on the rule's escape of a one-block quadrature fit
#' (quad_fit()'s `score`), ranks the endings by a rule anchored at each;
#' `hold` (quad_fit()'s `hold`) re-optimizes a pulled-back ending's other
#' parameters with the run-off ones held (stationary_coef_idx()).
#'
#' @noRd
escape_stationary <- function(obj, opt, frame, control, bounds,
                              par_units = NULL, verbose = 0L,
                              tally = NULL, score = NULL,
                              hold = NULL) {
  starts <- stationary_escapes(obj, opt, frame)
  if (!length(starts)) return(opt)
  if (verbose) t0 <- vb_now()
  # what the tally already held before this escape: quad_fit() counts
  # into no tally, so `tally$n` alone is the escape's own trials and
  # would REPLACE a quadrature fit's total with a smaller number
  n_before <- if (is.null(tally)) 0L else tally$n
  saved <- obj_state_save(obj)
  best <- opt
  # On a one-block quadrature rule the objective is a rule anchored at the
  # stall, which misreads a far ending: 0.27 to 0.55 high where alpha ran
  # off, and it ranked two restarts of ALPHAX k = 9 the wrong way round
  # (exact -85.106 kept over -85.025). `score(par)`, the value
  # of a rule anchored at `par` (NA where none tapes), ranks the endings
  # instead; the gain is read on the same scale
  scored <- FALSE
  val <- function(par, f) f
  gain_ref <- opt$objective
  if (is.function(score)) {
    s0 <- score(opt$par)
    if (is.finite(s0)) {
      scored <- TRUE
      val <- function(par, f) score(par)
      gain_ref <- s0
    }
  }
  best_v <- gain_ref
  # Each start moves one predictor off its point with the others held,
  # so with two on their points one pass moves one of them: both states
  # of hmm(2, skew_normal()) started at alpha = 0 kept one there, 20 to 25
  # below the default start's fit.
  # The escape is asked again from the kept optimum while it gains, at
  # most once per predictor that sat on its point.
  n_starts <- 0L
  # restarts whose run went past where rules tape and were ranked at a
  # point of it (escape_pullback()); quad_settle() later replaces the
  # code and message such a point carries, so the record keeps the count
  n_pulled <- 0L
  # restarts whose end a rule tapes at but that a point of the run beats
  n_rescanned <- 0L
  passes <- 0L
  max_passes <- max(1L, attr(starts, "n_on") %||% 1L)
  repeat {
    passes <- passes + 1L
    n_starts <- n_starts + length(starts)
    gained <- FALSE
    # a restart the optimizer abandoned (escape_track()) is kept only when
    # no restart that ended on its own gained AND left the point. Its
    # objective is read where the run left the region the objective
    # resolves: on a quadrature rule anchored at alpha = 0 it read 0.48
    # above such an ending, whose exact marginal log-likelihood was 0.06 to
    # 0.12 the higher. A restart that
    # came back to the point does not count however its objective rounds:
    # SYMSMALL's from -2 ended 6.9e-10 above the stall on every rounding,
    # and 1e-12 below it dropped a point 2.29 higher
    n_here <- attr(starts, "n_on") %||% 0L
    left <- FALSE
    abandoned <- NULL
    ab_v <- Inf
    unscored <- NULL
    pulled <- list()
    pulled_raw <- list()
    for (p in starts) {
      p <- pmin(pmax(p, bounds$lower), bounds$upper)
      tr <- escape_track(obj)
      # its own count when the caller keeps none, so that an abandoned
      # restart can report what it cost, as a finished one does
      tl <- tally
      if (is.null(tl)) {
        tl <- new.env(parent = emptyenv())
        tl$n <- 0L
      }
      o <- tryCatch(optimize_obj(tr$obj, control, bounds, par_units,
                                 start_par = p, tally = tl),
                    error = function(e) {
                      b <- tr$best(e)
                      if (!is.null(b)) {
                        b$abandoned <- TRUE
                        b$evals <- tl$evals
                        if (identical(control$optimizer %||% "nlminb",
                                      "nlminb")) {
                          b$nonfinite_trials <- tl$n
                        }
                      }
                      b
                    })
      if (is.null(o) || !is.finite(o$objective)) next
      v <- val(o$par, o$objective)
      # A rule can tape at a run's end and still misread it: WEAK's layout
      # with true alpha 10 (seed 4) ran both restarts to alpha 6.6e6 and
      # 9.9e6, read 80 to 116 below the likelihood there, and the fit
      # stayed on the stall 4.0 below base's ending; the run's middle read
      # about 55. So an end
      # off the point that reads no higher than the stall, though the run
      # climbed to it on the stall's rule, is kept only when it reads best
      # among its run's points scanned back from it (escape_pullback()'s
      # first stage); one that does not is ranked at the best of them with
      # the restarts that ran past where rules tape, below, being one too.
      # An end that gains is not scanned: next to where taping stops a
      # rule can read far too low, and scanning those ends kept SYMSMALL
      # k = 0 at alpha 1.4e5, 0.064 below its limit (against 4.7e-4)
      if (scored && is.finite(v) && !(v < gain_ref - quad_settle_tol) &&
            (attr(stationary_escapes(obj, o, frame), "n_on") %||% 0L) <
              n_here) {
        sc <- escape_pullback(tr$path(), score, stages = 1L)
        if (!is.null(sc) && sc$value < v - quad_settle_tol) {
          n_rescanned <- n_rescanned + 1L
          pulled[[length(pulled) + 1L]] <- list(o = o, pb = sc,
                                                misread = TRUE)
          next
        }
      }
      if (!is.finite(v)) {
        # the run went on past where any rule tapes; a point of it where
        # one does is an ending the score can rank. Such
        # restarts are ranked after the others, below. A run with no such
        # point is kept, if at all, on the frozen rule, and warned about
        pb <- escape_pullback(tr$path(), score)
        if (!is.null(pb)) {
          n_pulled <- n_pulled + 1L
          pulled[[length(pulled) + 1L]] <- list(o = o, pb = pb,
                                                misread = FALSE)
          pulled_raw[[length(pulled_raw) + 1L]] <- o
        } else if (is.null(unscored) || o$objective < unscored$objective) {
          unscored <- o
        }
        next
      }
      # scored endings are comparable however each ended: the veto below
      # exists for objectives read on the frozen rule
      if (scored) {
        if (v < best_v) {
          best <- o
          best$abandoned <- NULL
          best_v <- v
          gained <- TRUE
        }
        next
      }
      if (isTRUE(o$abandoned)) {
        if (v < ab_v) {
          abandoned <- o
          ab_v <- v
        }
      } else if (v < best_v) {
        best <- o
        best_v <- v
        gained <- TRUE
        n_now <- attr(stationary_escapes(obj, o, frame), "n_on") %||% 0L
        if (n_now < n_here) left <- TRUE
      }
    }
    # The restarts that ran past where rules tape or read their end
    # right, each at its pullback point, with the other parameters back on
    # the profile and the run-off coordinates held part of the way from
    # the stall to it (quad_fit()'s hold), ranked after the hold. Holding
    # only the best one before the hold left WEAK k = 7 at alpha 167,
    # 0.012 below its limit, against 0.0035 at most over 63 roundings when
    # each is held; the hold's
    # cost is cut by trying one held position, not two. A point that does
    # not gain is not taken for the run: the runs' ends are then kept, if
    # at all, on the frozen rule
    if (length(pulled)) {
      for (j in seq_along(pulled)) {
        # not for a misread end's point: rules tape well around the
        # middle of its run, and holding alpha there kept WEAK's layout
        # with true alpha 30 (seed 4) at alpha 208, 8.6e-3 below its
        # limit, where quad_settle() from the point itself reached 832,
        # 2.3e-3 below
        if (!is.function(hold) || pulled[[j]]$misread) next
        pb <- pulled[[j]]$pb
        hp <- hold(pb$par, stationary_coef_idx(obj, frame), opt$par)
        if (!is.null(hp) && hp$value < pb$value) {
          pulled[[j]]$pb$par <- hp$par
          pulled[[j]]$pb$value <- hp$value
        }
      }
      pv <- vapply(pulled, function(x) x$pb$value, 0)
      pulled <- pulled[[which.min(pv)]]
      o <- pulled$o
      pb <- pulled$pb
      if (pb$value < best_v) {
        o$par <- pb$par
        o$objective <- pb$f
        o$convergence <- 1L
        o$message <- paste0("a restart off a stationary point ran on to ",
                            "where no quadrature rule can be taped",
                            if (pulled$misread) {
                              ", or read right where it ended"
                            },
                            "; the point of its run a rule taped there ",
                            "reads highest is kept")
        o$pulled <- TRUE
        o$abandoned <- NULL
        best <- o
        best_v <- pb$value
        gained <- TRUE
      } else {
        for (r in pulled_raw) {
          if (is.null(unscored) || r$objective < unscored$objective) {
            unscored <- r
          }
        }
      }
    }
    # A restart can also end next to where rules stop taping, off the
    # profile in the other parameters, where quad_settle() then rejects
    # every step: SYMSMALL k = 0 kept alpha 1.4e5, its rule's gradient
    # above grad_tol, 0.064 below its limit, where a pulled ending was
    # 4.7e-4 below. The hold
    # runs on such an ending too, when its rule is not stationary in the
    # other parameters
    if (scored && gained && is.function(hold) && !isTRUE(best$pulled)) {
      hp <- hold(best$par, stationary_coef_idx(obj, frame), opt$par,
                 off_only = TRUE)
      if (!is.null(hp) && hp$value < best_v) {
        best$par <- hp$par
        best$convergence <- 1L
        best$message <- paste0("a restart off a stationary point ended ",
                               "where the rule taped there is not ",
                               "stationary; the other parameters are ",
                               "optimized again with the run-off ones held")
        best$pulled <- TRUE
        best_v <- hp$value
      }
    }
    if (!left && !is.null(abandoned) && ab_v < best_v) {
      best <- abandoned
      best_v <- ab_v
      best$abandoned <- NULL
      gained <- TRUE
    }
    # an ending no rule can be anchored at, read on the frozen rule as
    # before scoring existed, and only when no scored ending gained:
    # quad_settle() then warns that the reported value is not the
    # integral there. Later passes cannot score against it
    if (!gained && !is.null(unscored) &&
          unscored$objective < best$objective) {
      best <- unscored
      best$abandoned <- NULL
      gained <- TRUE
      scored <- FALSE
      val <- function(par, f) f
      best_v <- best$objective
      gain_ref <- opt$objective
    }
    if (!gained || passes >= max_passes) break
    starts <- stationary_escapes(obj, best, frame)
    if (!length(starts)) break
  }
  # the random effects' modes are read from the objective's last point:
  # skew_normal() with (1 | g) reported modes up to 0.143 away from its
  # optimum's on 5 of the 14 escapes of seeds 1 to 40
  obj_settle(obj, opt, best, saved)
  # recorded whenever the escape RAN, gain or no gain: a fit that paid
  # for two restarts and kept its own optimum is the measurement that
  # says what the fallback costs
  gain <- gain_ref - best_v
  kept_pulled <- isTRUE(best$pulled)
  best$pulled <- NULL
  best$stationary_escape <- c(starts = n_starts, gain = gain,
                              pulled = n_pulled,
                              kept_pulled = as.numeric(kept_pulled),
                              rescanned = n_rescanned)
  # the count a fit reports is the total over every run of its
  # objective, so the escape ADDS its own trials to whatever the run
  # being kept already carried rather than overwriting the total
  if (!is.null(tally) && !is.null(best$nonfinite_trials)) {
    added <- max(tally$n - n_before, 0L)
    base_n <- opt$nonfinite_trials %||% 0L
    best$nonfinite_trials <- base_n + added
  }
  if (verbose) {
    vb_stage("stationary escape", t0,
             paste0(n_starts, " restart",
                    if (n_starts != 1L) "s", ", gain ",
                    format(gain, digits = 3)))
  }
  best
}

#' An escape restart's objective that remembers the lowest point where
#' both the objective and its gradient were finite, so that a restart
#' the optimizer abandons on an error still returns where it got to.
#'
#' A restart sent off a family's stationary point often runs toward the
#' family's limit (the skew normal's alpha toward the half-normal), where
#' the objective is nearly level. There the gradient can stop being
#' finite: RTMB's `pnorm(log.p = TRUE)` has a non-finite derivative below
#' about -3e9, and a quadrature rule's far
#' nodes reach it at a weight of 0, which makes NaN. The optimizer then
#' raises even after its restart from the best point. Dropping such a
#' restart dropped its gain: on a quadrature fit every start of the
#' rule's escape raised, and the fit stopped on alpha = 0 with no gain.
#' The tape's own best point does
#' not do: it is where the gradient first failed, so no later step can
#' start from it.
#'
#' Returns `list(obj, best, path)`: `obj` to optimize in place of the
#' objective (its `env` is the objective's own), and `best(e)`, the
#' remembered point as an optimizer result with a nonzero code, so that
#' the fit says it did not converge, or NULL if none was remembered;
#' and `path()`, every such point in the order the run reached it.
#'
#' @noRd
escape_track <- function(obj) {
  rec <- new.env(parent = emptyenv())
  rec$f <- Inf
  rec$path <- list()
  same <- function(a, b) {
    !is.null(b) && identical(unname(as.numeric(a)), unname(as.numeric(b)))
  }
  wrapped <- obj
  wrapped$fn <- function(x, ...) {
    v <- obj$fn(x, ...)
    rec$x <- x
    rec$v <- v
    v
  }
  wrapped$gr <- function(x, ...) {
    g <- obj$gr(x, ...)
    v <- rec$v
    # nlminb asks for the gradient at a point whose objective it has
    # just read; any other point is not remembered
    if (same(x, rec$x) && length(v) == 1L && is.finite(v) &&
          all(is.finite(g))) {
      rec$path[[length(rec$path) + 1L]] <- list(par = x, f = as.numeric(v))
      if (v < rec$f) {
        rec$f <- as.numeric(v)
        rec$par <- x
      }
    }
    g
  }
  best <- function(e) {
    if (is.null(rec$par)) return(NULL)
    list(par = stats::setNames(as.numeric(rec$par), names(obj$par)),
         objective = rec$f, convergence = 1L,
         message = paste0("the optimizer stopped on an error (",
                          conditionMessage(e), ") on its way from a ",
                          "restart off a stationary point; the lowest ",
                          "point with a finite gradient is kept"))
  }
  # every such point in the order the run reached it, for
  # escape_pullback()
  path <- function() {
    lapply(rec$path, function(s) {
      list(par = stats::setNames(as.numeric(s$par), names(obj$par)),
           f = s$f)
    })
  }
  list(obj = wrapped, best = best, path = path)
}

#' The point of an escape restart's run (escape_track()'s `path`) with
#' the lowest `score()`, a quadrature rule taped there. NULL if none has
#' a finite score. Three stages, each kept to a few tapes (1.26 s each
#' on ALPHAX's 80 rows in 16 groups):
#'
#' 1. the run's last point and those 1, 2, 4, 8, ... points before it,
#'    down to its first;
#' 2. only when the farthest of those that tapes is also the best: a
#'    bisection between it and the next point scanned for the edge of
#'    the region rules tape in (its points are not candidates);
#' 3. points on the segment from the best point toward that farthest
#'    one, at 1/4, 1/16, ..., 1/4^6 of the way, until three have a
#'    finite score.
#'
#' A skew normal's restart runs alpha toward the half-normal limit, where
#' the likelihood rises to the limit and is nearly level from about
#' alpha = 1e3, and no rule tapes from about 1e6.
#' So a point a little before
#' the run left the region rules tape in has nearly the value of the
#' run's end, read by a rule anchored at it, where the end itself had
#' only the stall's rule. Stage 1 alone is not enough: a run can jump
#' from alpha about 3 to past 1e6 in one step and spend its other 128
#' points there, and SYMSMALL k = 5 then kept alpha 2.4, 1.8 below the
#' limit. Nor is the farthest point that tapes: next to where taping
#' stops a rule can tape and read far too low (9.7 at alpha 1.28e5,
#' SYMSMALL k = 6, which then kept alpha 8),
#' and SYMSMALL stayed on its stall, 2.0 below, on 2 of 4
#' roundings with a bisection for it and 1 of 17 with a scan that
#' stopped at the first finite score.
#'
#' Returns `list(par, f, value)`: the point, the objective the run read
#' there (for a stage-3 point, the best path point's), and its score.
#' `stages = 1` stops after the first stage: escape_stationary() scans a
#' run whose end a rule tapes at that way, since such a rule can still
#' misread the end.
#'
#' @noRd
escape_pullback <- function(path, score, stages = 3L) {
  n <- length(path)
  if (!n || !is.function(score)) return(NULL)
  # the best point so far, kept where the helpers below can reach it
  st <- new.env(parent = emptyenv())
  keep <- function(par, f, v) {
    if (is.finite(v) && (is.null(st$out) || v < st$out$value)) {
      st$out <- list(par = par, f = f, value = v)
    }
  }
  sc <- function(i) {
    v <- score(path[[i]]$par)
    keep(path[[i]]$par, path[[i]]$f, v)
    is.finite(v)
  }
  idx <- unique(pmax(1L, n - c(0L, 2L^(0:floor(log2(n))))))
  ok <- vapply(idx, sc, NA)
  if (!any(ok)) return(NULL)
  if (stages < 2L) return(st$out)
  # idx runs from the end back, so the first finite one is the latest:
  # the farthest point the scan found that tapes
  j <- which(ok)[1L]
  lo <- idx[j]
  # When that is the best point too, the run left the region rules tape
  # in between it and the next point scanned: a bisection there locates
  # the edge (SYMSMALL k = 5 jumped from alpha 2.4 to past 1e6 and kept
  # 2.4, 1.8 below the limit, without it). Its points are not kept:
  # next to the edge a rule can read high, and as candidates they left
  # 13 of 21 SYMSMALL fits 1e-3 to 0.028 off at alpha 8e4 to 1e5. Run
  # only here, since each costs a tape (1.26 s on ALPHAX)
  if (j > 1L && identical(unname(st$out$par), unname(path[[lo]]$par))) {
    hi <- idx[j - 1L]
    while (hi - lo > 1L) {
      mid <- (lo + hi) %/% 2L
      if (is.finite(score(path[[mid]]$par))) lo <- mid else hi <- mid
    }
  }
  # the segment from the best point so far toward the farthest point
  # that tapes: next to where taping stops a rule can tape and read
  # 9.7 too low (SYMSMALL k = 6 at alpha 1.28e5), while points a quarter,
  # a sixteenth, ... of the way there from the best point read the
  # run's level
  far <- path[[lo]]$par
  a <- st$out$par
  if (!identical(unname(a), unname(far))) {
    n_ok <- 0L
    for (t in 4^-(1:6)) {
      p <- a + t * (far - a)
      v <- score(p)
      keep(p, st$out$f, v)
      if (is.finite(v)) n_ok <- n_ok + 1L
      if (n_ok >= 3L) break
    }
  }
  st$out
}

#' A quadrature fit escapes a stationary point twice: on the Laplace
#' objective before its rule is anchored (quad_fit()) and on the rule
#' (fit_assembled()). `stationary_escape` keeps the record of the escape
#' that moved the fit, the rule's when it gained and the Laplace one's
#' otherwise; `stationary_escape_laplace` keeps the Laplace one's always,
#' so neither measurement is lost.
#'
#' @noRd
stationary_escape_keep <- function(opt, esc_lap) {
  if (!isTRUE(opt$stationary_escape[["gain"]] > 0)) {
    opt$stationary_escape <- esc_lap
  }
  opt$stationary_escape_laplace <- esc_lap
  opt
}

#' Restart the optimizer from a larger value of each log standard
#' deviation that the stop left near zero, when the likelihood gains
#' more than `grad_tol` there with the rest held (se_sd_gain_up()).
#'
#' Toward zero the log-likelihood is flat in a log sd, so nlminb can stop
#' at an sd near zero short of a small interior maximum, with a gradient
#' it calls converged. On a degree-7 raw polynomial with `(1 | g)` and no
#' group effect (one seed) the stop was at an sd
#' of 1.9e-6 and the exact maximum at 0.033 times sigma, 1.2e-3 higher.
#' The headroom then called the fit short, and every
#' coefficient lost its standard error. Only an sd below
#' `se_sd_escape_frac` of its term's scale is probed, so a fit whose sds
#' are away from zero pays nothing. A caller who asks for an earlier
#' stop (optctrl_stops_earlier()) or another optimizer keeps that stop.
#'
#' Returns the better optimum, with the objective's state left at it,
#' or NULL.
#'
#' @noRd
sd_up_escape <- function(fit, control, bounds, par_units = NULL,
                         tally = NULL) {
  obj <- fit$obj
  if (isTRUE(fit$quadrature)) return(NULL)
  q <- sd_up_start(fit, control, bounds)
  if (is.null(q)) return(NULL)
  saved <- obj_state_save(obj)
  o <- tryCatch(optimize_obj(obj, control, bounds, par_units,
                             start_par = q, tally = tally),
                error = keep_missing(NULL))
  if (is.null(o) || !is.finite(o$objective) ||
        o$objective >= fit$opt$objective) {
    obj_settle(obj, fit$opt, fit$opt, saved)
    return(NULL)
  }
  obj_settle(obj, fit$opt, o, saved)
  o$sd_escape <- c(gain = fit$opt$objective - o$objective)
  o
}

#' Follow an outer parameter that is not a covariance's along its own axis
#' where the likelihood is too flat for the gradient to show what is left,
#' and optimize again from there. Returns the better optimum, with the
#' objective's state left at it, or `opt`.
#'
#' A cumulative REML fit of raw powers x..x^7 with `(1 + v | g)` has a
#' first threshold whose curvature is 1.5e-9: the stop at its start, 0.61,
#' had a gradient of 1.4e-5, a hundredth of `grad_tol`, and the maximum
#' was at 9295, 0.066 higher. newton_polish() had no Hessian to step
#' with: the row was noise and both group variances were at 0.
#'
#' One evaluation per parameter decides. A step of `2 tol / |g|` against
#' the gradient `g` changes a quadratic by `tol^2 / G - 2 tol`, with `G`
#' the gain of its Newton step, so it falls by `tol` exactly where `G` is
#' at least that.
#'
#' @noRd
flat_axis_escape <- function(obj, opt, control, bounds, par_units = NULL,
                             tally = NULL) {
  if (is.function(control$optimizer) ||
        !identical(control$optimizer %||% "nlminb", "nlminb") ||
        optctrl_stops_earlier(control$optCtrl) || !is.finite(opt$objective)) {
    return(opt)
  }
  # per unit of mean case weight below weights 1, as newton_polish()
  tol <- (control$grad_tol %||% 1e-3) * opt_fn_scale(obj, control$optimizer)
  p <- opt$par
  lower <- rep_len(bounds$lower %||% -Inf, length(p))
  upper <- rep_len(bounds$upper %||% Inf, length(p))
  saved <- obj_state_save(obj)
  g <- tryCatch(se_quiet(as.numeric(obj$gr(p))), error = keep_missing(NULL))
  if (length(g) != length(p)) g <- rep(NA_real_, length(p))
  q <- p
  f0 <- opt$objective
  for (i in which(names(p) != "theta" & is.finite(g) & g != 0)) {
    f <- function(s) {
      x <- replace(q, i, q[i] - s * sign(g[i]))
      if (x[i] < lower[i] || x[i] > upper[i]) return(Inf)
      v <- tryCatch(se_quiet(as.numeric(obj$fn(x))),
                    error = keep_missing(NA_real_))
      if (is.finite(v)) v else Inf
    }
    s <- 2 * tol / abs(g[i])
    fs <- f(s)
    if (!(fs <= f0 - tol)) next
    # double the step while it gains, then the minimum in the bracket
    for (k in 1:30) {
      f2 <- f(2 * s)
      if (!(f2 < fs)) break
      s <- 2 * s
      fs <- f2
    }
    o1 <- stats::optimize(f, c(s / 2, 2 * s), tol = 1e-3 * s)
    if (o1$objective < fs) {
      s <- o1$minimum
      fs <- o1$objective
    }
    q[i] <- q[i] - s * sign(g[i])
    f0 <- fs
  }
  run <- function(at) {
    tryCatch(optimize_obj(obj, control, bounds, par_units, start_par = at,
                          tally = tally), error = keep_missing(NULL))
  }
  o <- if (!identical(q, p)) run(q)
  # The gain is near the optimizer's relative tolerance by then, so the run
  # can end with another parameter's gradient above `grad_tol`: the
  # headroom is then asked for, and with this row noise in the
  # Hessian it cannot be measured, which cost every standard error on 6
  # of 8 ulp draws. A second run brought it down on all of them
  if (!is.null(o) && is.finite(o$objective)) {
    ge <- tryCatch(max(abs(obj$gr(o$par) * (par_units %||% 1))),
                   error = keep_missing(NA_real_))
    o2 <- if (!isTRUE(ge <= tol)) run(o$par)
    if (!is.null(o2) && isTRUE(o2$objective <= o$objective)) o <- o2
  }
  if (is.null(o) || !is.finite(o$objective) ||
        o$objective > opt$objective - tol) {
    obj_settle(obj, opt, opt, saved)
    return(opt)
  }
  obj_settle(obj, opt, o, saved)
  o
}

#' sd_up_escape() on a quadrature fit. The probe reads
#' rules anchored at each larger sd (se_probe_fn()), and the restart is a
#' rule taped at the start, optimized and settled (`restart`, from
#' quad_fit() or quad_nest_fit()), since the fit's own rule is frozen at
#' the stop. A skew
#' normal with `(1 | g)` started at alpha's stall stopped with its sd at
#' exp(-20.4), 5.5e-2 below the maximum at exp(-2.55), where the Laplace
#' fit restarts and reaches it.
#'
#' Returns `list(obj, opt, info)` of the kept restart, or NULL.
#'
#' @noRd
quad_sd_up_escape <- function(fit, control, bounds, restart) {
  if (!isTRUE(fit$quadrature) || !is.function(restart)) return(NULL)
  q <- sd_up_start(fit, control, bounds)
  if (is.null(q)) return(NULL)
  saved <- obj_state_save(fit$obj)
  on.exit(obj_state_restore(fit$obj, saved), add = TRUE)
  rs <- tryCatch(restart(q), error = keep_missing(NULL))
  if (is.null(rs) || !is.finite(rs$opt$objective) ||
        rs$opt$objective >= fit$opt$objective) {
    return(NULL)
  }
  rs$opt$sd_escape <- c(gain = fit$opt$objective - rs$opt$objective)
  rs
}

#' Where sd_up_escape() restarts from: the stop with each log standard
#' deviation near zero moved to the larger value that gains most, or
#' NULL when none gains more than `grad_tol` or the fit is one the escape
#' does not ask about.
#'
#' @noRd
sd_up_start <- function(fit, control, bounds) {
  obj <- fit$obj
  quad <- isTRUE(fit$quadrature)
  # a quadrature tape has integrated its random effects away
  if ((!quad && !length(obj$env$random)) ||
        (quad && !length(fit$frame[["re_blocks"]])) ||
        !is.null(fit$importance) || is.function(control$optimizer) ||
        !identical(control$optimizer %||% "nlminb", "nlminb") ||
        optctrl_stops_earlier(control$optCtrl) ||
        !is.finite(fit$opt$objective)) {
    return(NULL)
  }
  th <- fit$estimates[["theta"]]
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  p <- fit$opt$par
  if (!length(th) || length(thpos) != length(th) ||
        length(om$comp) != length(p)) {
    return(NULL)
  }
  sd_i <- tryCatch(unique(log_sd_theta_index(fit)),
                   error = keep_missing(integer(0)))
  tol <- control$grad_tol %||% 1e-3
  q <- p
  for (k in sd_i) {
    j <- thpos[k]
    sc <- tryCatch(se_sd_scale(fit, k), error = keep_missing(NA_real_))
    if (!is.finite(p[j]) || !isTRUE(sc > 0) ||
          p[j] >= log(se_sd_escape_frac * sc)) {
      next
    }
    gain <- tryCatch(se_sd_gain_up(fit, k), error = keep_missing(NULL))
    # the gain of the sd's own move (se_sd_move())
    up <- attr(gain, "plain") %||% as.numeric(gain)
    if (!isTRUE(up > tol) || is.null(attr(gain, "at"))) next
    q[j] <- attr(gain, "at")
  }
  if (identical(q, p)) return(NULL)
  pmin(pmax(q, bounds$lower), bounds$upper)
}

#' Does `optCtrl` ask nlminb to stop earlier than frmtmb_control()'s
#' defaults would: a lower `iter.max` or `eval.max` than 1000, or a
#' looser `rel.tol`, `x.tol`, `abs.tol` or `xf.tol` than nlminb's own
#' (1e-10, 1.5e-8, 0, 2.2e-14)? A caller who raises a cap or tightens a
#' tolerance asks for more work, not less: `iter.max = eval.max = 5000`
#' turned the sd escape off and left degree 7 seed 4 1.2e-3 short with
#' every coefficient SE NaN.
#'
#' @noRd
optctrl_stops_earlier <- function(oc) {
  oc <- oc %||% list()
  caps <- c(iter.max = 1000, eval.max = 1000)
  tols <- c(rel.tol = 1e-10, x.tol = 1.5e-8, abs.tol = 0,
            xf.tol = 2.2e-14)
  num1 <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v)
  for (nm in intersect(names(oc), names(caps))) {
    if (num1(oc[[nm]]) && oc[[nm]] < caps[[nm]]) return(TRUE)
  }
  for (nm in intersect(names(oc), names(tols))) {
    if (num1(oc[[nm]]) && oc[[nm]] > tols[[nm]]) return(TRUE)
  }
  FALSE
}

#' The fraction of its term's scale below which a log standard deviation
#' is probed upward by sd_up_escape(): the lowest value se_sd_gain_up()
#' asks about.
#'
#' @noRd
se_sd_escape_frac <- 0.01

#' Leave the objective at the optimum a fit keeps after trying others.
#'
#' The objective remembers its last point and its best one, and the fit
#' reads both afterwards: `parList()` takes the random effects' inner
#' modes from the last, `sdreport()` its point from the best. When the
#' kept optimum is the one the tries started from, the state saved
#' before them (`saved`) is put back as it was; otherwise the objective
#' is evaluated at the kept point, which makes that point the last one,
#' and it is made the best one too.
#'
#' The saved state is the kept optimum's only if the run that reached it
#' ended there, and a run need not: its lowest objective can be a point
#' where the gradient is not finite. So a restored state whose last or
#' best point is not the kept one is settled by evaluation as well.
#'
#' @noRd
obj_settle <- function(obj, opt, best, saved) {
  if (identical(best, opt)) {
    obj_state_restore(obj, saved)
    if (obj_state_at(obj, best$par)) return(invisible(NULL))
  }
  v <- obj$fn(best$par)
  obj$env$last.par.best <- obj$env$last.par
  obj$env$value.best <- v
  invisible(NULL)
}

#' Whether the objective's last and best points are both `par`, in the
#' outer coordinates the optimizer iterates on.
#'
#' @noRd
obj_state_at <- function(obj, par) {
  env <- obj$env
  lf <- tryCatch(env$lfixed(), error = function(e) NULL)
  at <- function(p) {
    !is.null(p) && !is.null(lf) && length(p[lf]) == length(par) &&
      identical(unname(as.numeric(p[lf])), unname(as.numeric(par)))
  }
  at(env$last.par) && at(env$last.par.best)
}

#' Newton steps from where nlminb reported convergence: on the exact
#' Hessian for a fit without random effects, and for a fit with them on
#' the outer parameters of the Laplace objective when a fixed design is
#' near collinear (`ill`, predictor_design_kappa()).
#'
#' nlminb's relative function test can pass far from the maximum along
#' a direction the Hessian barely curves: on raw polynomials of degree
#' 6 with x on `[1, 2]` (condition number near 3e14), 19 of 20 fits
#' stopped at code 0 and in silence up to 2 log-likelihood units below
#' lm()'s maximum, 0.5 to 1 standard errors away in every coefficient,
#' where one Newton step predicted the shortfall to 1 percent.
#' How often depends on the response's
#' scale: 0.69.1 stopped short on 3, 19 and 19 of 20 with y times 1,
#' 4 and 16. Without random effects TMB
#' gives the exact Hessian of the objective, and these steps then leave
#' none short.
#'
#' A step is taken only while it predicts a gain above 1e-6, so a fit
#' at its maximum to the optimizer's tolerance is left as it is, bit for
#' bit, and kept only if the objective falls and every parameter stays
#' strictly inside its bounds. At most five Hessians, and five steps
#' (ten in the design's coordinates, where a Hessian is used again), and
#' only for up to 100 parameters, where the Hessian costs at most 100
#' gradient sweeps.
#' A fit whose `optCtrl` sets one of the optimizer's tolerances (nlminb's
#' `rel.tol`, `x.tol`, `abs.tol`, `xf.tol`; L-BFGS-B's `factr`, `pgtol`),
#' or whose optimizer is a function of the caller's, is left where it
#' stopped: that caller chose the stopping rule. optim's `reltol` and
#' `abstol` are not among them: `optimizer = "optim"` refuses them
#' (optim_lbfgsb_ctrl()), and nlminb ignores them with a warning, so
#' under neither do they choose where the fit stops.
#'
#' A step needs a Cholesky factor of the Hessian in natural units, so it
#' only goes where the quadratic model has a minimum. Without the check a
#' saddle (`x^2 - y^2 + 0.1 y` from (1, 0.1)) was stepped to its
#' stationary point, because the objective fell on the way.
#' And a step is kept only when it gains at least a
#' tenth of what it predicted: on negative binomial data at the Poisson
#' limit, where the shape's maximum is at infinity, a step predicted
#' above 1e-6 gained 3e-8 and took the log shape from 20 to 67, where
#' the Hessian is indefinite and every standard error was lost (on
#' 0.70.0, 3 of 200
#' seeds lost the coefficients' SEs). A quarter, the integration's
#' candidate, refused the first step on a degree-7 raw polynomial, which
#' gains 0.2 of its prediction because the log sigma direction is not
#' quadratic, and left that fit 1.16 short in silence; the steps after it
#' gain 1.00 to 1.06 of theirs.
#'
#' With random effects TMB has no Hessian of the Laplace objective; it
#' is taken by central differences of the exact gradient
#' (stats::optimHess(), as sdreport() takes it), in natural units. That
#' costs `2 p` gradients, each with an inner solve, so it runs only
#' where nlminb is known to stop short in silence: a near-collinear
#' fixed design. Raw polynomials with (1 | g), x on `[1, 2]`: at degree 6,
#' 13 of 20 stopped up to 1.1 short at code 0 with no warning, at degree
#' 7 20 of 20 up to 3.1; with these steps 0 of 40.
#'
#' Steps are undone when they end where the Hessian has no Cholesky
#' factor: there the convergence check calls the curvature unusable or
#' the standard-error check calls a direction flat. On a
#' design without random effects (degree 8, seeds 4 and 5) the steps
#' gained what they predicted, ended there, and every SE was lost;
#' on the negative binomial data two fits gained
#' 2e-6 and gained an SE warning on the shape, which 0.69.1 did not give.
#' The end point's gradient is no test: at the
#' maximum of a degree-6 raw polynomial it is 1.6e-3 to 2.9e-3 in
#' natural units, above `grad_tol`, with no headroom left.
#'
#' @noRd
newton_polish <- function(obj, opt, bounds, par_units = NULL,
                          control = NULL, ill = FALSE, frame = NULL) {
  p <- opt$par
  np <- length(p)
  tols <- c("rel.tol", "x.tol", "abs.tol", "xf.tol", "factr", "pgtol")
  re <- length(obj$env$random) > 0L
  # a stop nlminb did not call converged is stepped from only in the
  # design's coordinates (below): y ~ x with x on [1e5, 1e5 + 1] stopped
  # at "false convergence" 157 below lm()'s maximum, at its start
  # slope, and five steps there reach it
  coded <- !isTRUE(opt$convergence == 0)
  if (!np || np > se_reparam_np || (re && !isTRUE(ill)) ||
        (coded && is.null(frame)) || !is.finite(opt$objective) ||
        any(names(control$optCtrl) %in% tols) ||
        is.function(control$optimizer)) {
    return(opt)
  }
  lower <- rep_len(bounds$lower %||% -Inf, np)
  upper <- rep_len(bounds$upper %||% Inf, np)
  u <- rep_len(par_units %||% 1, np)
  # gains count per unit of mean case weight below weights 1, as
  # optimize_obj() steps: at weights 1/500 a sound cum_cum fit took no
  # step where weights 1 gained 6.5e-5 per unit
  fs <- opt_fn_scale(obj, control$optimizer)
  # On a fixed design ill-conditioned enough that the natural Hessian
  # has no digits along its weakest direction, the steps are taken in
  # the design's coordinates (reparam_basis()), the ones the standard
  # errors use: at degree 8 the natural Hessian has no Cholesky factor
  # and every fit stopped 0.09 to 1.2 short. The
  # natural Hessian at the stop decides, by the rule the standard
  # errors use (hess_needs_reparam())
  rp <- new.env(parent = emptyenv())
  rp$M <- NULL
  rp$decided <- is.null(frame)
  v <- opt$objective
  saved <- obj_state_save(obj)
  moved <- FALSE
  steps <- 0L
  rp$Mi <- NULL
  hess_at <- function(p, g = NULL) {
    if (!is.null(rp$M)) {
      h <- reparam_hessian_refined(obj, p, rp$M)
      if (is.null(h) || !all(is.finite(h$H))) return(NULL)
      rp$Mi <- h$M
      return(h$H)
    }
    H <- tryCatch(if (re) {
      stats::optimHess(p, obj$fn, obj$gr, control = list(parscale = u))
    } else {
      obj_he_cached(obj, p)
    }, error = keep_missing(NULL))
    if (is.null(H) || !identical(dim(H), c(np, np))) return(NULL)
    fin <- all(is.finite(H))
    if (!fin && (rp$decided || is.null(frame))) return(NULL)
    if (!rp$decided) {
      rp$decided <- TRUE
      # a parameter with an empty row that a step cannot gain on, such
      # as a group sd at zero, is left where it is, and the steps are
      # taken over the others: its row alone kept a degree-8 fit with
      # (1 | g) 2.7 below lm()'s maximum under OpenBLAS, where under the
      # reference BLAS the row was not empty and the steps reached it.
      # So is a row that is not finite
      # where the gradient along it is that small: an sd at exp(-355)
      # left 4 of 20 degree-8 fits 1.5 short with no steps at all
      Hs <- (H + t(H)) / 2
      keep <- seq_len(np)
      if (length(g) == np && all(is.finite(g))) {
        keep <- which(!headroom_flat_rows(Hs, g, u,
                                          fs * (control$grad_tol %||% 1e-3)))
      }
      if (!all(is.finite(Hs[keep, keep]))) return(NULL)
      if (length(keep) >= 2L &&
            hess_needs_reparam(Hs[keep, keep, drop = FALSE])) {
        M0 <- tryCatch(reparam_basis(frame, names(p),
                                     est = tryCatch(obj$env$parList(p),
                                       error = keep_missing(NULL))),
                       error = keep_missing(NULL))
        out <- setdiff(seq_len(np), keep)
        if (!is.null(M0) && all(dim(M0) == np) &&
              !length(intersect(out, attr(M0, "pos")))) {
          rp$M <- if (length(out)) reparam_cols(M0, keep) else M0
          return(hess_at(p))
        }
      }
      if (coded || !fin || np > newton_natural_np) return(NULL)
    }
    H
  }
  chol_at <- function(H) {
    if (is.null(H)) return(NULL)
    Hs <- if (is.null(rp$M)) H * outer(u, u) else H
    tryCatch(chol((Hs + t(Hs)) / 2), error = keep_missing(NULL))
  }
  # one step from p with the Hessian Hc and its Cholesky factor R:
  # list(q, vq, model), or NULL when no step is taken
  polish_step <- function(Hc, R, g) {
    if (is.null(Hc)) return(NULL)
    damped <- is.null(R) && !is.null(rp$M)
    if (damped) {
      # Far from the maximum the Hessian in the design's coordinates can
      # be indefinite: on that y ~ x fit the slope's coordinate against
      # log sigma (444 and 400 on the diagonal, -531 between). A damped
      # step (Levenberg and Marquardt) still descends, and the gate below
      # judges it as any other
      for (lam in c(0.01, 0.1, 1, 10)) {
        R <- chol_at(Hc + lam * diag(abs(diag(Hc)), nrow(Hc)))
        if (!is.null(R)) break
      }
    }
    if (is.null(R)) return(NULL)
    # in natural units, where the Hessian is closest to unit diagonal,
    # or in the coordinates the Hessian was taken in
    gs <- if (is.null(rp$M)) g * u else drop(crossprod(rp$Mi, g))
    hsolve <- function(v) backsolve(R, forwardsolve(t(R), v))
    st <- -drop(hsolve(gs))
    if (!all(is.finite(st))) return(NULL)
    B <- if (is.null(rp$M)) diag(u, np) else rp$Mi
    q <- p + drop(B %*% st)
    # A step that leaves the box is taken again with the coordinates it
    # crosses held at their bounds: the Newton step of the quadratic
    # model under those equality constraints, s = -H^-1 (g + C lambda)
    # with C' s = r. An active upper bound on the top coefficient of a
    # raw polynomial of degree 6 to 8 left the fit 0.12 to 2700 below
    # the constrained maximum, at code 0 and in silence on degree 6,
    # because every full step crossed the bound and was refused
    held <- integer(0)
    tgt <- numeric(0)
    for (it in seq_len(np)) {
      cross <- setdiff(which(q < lower | q > upper), held)
      if (!length(cross)) break
      held <- c(held, cross)
      tgt <- c(tgt, ifelse(q[cross] < lower[cross], lower[cross],
                           upper[cross]))
      C <- t(B[held, , drop = FALSE])
      HC <- hsolve(C)
      rhs <- tgt - p[held] + drop(crossprod(C, hsolve(gs)))
      lam <- tryCatch(solve(crossprod(C, HC), -rhs),
                      error = keep_missing(NULL))
      if (is.null(lam)) return(NULL)
      st <- -drop(hsolve(gs + drop(C %*% lam)))
      if (!all(is.finite(st))) return(NULL)
      q <- p + drop(B %*% st)
      q[held] <- tgt
    }
    fr <- setdiff(seq_len(np), held)
    if (any(q < lower) || any(q > upper) ||
          any(q[fr] <= lower[fr] | q[fr] >= upper[fr])) {
      return(NULL)
    }
    # the model's gain along t s, t lin - t^2 quad / 2; without a held
    # coordinate lin = quad, and the gain is written as it always was
    lin <- -sum(gs * st)
    quad <- if (length(held)) sum((R %*% st)^2) else lin
    gain <- if (length(held)) lin - quad / 2 else -sum(gs * st) / 2
    if (!is.finite(gain) || gain <= 1e-6 * fs) return(NULL)
    vq <- tryCatch(obj$fn(q), error = keep_missing(NA_real_))
    t <- 1
    if (!is.null(rp$M)) {
      # in the design's coordinates a step from far off is shortened
      # until it gains a tenth of what the quadratic model predicts at
      # that fraction t of it: on the y ~ x fit the full second step
      # overshot in log sigma
      gt <- function(t) {
        if (length(held)) t * lin - t^2 * quad / 2 else
          gain * (2 * t - t^2)
      }
      while (t > 0.125 && !(is.finite(vq) && vq < v &&
                              v - vq >= 0.1 * gt(t))) {
        t <- t / 2
        q <- p + t * drop(B %*% st)
        if (length(held)) q[held] <- p[held] + t * (tgt - p[held])
        vq <- tryCatch(obj$fn(q), error = keep_missing(NA_real_))
      }
      gain <- gt(t)
    }
    if (!is.finite(vq) || vq >= v || v - vq < 0.1 * gain) return(NULL)
    # whether the quadratic model held: a full, undamped step whose gain
    # was within half of its prediction either way
    list(q = q, vq = vq,
         model = t == 1 && !damped && abs((v - vq) / gain - 1) <= 0.5)
  }
  end_ok <- TRUE
  # In the design's coordinates a full step's Hessian is used again for
  # the next step, and taken afresh only when a step from it fails: one
  # there costs 4 p gradients (two passes when refined), and on n = 1e5
  # with 100 parameters each took 100 to 200 s.
  # The gate below judges a step from a reused Hessian as any
  # other, and the steps end on a fresh one, which the convergence and
  # standard-error checks then read (reparam_hessian_refined()). At
  # most five Hessians are taken, and ten steps; in natural units every
  # step takes its own Hessian, so there are at most five steps.
  stale <- FALSE
  fresh_n <- 0L
  while (steps < 10L) {
    if (!stale && fresh_n >= 5L) break
    g <- tryCatch(drop(obj$gr(p)), error = keep_missing(NULL))
    if (is.null(g) || length(g) != np || !all(is.finite(g))) {
      end_ok <- FALSE
      break
    }
    if (!stale) {
      fresh_n <- fresh_n + 1L
      Hc <- hess_at(p, g)
      R <- chol_at(Hc)
      end_ok <- !is.null(R)
    }
    st_try <- polish_step(Hc, R, g)
    if (is.null(st_try) && stale) {
      stale <- FALSE
      next
    }
    if (is.null(st_try)) break
    p <- st_try$q
    v <- st_try$vq
    moved <- TRUE
    steps <- steps + 1L
    end_ok <- NA
    stale <- !is.null(rp$M) && isTRUE(st_try$model)
  }
  # the loop leaves end_ok NA when its last step was taken and the
  # Hessian there not yet read
  if (moved && is.na(end_ok)) end_ok <- !is.null(chol_at(hess_at(p)))
  if (moved && !isTRUE(end_ok)) moved <- FALSE
  if (!moved) {
    # the probes above moved the objective's state; put it back
    obj_state_restore(obj, saved)
    return(opt)
  }
  out <- opt
  out$par <- stats::setNames(p, names(opt$par))
  out$objective <- v
  out$polish <- c(steps = steps, gain = opt$objective - v)
  obj_settle(obj, opt, out, saved)
  out
}

#' Where each `mo()` term's simplex coordinates and scale coefficient
#' sit in the outer parameter vector: `z` the coordinates, `b` the
#' coefficient or `NA` when it is not an outer parameter (`beta` under
#' `profile = TRUE` or REML), `D` the number of steps.
#'
#' @noRd
mo_search_terms <- function(obj, frame) {
  pn <- names(obj$par)
  out <- list()
  for (lp in frame[["linpreds"]]) {
    mos <- lp[["mo"]] %||% list()
    if (!length(mos) || !is.null(lp[["constant"]])) next
    idx <- outer_index_of(lp, pn, frame)
    for (mi in mos) {
      z <- which(pn == mi[["zeta"]])
      # a simplex of fewer than 2 weights has nothing to search
      if (mi[["D"]] < 2L || length(z) != mi[["D"]] - 1L) next
      b <- if (is.null(idx)) NA_integer_ else idx[mi[["col"]]]
      out[[length(out) + 1L]] <- list(z = z, b = b, D = mi[["D"]])
    }
  }
  # a simplex a family declares, such as a cox() baseline, is in the
  # same chart, with no coefficient of its own (simplex_face_leave())
  for (tm in family_simplex_terms(frame)) {
    z <- which(pn == tm$zeta)
    if (length(z) != tm$D - 1L) next
    out[[length(out) + 1L]] <- list(z = z, b = NA_integer_, D = tm$D,
                                    face = TRUE)
  }
  out
}

#' Bring a `mo()` fit to the maximum the simplex parameterization alone
#' does not reach.
#'
#' `mo_simplex()` has no plateau at the faces, but two things remain for
#' a `mo()` term, both measured on brms_monotonic's `ls ~ mo(income) *
#' age` against its exact maximum, and a third
#' for a simplex a family declares, such as a `cox()` baseline:
#'
#' 1. The chart's one point at infinity. When the scale coefficient is
#'    near 0 the simplex barely moves the likelihood, the optimizer can
#'    take a long step in its coordinates, and it then creeps toward the
#'    pole, whose image is the barycenter, on a gradient that decays
#'    with the distance. A term whose coordinates left the unit ball is
#'    moved to the canonical coordinates of the same simplex
#'    (`mo_coords()`, inside the ball), where the gradient is whole
#'    again, and refitted from there. So is a term under a
#'    `dirichlet()` prior on any other sheet: each sign pattern of the
#'    sphere point holds a copy of the simplex, and the prior's density
#'    on the coordinates falls with the distance from 0, so every copy is
#'    a mode of its own and the canonical one is the highest. A long
#'    first step over a face left a fit 0.50 below it, quiet.
#' 2. The sign of the scale coefficient. For a fixed sign the term's
#'    increments `b * D * w` range over a convex cone, and a likelihood
#'    concave in the linear predictor has one maximum per cone; the
#'    other sign's cone is another local maximum that no local step
#'    reaches. Of the 200 data sets, 22 fits on the chart alone ended
#'    more than 0.01 below the maximum in the wrong cone.
#'    When a simplex is on its boundary (a weight below `mo_face_tol`)
#'    the fit may be one of them, so the other cone is searched: the
#'    coefficient's sign is held by a bound, the search starts near
#'    the vertex along which the gradient at `b = 0` favors that sign
#'    most, at least one of the coefficient's units from 0, then near
#'    the next vertex while the coefficient ends on its bound, and the
#'    result is refitted without the bound. An interior simplex with a
#'    nonzero coefficient is a stationary point of the unconstrained
#'    increments, which a concave likelihood has once, so it is not
#'    searched, unless the coefficient is within 1e-3 of its unit of 0,
#'    where the simplex barely moves the likelihood and both cones are.
#'
#' 3. A simplex a family declares (`frmtmb_family(simplex_pars =)`) is
#'    in the same chart with no coefficient, so only the first step and
#'    this one apply to it: a weight at a face the likelihood rises from
#'    is a saddle nlminb can stop on, and the fit is refitted from off
#'    the faces (`simplex_face_leave()`). Measured on the baseline of
#'    `cox()`, which is now in frmtmb.survival.
#'
#' The better optimum is kept, and the objective is left at it
#' (`obj_settle()`). Silent, like `escape_stationary()`;
#' `verbose = TRUE` reports it and the result carries `mo_search` so
#' the cost stays measurable.
#'
#' @noRd
mo_search <- function(obj, opt, frame, control, bounds, par_units = NULL,
                      verbose = 0L, tally = NULL) {
  terms <- mo_search_terms(obj, frame)
  if (!length(terms) || !all(is.finite(opt$par)) ||
        !is.finite(opt$objective)) {
    return(opt)
  }
  if (verbose) t0 <- vb_now()
  # for obj_settle()
  saved <- obj_state_save(obj)
  np <- length(opt$par)
  lower <- rep_len(bounds$lower, np)
  upper <- rep_len(bounds$upper, np)
  n_before <- if (is.null(tally)) 0L else tally$n
  best <- opt
  tried <- new.env(parent = emptyenv())
  tried$runs <- 0L
  # a gain below this is the same optimum reached twice
  better <- function(o) {
    !is.null(o) && all(is.finite(o$par)) && is.finite(o$objective) &&
      best$objective - o$objective > 1e-10 * max(1, abs(best$objective))
  }
  refit <- function(p, lo = lower, up = upper, ctl = control) {
    tried$runs <- tried$runs + 1L
    tryCatch(optimize_obj(obj, ctl, open_end_box(bounds, lo, up),
                          par_units, start_par = p, tally = tally),
             error = function(e) NULL)
  }
  # the gradient at a held bound does not vanish, so optimize_obj()'s
  # restart would rerun every bounded search to no purpose
  ctl_held <- control
  ctl_held$restarts <- 0L
  # 1. back from the pole
  p <- best$par
  moved <- FALSE
  at <- best$objective
  for (tm in terms) {
    z <- p[tm$z]
    cz <- mo_coords(mo_simplex(z))
    if (sum(z * z) <= 1) {
      if (max(abs(cz - z)) < 1e-6) next
      # the same simplex, so the same value unless a prior reads the
      # coordinates
      f <- tryCatch(obj$fn(replace(p, tm$z, cz)),
                    error = function(e) NA_real_)
      if (!is.finite(f) || at - f <= 1e-6) next
      at <- f
    }
    p[tm$z] <- cz
    moved <- TRUE
  }
  if (moved) {
    o <- refit(pmin(pmax(p, lower), upper))
    # the same simplex at other coordinates: keep it unless it is worse
    if (!is.null(o) && all(is.finite(o$par)) && is.finite(o$objective) &&
          o$objective <= best$objective) {
      best <- o
    }
  }
  # 2. the other sign's cone, and both when the coefficient is near 0
  for (tm in terms) {
    if (is.na(tm$b)) next
    b <- best$par[tm$b]
    w <- mo_simplex(best$par[tm$z])
    unit_b <- if (is.null(par_units)) 0 else par_units[tm$b]
    # A coefficient within 1e-3 of its natural unit of 0 leaves the
    # simplex almost no say, so the fit can stop at any interior simplex
    # and neither cone has been searched: seed 80 of a study of 200 fits
    # stopped so at b = 6e-5, 0.0188 short of its maximum at a vertex
    near0 <- abs(b) < 1e-3 * unit_b
    if (b == 0 || (min(w) >= mo_face_tol && !near0)) next
    s <- sign(b)
    vertex <- function(k, mix = 0) {
      v <- (1 - mix) * replace(numeric(tm$D), k, 1) + mix / tm$D
      mo_coords(v)
    }
    for (to in if (near0) c(-s, s) else -s) {
      lo <- lower
      up <- upper
      if (to < 0) up[tm$b] <- min(up[tm$b], 0) else lo[tm$b] <- max(lo[tm$b], 0)
      # The coefficient starts at least one of its natural units from 0.
      # A fit in the wrong cone has a b near 0, and from -b the bounded
      # refit could run b onto its bound, where the simplex no longer
      # matters, and stop there: seed 37 of that study, on a
      # build that started at -b, stopped from b = 0.014
      # and reached the maximum from 0.043 and 0.14.
      b0 <- to * max(abs(b), unit_b)
      if (b0 < lo[tm$b] || b0 > up[tm$b]) next
      p0 <- best$par
      p0[tm$b] <- 0
      score <- vapply(seq_len(tm$D), function(k) {
        p0[tm$z] <- vertex(k)
        g <- tryCatch(obj$gr(p0)[tm$b], error = function(e) NA_real_)
        if (is.finite(g)) -to * g else -Inf
      }, 0)
      # A search whose b ends on that bound found no maximum inside the
      # cone from its vertex, so the next vertex by score is tried: seeds
      # 184 and 194 reach their maxima from the second, after the first
      # ran b onto the bound (seed 194 stayed 0.0489 short on 0.69.0).
      o <- NULL
      for (k in order(score, decreasing = TRUE)) {
        p <- best$par
        p[tm$b] <- b0
        p[tm$z] <- vertex(k, mix = 0.1)
        ok <- refit(pmin(pmax(p, lo), up), lo, up, ctl_held)
        if (is.null(ok) || !all(is.finite(ok$par)) ||
              !is.finite(ok$objective)) {
          next
        }
        if (is.null(o) || ok$objective < o$objective) o <- ok
        if (ok$par[tm$b] != 0) break
      }
      # that cone's optimum is no better: nothing to release
      if (!better(o)) next
      o <- refit(pmin(pmax(o$par, lower), upper))
      if (better(o)) best <- o
    }
  }
  # 3. a declared simplex left at a face the likelihood rises from
  for (tm in terms) {
    if (!isTRUE(tm$face)) next
    p <- simplex_face_leave(obj, best, tm)
    if (is.null(p)) next
    o <- refit(pmin(pmax(p, lower), upper))
    if (better(o)) best <- o
  }
  # settled whether or not anything was refitted: the run that reached
  # `opt` need not have ended at it, and the face probes above move
  # the objective's state (obj_settle())
  obj_settle(obj, opt, best, saved)
  if (!tried$runs) return(opt)
  gain <- opt$objective - best$objective
  best$mo_search <- c(runs = tried$runs, gain = gain)
  # a search run replaces `opt`, whose escape record would go with it
  if (is.null(best$stationary_escape)) {
    best$stationary_escape <- opt$stationary_escape
  }
  if (!is.null(tally) && !is.null(best$nonfinite_trials)) {
    best$nonfinite_trials <- (opt$nonfinite_trials %||% 0L) +
      max(tally$n - n_before, 0L)
  }
  if (!is.null(tally)) best$evals <- tally$evals
  if (verbose) {
    vb_stage("mo() search", t0,
             paste0(tried$runs, " run", if (tried$runs != 1L) "s",
                    ", gain ", format(gain, digits = 3)))
  }
  best
}

#' A start off the faces for a declared simplex (a `cox()` baseline)
#' the fit left at a face the likelihood rises from, or `NULL` when it
#' left none.
#'
#' When the likelihood is concave in the weights at fixed coefficients,
#' as a `cox()` baseline's is, a face is either the maximum or a
#' direction it rises in. On the chart a face is the fold `u_j = 0`,
#' where the gradient in `u_j` is zero either way: a face to leave is a
#' saddle, and nlminb can stop on one. Seed 22 of a cox study
#' did, 0.0215 below the maximum with three
#' standard errors lost. A small step
#' along each face's own direction, `(1 - d) w + d e_j`, tells the two
#' apart in one objective value each; a face to leave sends the refit
#' from the simplex mixed a tenth of the way to the barycenter. Where
#' the likelihood is not concave the refit is kept only when it is
#' better, as every refit of the search is.
#'
#' @noRd
simplex_face_leave <- function(obj, best, tm) {
  w <- mo_simplex(best$par[tm$z])
  face <- which(w < mo_face_tol)
  if (!length(face)) return(NULL)
  d <- 1e-3
  rises <- vapply(face, function(j) {
    p <- best$par
    p[tm$z] <- mo_coords((1 - d) * w + d * replace(numeric(tm$D), j, 1))
    f <- tryCatch(obj$fn(p), error = function(e) NA_real_)
    is.finite(f) && f < best$objective - 1e-10 * max(1, abs(best$objective))
  }, NA)
  if (!any(rises)) return(NULL)
  p <- best$par
  p[tm$z] <- mo_coords(0.9 * w + 0.1 / tm$D)
  p
}

#' A simplex weight below this is on the simplex's boundary for
#' `mo_search()`. On the sphere chart a face that is the maximum is a
#' minimum of the objective in `u_j`, and nlminb resolves it well: on
#' 200 measured fits the smallest weight was at
#' most 2.1e-7 on the 192 with a weight at a face, median 1.8e-11, and
#' at least 0.013 on the 8 without.
#'
#' @noRd
mo_face_tol <- 1e-6

#' Warn when the likelihood is flat, at the optimum, along a
#' combination of the nonlinear parameters' coefficients.
#'
#' The outer Hessian block of those coefficients, by central differences
#' of the exact gradient at the fitted point (2 k gradients for k
#' coefficients), is scaled to unit diagonal; a flat direction is an
#' eigenvalue below `nl_flat_tol` of the largest. The fitted point is
#' scaled to the data by construction, which a check before the fit is
#' not: two such checks refused identified models, one through
#' `stats::D()` and one at fixed points where natural-unit bodies
#' underflowed. This one only warns,
#' and only on the user's own call.
#'
#' The tolerance is measured: exact linear ridges
#' (`a + b`, `a - b`, `a + 2 * b` with shared terms) give 8.7e-17 to
#' 2.1e-16, `a * b` with two intercepts 3.9e-11; every identified model
#' tried, natural units and near-collinear designs included, 3.4e-6 or
#' more. A curved ridge whose differenced Hessian is noisier (`a +
#' exp(b)` with intercept-only `b`, 2.3e-7; `exp(a)^k`, 4.6e-7) is not
#' flagged here; the Hessian warnings of vcov() and summary() still
#' see it. A coefficient whose diagonal is exactly 0 is left to
#' `flat_par_note()`, which names it.
#'
#' Returns the message, or `NULL`.
#'
#' @noRd
nl_flat_message <- function(obj, opt, frame, fit = NULL) {
  lps <- frame[["linpreds"]] %||% list()
  bodies <- Filter(function(lp) !is.null(lp[["nl_body"]]), lps)
  if (!length(bodies) || !length(opt$par)) return(NULL)
  cols <- integer(0)
  labels <- character(0)
  onames <- character(0)
  for (lp in bodies) {
    r <- lp[["resp"]]
    for (p in intersect(lp[["nl_pars"]] %||% character(0),
                        all.vars(lp[["nl_body"]]))) {
      lpp <- lps[[linpred_key(r, p)]]
      if (is.null(lpp) || !is.null(lpp[["constant"]]) ||
            !identical(lpp[["par"]], "beta") || !length(lpp[["idx"]])) {
        next
      }
      cn <- colnames(lpp[["X"]])[seq_along(lpp[["idx"]])]
      onames <- c(onames, paste0(p, "_", cn))
      cols <- c(cols, lpp[["idx"]])
      labels <- c(labels, paste0(p, "_", sub("(Intercept)", "Intercept",
                                             cn, fixed = TRUE)))
    }
  }
  keep <- !duplicated(cols)
  cols <- cols[keep]
  labels <- labels[keep]
  onames <- onames[keep]
  bpos <- which(names(obj$par) == "beta")
  if (length(cols) < 2L ||
        length(bpos) != length(frame[["par_template"]][["beta"]])) {
    return(NULL)
  }
  pos <- bpos[cols]
  p0 <- opt$par
  env <- obj$env
  # the differenced points must not become the fit's state: TMB keeps
  # the best point it has evaluated, and sdreport() reads it
  saved <- mget(intersect(c("last.par", "last.par.best", "value.best"),
                          ls(env, all.names = TRUE)), envir = env)
  on.exit({
    for (nm in names(saved)) assign(nm, saved[[nm]], envir = env)
  }, add = TRUE)
  H <- tryCatch({
    H <- matrix(NA_real_, length(pos), length(pos))
    for (j in seq_along(pos)) {
      h <- 1e-4 * max(abs(p0[pos[j]]), 1)
      up <- p0
      dn <- p0
      up[pos[j]] <- up[pos[j]] + h
      dn[pos[j]] <- dn[pos[j]] - h
      H[, j] <- (obj$gr(up)[pos] - obj$gr(dn)[pos]) / (2 * h)
    }
    H
  }, error = keep_missing(NULL))
  if (is.null(H) || !all(is.finite(H))) return(NULL)
  # the asymmetry of the differenced matrix is its own noise:
  # it sets how small a loading names a coefficient, and
  # never whether a direction is flat
  Hr <- H
  H <- (Hr + t(Hr)) / 2
  dg <- sqrt(abs(diag(H)))
  ok <- dg > 0
  if (sum(ok) < 2L) return(NULL)
  S <- H[ok, ok, drop = FALSE] / outer(dg[ok], dg[ok])
  E <- abs(Hr - t(Hr))[ok, ok, drop = FALSE] / 2 / outer(dg[ok], dg[ok])
  ev <- eigen(S, symmetric = TRUE)
  big <- max(abs(ev$values))
  flat <- abs(ev$values) < nl_flat_tol * big
  if (!any(flat) || all(flat)) return(NULL)
  # a coefficient is named by its projection on the flat subspace, so a
  # direction shared by many coefficients names all of them
  gap <- min(abs(ev$values[!flat]))
  tau <- max(sqrt(nl_flat_tol), 10 * sqrt(sum(E^2)) / gap)
  proj <- sqrt(rowSums(ev$vectors[, flat, drop = FALSE]^2))
  load <- labels[ok][proj > tau]
  # The standard-error check reads the same question off the outer
  # Hessian with a curvature probe this check does not have, and the two
  # must not disagree: at cor(x1, x2) = 1 - 1e-9 this check named a_x1
  # and b_x2 while lm() and the exact Hessian give them 1268, which
  # vcov() printed. So it names only what the
  # check lost as flat.
  if (length(load) && !is.null(fit) &&
        !identical(fit$control$check_se, "ignore")) {
    an <- tryCatch(se_fit_analysis(fit, force = TRUE),
                   error = keep_missing(NULL))
    if (!is.null(an)) {
      lost <- names(an$lost)[an$lost == "flat"]
      load <- load[onames[ok][proj > tau] %in% lost]
    }
  }
  # no projection clears the noise of the differenced Hessian, so this
  # check cannot say which coefficients are flat; it stays silent and
  # the standard-error check names the parameters (the 0.68.0 merge:
  # the ridge a + b + log(c0) printed "The coefficients  of the
  # nonlinear parameter '' ...")
  if (!length(load)) return(NULL)
  pars <- unique(sub("_.*$", "", load))
  msg <- paste0(
    "The coefficients ", paste(load, collapse = ", "),
    " of the nonlinear parameter", if (length(pars) > 1L) "s", " ",
    paste0("'", pars, "'", collapse = ", "), " are not identified: ",
    "at the reported point the likelihood is flat along a combination of ",
    "them (its curvature there is below ", format(nl_flat_tol),
    " of the largest), so the estimates are one point of many and ",
    "their standard errors are not finite. Two parameters that ",
    "enter only through their sum or difference while their ",
    "formulas share terms do this (a + b with a ~ 1 + x and ",
    "b ~ 1 + x). Drop the shared terms from all but one formula, or ",
    "put a prior on one parameter's coefficients, which then alone ",
    "sets the split")
  # the outer names of the coefficients it names, which the
  # standard-error check then does not warn about again (se_explain())
  structure(msg, pars = onames[match(load, labels)])
}

#' @noRd
nl_flat_tol <- 1e-9

#' Does an optimizer failure message read like an undefined objective?
#'
#' The diagnosis is only attached to errors that actually look numerical.
#' Everything raised inside the wrapped expression lands here, including
#' a misspelled optimizer, a custom optimizer that broke its return
#' contract, and errors from user code in a custom family - none of which
#' says anything about the likelihood. Reporting those as an undefined
#' objective sends the user to the wrong remedies and buries the real
#' message under advice.
#'
#' @noRd
fit_numerical_error <- function(msg) {
  # nlminb ("NA/NaN function evaluation"), RTMB ("NA/NaN gradient
  # evaluation") and optim's L-BFGS-B finiteness checks are the
  # vocabulary of an objective that came back undefined
  grepl("NA/NaN|NaN|non-?finite|not finite|infinite|Inf\\b", msg,
        ignore.case = TRUE)
}

#' The error of a nonlinear fit that failed from its default start:
#' how to give starts, and no start of its own.
#'
#' @noRd
nl_start_message <- function(spec, emsg) {
  nlp <- unique(unlist(lapply(spec$responses, function(r) r$nlpars)))
  nlq <- paste0("`", nlp, "`", collapse = ", ")
  # No start is offered. A start found by searching the objective
  # converges at a local maximum as cleanly as at the global one: on a
  # sinusoid, 22 of 30 such fits had code 0, finite standard errors and
  # no warning, 93 to 118 log-likelihood units low
  paste0("The nonlinear fit failed from its default starting values (",
         emsg, "). A nonlinear coefficient starts at 0 unless `start` ",
         "or a located prior places it, and the body is often not defined ",
         "there. frmtmb moves only a body that is defined at 0 and whose ",
         "value the link cannot evaluate, to the response mean. Otherwise ",
         "it offers no start of its own: a start found by search can lead ",
         "to a local maximum, which converges with no warning. ",
         "Give the starts of ", nlq, " in one of two ways. (1) `start = ",
         "list(beta = c(<name> = <value>))`: par_template(formula, data) ",
         "gives the names, and the names go straight back. (2) A normal() ",
         "or student_t() prior with a location, e.g. prior(normal(",
         "<location>, <scale>), nlpar = \"", nlp[1L], "\"): the fit ",
         "starts from the location. Only (1) stops frm() from also trying ",
         "the sign patterns of the body's coefficients")
}

#' Why a failed gaussian REML fit has no maximum, or `NULL`: its weights
#' sum to less than the number of coefficients REML integrates. The
#' criterion holds `-(W - p) log(sigma)`, with `W` the sum of the
#' weights and `p` that number, and its other terms stay bounded as
#' `sigma` grows, so with `W < p` it rises without end.
#'
#' Read only after a failure. A prior or a `se()` term can bound the
#' criterion, and a modeled `sigma` need not reach the limit, so none of
#' these is claimed.
#'
#' @noRd
reml_weights_cause <- function(frame, REML, prior) {
  resps <- frame[["spec"]]$responses
  if (!isTRUE(REML) || !is.null(prior) || length(resps) != 1L ||
        !identical(resps[[1L]]$family[["family"]], "gaussian") ||
        length(frame[["autocor"]])) {
    return(NULL)
  }
  r <- resps[[1L]]$resp_name
  av <- frame[["aterm_values"]][[r]]
  w <- av[["weights"]]
  sig <- frame[["linpreds"]][[linpred_key(r, "sigma")]]
  if (is.null(w) || !is.null(av[["se"]]) || !identical(NCOL(sig[["X"]]), 1L) ||
        !is.null(sig[["Z"]]) || !is.null(sig[["constant"]])) {
    return(NULL)
  }
  W <- sum(w)
  p <- length(frame[["par_template"]][["beta"]])
  if (!(W < p)) return(NULL)
  paste0("The weights sum to ", format(W, digits = 4), ", less than the ", p,
         " coefficients that REML integrates out, so the restricted ",
         "likelihood rises without end as sigma grows and has no maximum. ",
         "Use weights that sum to more than ", p, ", or REML = FALSE")
}

#' Runs the optimizer call and rewrites any failure into a message that
#' names the model and what to try next.
#'
#' Whatever the optimizer throws reaches the user raw otherwise. RTMB's
#' "NA/NaN gradient evaluation" and nlminb's PORT strings name neither
#' the model nor anything to try, and they arrive with the call stack of
#' stats::nlminb, so the user cannot even tell which of their models
#' failed. Wrap the optimizer call once and say both.
#'
#' A nonlinear model gets the sharper advice, because there the cause is
#' nearly always the start: make_start() can only seed intercepts through
#' a family's init_dpars, and a nonlinear mu has no design of its own, so
#' an nl fit begins at zero, where most nonlinear forms are flat,
#' singular, or undefined. `[brms#734 doctrine]`
#'
#' The condition carries a class of its own, `frmtmb_fit_error`, so the
#' autoscale pre-fit (an inner `fit_assembled()` that has already been
#' through here) is rethrown rather than wrapped a second time.
#'
#' @noRd
fit_error_context <- function(spec, start, REML, control, quadrature,
                              prior, expr, frame = NULL) {
  nl <- any(vapply(spec$responses,
                   function(r) length(r$nlpars) > 0L, TRUE))
  nl_start <- nl && is.null(start)
  withCallingHandlers(
    tryCatch(expr, error = function(e) {
      if (inherits(e, "frmtmb_fit_error")) stop(e)
      emsg <- conditionMessage(e)
      numerical <- fit_numerical_error(emsg)
      msg <- if (nl_start && numerical) {
        nl_start_message(spec, emsg)
      } else if (numerical) {
        paste0("The optimizer failed on this model (",
               vb_fit_detail(spec, REML, control, quadrature, prior),
               "): ", emsg, ". ",
               reml_weights_cause(frame, REML, prior) %||%
                 paste0("The likelihood was undefined or unbounded ",
                        "somewhere the optimizer stepped. Refit with ",
                        "verbose = TRUE to see which stage broke, try ",
                        "another optimizer (frmtmb_control(optimizer = ",
                        "\"optim\")), or start the fit nearer the optimum ",
                        "with the `start` argument of frm()"))
      } else {
        # the real message first, then only what is certainly true:
        # which model it came from
        paste0(emsg, " (raised while fitting: ",
               vb_fit_detail(spec, REML, control, quadrature, prior),
               ")")
      }
      frm_stop(msg, call. = FALSE, class = "frmtmb_fit_error")
    }),
    warning = function(w) {
      # nlminb's own "NA/NaN function evaluation" is the optimizer
      # noticing the same undefined objective the error above names;
      # letting both through would report the failure twice
      if (nl_start && grepl("NA/NaN", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

#' What a `start` component name means when a NONLINEAR PARAMETER of
#' the same model carries the same name.
#'
#' `start` and `newparams` are keyed by par-template COMPONENT
#' (`beta`, `betad`, `b`, `theta`, `thetaac`, `thetar`, `miss`), and a
#' nonlinear parameter may be named after any of them and fit
#' perfectly: its coefficients live inside `beta` as `b_(Intercept)`,
#' not in the component called `b`. So `start = list(b = 1)` on such a
#' model sets the RANDOM-EFFECT VECTOR, and reported the length of that
#' vector ("start$b must have length 120") - a message about an object
#' the caller never meant. Neither reading can be dropped, so name both.
#'
#' `arg` is the caller's own spelling, so a `frm_simulate()` message
#' does not answer a `newparams$b` error by talking about `start$b`.
#'
#' @noRd
nl_start_collision_msg <- function(nm, tpl, arg = "start") {
  what <- switch(nm,
    beta = "the fixed-effect coefficients of the location predictors",
    betad = "the coefficients of the distributional parameters",
    b = "the random-effect vector (the conditional modes)",
    theta = "the covariance parameters",
    thetaac = "the autocorrelation parameters",
    thetar = "the residual-correlation parameters",
    miss = "the imputed missing values",
    "a parameter-template component")
  pfx <- paste0(nm, "_")
  own <- character(0)
  for (cp in c("beta", "betad")) {
    cn <- names(tpl[[cp]]) %||% character(0)
    hit <- cn[startsWith(cn, pfx)]
    if (length(hit)) {
      own <- c(own, paste0(cp, " = c(`", hit[1L], "` = ...)"))
      break
    }
  }
  paste0("`", arg, "$", nm, "` sets ", what, ", not the nonlinear ",
         "parameter '", nm, "' of the same name: `", arg, "` is keyed ",
         "by parameter-template component, and a nonlinear parameter's ",
         "coefficients sit INSIDE one of those components",
         if (length(own)) {
           paste0(" - here as ", arg, " = list(", own[1L], ")")
         },
         ". par_template() lists both")
}

#' The response with its primary predictor taken out, by least squares
#' on that predictor's own design matrix.
#'
#' A family whose starting value describes the SHAPE of the residual
#' cannot read that shape off the response. skew_normal()'s alpha is
#' the case: a covariate large enough to dominate the marginal
#' distribution gives the raw response the opposite skew, alpha then
#' starts on the wrong side of zero, and zero is a stationary point
#' with singular information, so the optimizer stops there with a
#' clean convergence code.
#'
#' Least squares, not the model: this runs before any parameter has a
#' value, the answer only has to get a sign right, and a fit is not
#' affordable here. Grouping structure is not removed either, so a
#' random effect's variance stays in the residual; it widens the
#' residual without biasing its third moment.
#'
#' An intercept-only predictor, and anything that does not resolve to a
#' design at all, gives back the RESPONSE rather than the centred
#' response. There is nothing to take out in either case, and an
#' initializer then computes the same floating-point number it computed
#' from `y` before, so a model without a mu covariate does not move at
#' all. Centring moves `sd()` in its last bit on about one sample in a
#' thousand, and a start that moves in its last bit moves every iterate
#' after it.
#'
#' @noRd
mu_residuals <- function(frame, resp, cache = NULL) {
  # linpreds key a response by name on a multivariate model and by
  # position on a univariate one; an environment takes only a string
  key <- as.character(resp)
  if (!is.null(cache) && !is.null(cache[[key]])) return(cache[[key]])
  y <- frame[["y"]][[resp]]
  out <- NULL
  if (is.numeric(y) && is.null(dim(y))) {
    fam <- frame[["spec"]]$responses[[resp]]$family
    prim <- (fam[["primary_dpars"]] %||% "mu")[1L]
    for (l in frame[["linpreds"]]) {
      if (!identical(l[["resp"]], resp) ||
            !identical(l[["dpar"]], prim)) next
      X <- if (is.null(l[["constant"]])) l[["X"]] else NULL
      # offset() is part of the predictor and is not in X, so a model
      # that enters its covariate as an offset kept the covariate's
      # skew in the "residual" and started alpha from the wrong side
      # exactly as the raw response did
      off <- l[["offset"]]
      has_off <- is.numeric(off) && length(off) == length(y) &&
        all(is.finite(off))
      yo <- if (has_off) as.numeric(y) - as.numeric(off) else as.numeric(y)
      if (design_ok(X) && nrow(X) == length(y)) {
        out <- if (!has_off && ncol(X) == 1L &&
                     all(as.numeric(X[, 1L]) == 1)) {
          # an intercept has nothing to take out; see this function's
          # header for why the response and not the centred response
          as.numeric(y)
        } else {
          # qr() pivots, so a rank-deficient design still gives
          # residuals; as.matrix() because a sparse() design is a
          # Matrix, which base::qr() does not take
          tryCatch(as.numeric(base::qr.resid(base::qr(as.matrix(X)), yo)),
                   error = function(e) NULL)
        }
      } else if (has_off) {
        out <- yo                    # an offset with no design of its own
      }
      break
    }
  }
  # nothing resolved to a design, so nothing is taken out and the
  # answer is the response, which is what an initializer saw before
  if (is.null(out) || length(out) != length(y) || anyNA(out)) {
    out <- as.numeric(y)
  }
  if (!is.null(cache)) cache[[key]] <- out
  out
}

#' The cold starting values: the parameter template with each linear
#' predictor's intercept seeded from the family's own initializer, then
#' any nonlinear parameter a prior's location places, then whatever the
#' user gave in `start` written over the result. Component names are
#' checked here, where the error can still name the template.
#'
#' `prior_entries` are the resolved prior entries of the fit; see
#' prior_nl_starts() for why only nonlinear coefficients read them.
#' `announce` is set at the one call site per user-level fit, so the
#' autoscale pre-fit and the recovery restarts do not repeat the
#' message.
#'
#' @noRd
make_start <- function(frame, start, prior_entries = NULL,
                       announce = FALSE, nll = NULL) {
  tpl <- frame[["par_template"]]
  # computed at most once per response, and only for a family that asks
  resid_cache <- new.env(parent = emptyenv())
  # mu at least squares and its scale at the residual spread, where that
  # rule applies (start_ls_plan()); its residuals are the ones an
  # initializer reads, so the design is solved once
  ls_plan <- start_ls_plan(frame)
  for (key in names(ls_plan)) resid_cache[[key]] <- ls_plan[[key]]$resid
  for (lp in frame[["linpreds"]]) {
    if (!is.null(lp[["constant"]])) next   # mapped; keep link(constant)
    if (!is.null(lp[["equate"]])) next     # its target sets the start
    pl <- ls_plan[[as.character(lp[["resp"]])]]
    if (!is.null(pl)) {
      if (identical(lp[["dpar"]], "mu")) {
        tpl[[lp[["par"]]]][lp[["idx"]]] <- pl$beta
        next
      }
      v <- pl$scale[[lp[["dpar"]]]]
      icpt <- match("(Intercept)", colnames(lp[["X"]]))
      if (!is.null(v) && !is.na(icpt)) {
        val <- lp[["link"]]$linkfun(v)
        if (is.finite(val)) {
          tpl[[lp[["par"]]]][lp[["idx"]][icpt]] <- val
          next
        }
      }
    }
    resp <- frame[["spec"]]$responses[[lp[["resp"]]]]
    init_fn <- resp$family[["init_dpars"]][[lp[["dpar"]]]]
    if (is.null(init_fn)) next
    icpt <- match("(Intercept)", colnames(lp[["X"]]))
    # ONLY a dpar that declares a stationary point gets its start
    # spread over a design with no intercept. Every other dpar keeps
    # the old rule, an intercept or nothing, and that restriction is
    # the point: placing a least-squares start for every family read
    # as an improvement and is NOT safe. The value is right on the
    # PREDICTOR scale and can be ruinous on the PARAMETER scale,
    # because nlminb judges its step relative to the parameter. On
    # `ypois ~ 0 + xt` with xt at 1e-6 it starts the coefficient at
    # 1.6e6, nlminb reports X-convergence before moving, and the fit
    # lands 1967 log-likelihood units below glm() without a warning.
    # A safe general version is not written yet.
    st_all <- resp$family[["post"]][["stationary"]]
    declares <- is.list(st_all) && is.list(st_all[[lp[["dpar"]]]])
    if (is.na(icpt) && !declares) next
    raw <- if (length(formals(init_fn)) >= 3L) {
      init_fn(frame[["y"]][[lp[["resp"]]]],
              frame[["aterm_values"]][[lp[["resp"]]]],
              mu_residuals(frame, lp[["resp"]], resid_cache))
    } else {
      init_fn(frame[["y"]][[lp[["resp"]]]],
              frame[["aterm_values"]][[lp[["resp"]]]])
    }
    val <- lp[["link"]]$linkfun(raw)
    b <- if (is.finite(val)) {
      if (is.na(icpt)) predictor_at(lp[["X"]], val) else NULL
    }
    if (!is.null(b)) {
      tpl[[lp[["par"]]]][lp[["idx"]]] <- b
    } else if (is.finite(val)) {
      # the intercept path, byte for byte what it was before this change
      if (!is.na(icpt)) tpl[[lp[["par"]]]][lp[["idx"]][icpt]] <- val
    } else if (announce) {
      # A bounded link sends an init at or past its bound to Inf, and
      # the value used to be dropped without a word: the fit then
      # started from the template default and looked like a slow or
      # failed optimization with nothing pointing at the cause.
      # Announced on the same flag as the prior-start message, so the
      # autoscale pre-fit and the recovery restarts do not repeat it.
      frm_warning("Starting value ", format(raw[1L]), " for ", lp[["dpar"]],
                  " is ", format(val[1L]), " through its ", lp[["link"]]$name,
                  " link, so it was ignored and that intercept starts from ",
                  "zero on the link scale. Give init_dpars a value inside ",
                  "the link's range, or pass start =", call. = FALSE)
    }
  }
  placed <- prior_nl_starts(frame, prior_entries)
  # [[ ]] throughout: $beta would partial-match nothing here today, but
  # the template's component names are a moving set
  for (p in placed) tpl[["beta"]][p$idx] <- p$value
  tpl <- prior_start_inside(tpl, prior_entries, frame)
  # A family whose components cannot be told apart through an intercept
  # spreads their starts itself: an ordinal mixture that shares its
  # thresholds (mixture_ord_start_spread()). Before `start`, which wins.
  for (resp in frame[["spec"]]$responses) {
    sp <- resp$family[["post"]][["start_spread"]]
    if (is.function(sp)) tpl <- sp(frame, resp$resp_name, tpl)
  }
  # the group sds in the response's units; see predictor_units()
  tpl <- unit_theta_start(frame, tpl, predictor_units(
    frame, unlist(lapply(unname(ls_plan), `[[`, "fits"), recursive = FALSE)))
  claimed <- integer(0)
  if (!is.null(start)) {
    nl_named <- unique(unlist(lapply(frame[["spec"]]$responses,
                                     function(r) r$nlpars %||% character(0))))
    # the start check's refit passes a whole template, whose components
    # are meant as components (cert_starts_route())
    if (isTRUE(attr(start, "frmtmb_whole_template"))) nl_named <- character(0)
    for (nm in names(start)) {
      if (!nm %in% names(tpl)) {
        frm_stop("Unknown start component: '", nm, "' (template has: ",
                 paste(names(tpl), collapse = ", "), ")", call. = FALSE)
      }
      if (nm %in% nl_named) {
        # the component reading is the one that applies, but it is not
        # the one the caller is likely to have meant
        msg <- nl_start_collision_msg(nm, tpl)
        tpl[[nm]] <- tryCatch(
          resolve_start_component(tpl[[nm]], start[[nm]], nm),
          # the length and name errors describe the COMPONENT, so on
          # this model they describe the wrong object; carry the
          # collision into the error rather than leaving it to a
          # warning the error would outrun
          error = function(e) {
            frm_stop(conditionMessage(e), ". ", msg, call. = FALSE)
          })
        frm_warning(msg, call. = FALSE)
        next
      }
      tpl[[nm]] <- resolve_start_component(tpl[[nm]], start[[nm]], nm)
    }
    claimed <- start_claimed_idx(frame[["par_template"]][["beta"]],
                                 start[["beta"]], "beta")
  }
  tpl <- nl_domain_start(frame, tpl, c(claimed, unlist(lapply(placed, `[[`,
                                                              "idx"))),
                         announce, nll)
  if (announce && length(placed)) {
    # what `start` set is the user's doing, not the prior's
    kept <- Filter(function(p) !p$idx %in% claimed, placed)
    if (length(kept)) {
      frm_message("Nonlinear starting values placed at the prior locations: ",
                  paste(paste0(names(kept), " = ",
                               vapply(kept, function(p) format(p$value), "")),
                        collapse = ", "),
                  ". Give `start` to choose your own.")
    }
  }
  tpl
}

#' The box the optimizer ran under, over the outer parameter vector.
#'
#' `set_prior(lb = , ub = )` is the ONLY way to put a bound on a frmtmb
#' fit: `frm()` has no `lower` or `upper` argument, and the internal
#' callers that still pass those two through (`frm_allfit()`, `refit()`,
#' `influence()`, the autoscale pre-fit) forward `fit$lower`, which is
#' that same absent value. The prior's box is merged in AFTER `fit$lower`
#' and `fit$upper` are filled, so those slots never hold anything and the
#' resolved box has to come from somewhere else. `fit_assembled()` records
#' it in the cache and this is the one reader.
#'
#' The `resolve_bounds()` fallback below is therefore unreachable today
#' and returns the same open box as the line above it; it is kept because
#' an open box is the safe answer for an object assembled outside
#' `fit_assembled()`, whose cache carries no bounds. Open means nothing is
#' excluded, which leaves the check exactly as diagnostic as it was.
#'
#' @noRd
fit_outer_box <- function(fit) {
  np <- length(fit$opt$par)
  open <- list(lower = rep(-Inf, np), upper = rep(Inf, np))
  if (!np) return(open)
  cached <- if (is.environment(fit$cache)) fit$cache$bounds
  if (!is.null(cached) && length(cached$lower) == np &&
      length(cached$upper) == np) {
    return(cached)
  }
  # an object assembled outside fit_assembled() still gets the caller's
  # bounds, and a fit with no box at all gets an open one, so the check
  # is then no less diagnostic than it was before this function existed
  out <- tryCatch(resolve_bounds(fit, fit$lower, fit$upper),
                  error = function(e) NULL)
  if (is.null(out) || length(out$lower) != np) return(open)
  out
}

#' Which gradient components a bound holds in place, so that they are not
#' evidence about convergence.
#'
#' At a constrained optimum the KKT conditions ask only that the gradient
#' point OUT of the feasible set along a parameter sitting on its bound.
#' Counting such a component as non-convergence warned on correct fits.
#' Constructed (seed 101): on a gaussian
#' fit whose unconstrained slope is 2, under
#' `set_prior("", class = "b", ub = 0.1)`, the constrained optimum IS the
#' bound, the objective rises monotonically away from it at every step
#' tried, and the maximum absolute gradient reads 121. Over 80
#' replicates of that design the old check warned 80 times while the
#' projected gradient never reached `grad_tol`.
#'
#' Whether a parameter is ON its bound is judged relative to the bound's
#' own magnitude, so no absolute step size is assumed.
#'
#' @noRd
grad_bound_active <- function(par, g, bounds) {
  np <- length(par)
  if (!np || length(g) != np) return(logical(np))
  lo <- bounds$lower
  hi <- bounds$upper
  if (length(lo) != np || length(hi) != np) return(logical(np))
  slack <- sqrt(.Machine$double.eps) *
    pmax(1, abs(ifelse(is.finite(lo), lo, 0)),
         abs(ifelse(is.finite(hi), hi, 0)))
  at_lo <- is.finite(lo) & (par - lo) <= slack
  at_hi <- is.finite(hi) & (hi - par) <= slack
  # the objective is a NEGATIVE log likelihood, so the feasible
  # direction out of a lower bound is upward: the bound holds the
  # parameter there exactly when the gradient is positive
  (at_lo & g > 0) | (at_hi & g < 0)
}

#' grad_bound_active(), and also each parameter on its bound that the
#' Newton step over the others, `-H^-1 g` (in the design's coordinates
#' where the Hessian needs them, headroom_reparam_hessian()), would move
#' out of the box. On an ill-conditioned design the gradient's sign does
#' not say whether a bound holds: under an upper bound one standard error
#' below the unconstrained estimate of a degree-7 raw polynomial's top
#' coefficient, the fit at the constrained maximum (7.5e-8 short) had a
#' gradient of +6.6e-4 along it, rounding, and the headroom then counted
#' the step past the bound, 0.524, and warned that the fit was short.
#' `H` is the natural Hessian at `p`;
#' `act0` marks parameters a caller already holds.
#'
#' @noRd
bound_held_by_step <- function(fit, p, g, H, box = fit_outer_box(fit),
                               act0 = FALSE) {
  act <- grad_bound_active(p, g, box) %in% TRUE
  np <- length(p)
  lo <- box$lower
  hi <- box$upper
  if (length(lo) == np && length(hi) == np && is.matrix(H) &&
        all(dim(H) == np)) {
    act <- act & !bound_inside_slack(p, g, H, lo, hi, act)
  }
  act <- act | act0
  if (length(lo) != np || length(hi) != np || !is.matrix(H) ||
        !all(dim(H) == np)) {
    return(act)
  }
  slack <- sqrt(.Machine$double.eps) *
    pmax(1, abs(ifelse(is.finite(lo), lo, 0)),
         abs(ifelse(is.finite(hi), hi, 0)))
  at_lo <- is.finite(lo) & (p - lo) <= slack
  at_hi <- is.finite(hi) & (hi - p) <= slack
  cand <- (at_lo | at_hi) & !act
  free <- which(!act)
  if (!any(cand) || !length(free) || !all(is.finite(g[free])) ||
        !all(is.finite(H[free, free]))) {
    return(act)
  }
  step <- numeric(np)
  h <- if (length(free) >= 2L) {
    tryCatch(headroom_reparam_hessian(fit, H, free),
             error = keep_missing(NULL))
  }
  ch <- if (!is.null(h)) tryCatch(chol(h$H), error = keep_missing(NULL))
  if (!is.null(ch)) {
    gs <- drop(crossprod(h$M, g))
    step <- -drop(h$M %*% backsolve(ch, forwardsolve(t(ch), gs)))
  } else {
    Hf <- H[free, free, drop = FALSE]
    st <- tryCatch(-solve((Hf + t(Hf)) / 2, g[free]),
                   error = keep_missing(NULL))
    if (is.null(st) || !all(is.finite(st))) return(act)
    step[free] <- st
  }
  # a step that stops short of the bound leaves the parameter free: its
  # maximum lies between the two
  act | (cand & ((at_hi & step > 0 & step >= hi - p) |
                   (at_lo & step < 0 & -step >= p - lo)))
}

#' Which of the parameters `act`, on a bound by their position
#' (grad_bound_active()), have their maximum strictly inside it. The
#' slack there is absolute, and a coefficient whose own size is below it,
#' the mean of a rate per unit of an exposure of 1e7, is within it at an
#' interior maximum. Such a parameter stands off the bound, and its
#' Newton step, with the free parameters following, does not reach it.
#' One the bound holds is on it, or its step passes it.
#'
#' @noRd
bound_inside_slack <- function(p, g, H, lo, hi, act) {
  out <- logical(length(p))
  gap <- ifelse(g > 0, p - lo, hi - p)
  free <- which(!act)
  for (j in which(act & is.finite(gap) & gap > 0)) {
    k <- c(j, free)
    # (H^-1)_jj from the unit-diagonal Hessian: the scale that puts the
    # parameter inside the slack is also what makes H's entries unlike
    s <- sqrt(diag(H)[k])
    if (!all(is.finite(s)) || !all(s > 0)) next
    v <- tryCatch(solve(H[k, k, drop = FALSE] / outer(s, s),
                        c(1, numeric(length(free)))),
                  error = keep_missing(NULL))
    if (is.null(v) || !is.finite(v[1L]) || v[1L] <= 0) next
    out[j] <- abs(g[j]) * v[1L] / s[1L]^2 < gap[j]
  }
  out
}

#' How much log likelihood is still on the table where the optimizer
#' stopped: half the Newton decrement over the parameters no bound holds.
#'
#' `0.5 * g' H^-1 g` is the drop one exact Newton step from the stopping
#' point would buy. It answers the question the user has, "is anything
#' left?", in the units the answer matters in, and it is invariant under
#' any reparameterization, including the diagonal rescaling `autoscale`
#' applies, so it does not have to be told which units the gradient is
#' in. Measured against the real shortfall on fits stopped short of
#' their optimum:
#' predicted 7.652e-7 against an actual
#' 7.6516e-7, 1.586e-2 against 1.578e-2, 2.940e-2 against 2.9339e-2,
#' 3.972e-3 against 3.9428e-3 and 1.043 against 1.0422, on GLM, ordinal
#' and Laplace GLMM fits.
#'
#' `NA` when the curvature is unusable: a Hessian that cannot be built,
#' or one that is not positive definite where the optimizer stopped. The
#' caller warns then, which is the direction that keeps the check
#' diagnostic.
#'
#' Only a fit whose projected gradient already tripped `grad_tol` pays
#' for this, so a healthy fit pays nothing. Measured on this box:
#' `he()` where RTMB offers it, otherwise
#' one gradient evaluation per parameter, which is 4 percent of a whole
#' fit at 4 parameters and 73 percent at 63.
#'
#' @noRd
grad_headroom <- function(fit, g, active) {
  p <- fit$opt$par
  np <- length(p)
  free <- which(!active)
  if (!length(free)) return(0)
  # a covariance parameter at its edge is held, and the rest read where a
  # correlation past the clamp is pulled back, as in conv_headroom()
  ec <- headroom_edge_cor(fit, np)
  H <- headroom_pulled_hessian(fit, ec)
  g <- headroom_edge_gradient(fit, g, ec)
  g[active] <- 0
  if (is.null(H)) {
    H <- tryCatch(obj_he_cached(fit$obj, p), error = function(e) NULL)
    # a Gauss-Kronrod tape's he() can be NaN in every entry where its
    # gradient is finite (poisson, sd 2, groups of 3), and the
    # differences below are then the curvature, as fit_outer_hessian()
    # already takes them
    if (!is.null(H) && !all(is.finite(H))) H <- NULL
  }
  u1 <- is.null(fit$par_units) || all(fit$par_units == 1)
  if (is.null(H) || !identical(dim(H), c(np, np))) {
    # in natural units the same differences as optimHess() below, step
    # for step (fd_hessian()), which the SE check reads again; under
    # autoscale only the ones conv_headroom() already took here, so that
    # a fit nlminb called converged keeps its own
    H <- fit_outer_hessian_at(fit, p, kept_only = !u1)
  }
  if (is.null(H) || !identical(dim(H), c(np, np))) {
    # he() is not implemented for a Laplace objective, so the Hessian of
    # the marginal comes from differencing its gradient, with the steps
    # fit_outer_hessian() takes (outer_fd_steps(); optimHess()'s own
    # wherever no column is wider than one unit). optimHess()'s absolute
    # 1e-3 on the slope of `x + 1e5` moved the predictor by 100, the
    # Hessian was not finite, and an autoscaled fit at the maximum warned
    # that its curvature was unusable, with every standard error NaN
    H <- tryCatch(
      fd_hessian(p, function(q) drop(fit$obj$gr(q)),
                 eps = outer_fd_steps(fit$frame, names(p)))$H,
      error = function(e) NULL)
    # the differences leave the tape's last evaluation at a PERTURBED point,
    # and on a Laplace objective that is a displaced inner solve. Nothing
    # downstream should read it, but diagnose_flat() has the same pattern
    # and fit_end_checks() runs after this, so put the tape back where the
    # optimizer left it for one gradient evaluation.
    try(fit$obj$gr(p), silent = TRUE)
  }
  if (is.null(H) || !identical(dim(H), c(np, np))) return(NA_real_)
  H <- (H + t(H)) / 2
  tol <- fit$control$grad_tol %||% 1e-3
  u <- rep_len(fit$par_units %||% 1, np)
  active <- bound_held_by_step(fit, p, g, H, act0 = active) |
    headroom_edge(fit, H, ec)
  free <- which(!active)
  if (!length(free)) return(0)
  dr <- headroom_drop_rows(fit, H, g, u, tol)
  free <- setdiff(free, which(dr))
  extra <- attr(dr, "gain")
  if (!length(free)) return(extra)
  if (anyNA(H[free, free])) return(NA_real_)
  # On an ill-conditioned fixed design the natural Hessian has no digits
  # along its weakest direction: at the maximum of a degree-7 raw
  # polynomial with (1 | g) under bernoulli its Cholesky factor gave a
  # headroom above grad_tol and the fit warned of a large gradient.
  # In the design's coordinates (reparam_basis()) the
  # Newton step is measured exactly as the standard errors are.
  if (length(free) >= 2L) {
    h <- headroom_reparam_hessian(fit, H, free)
    ch <- if (!is.null(h)) tryCatch(chol(h$H), error = function(e) NULL)
    if (!is.null(ch)) {
      pred <- 0.5 * sum(backsolve(ch, drop(crossprod(h$M, g)),
                                  transpose = TRUE)^2)
      return(extra + headroom_checked(fit, p, g, h$H, h$M, pred, tol))
    }
  }
  Hf <- H[free, free, drop = FALSE]
  ch <- tryCatch(chol(Hf), error = function(e) NULL)
  pred <- if (is.null(ch)) NA_real_ else {
    0.5 * sum(backsolve(ch, g[free], transpose = TRUE)^2)
  }
  extra + headroom_checked(fit, p, g, Hf, diag(1, np)[, free, drop = FALSE],
                           pred, tol)
}

#' The headroom a caller reports: the quadratic model's prediction `pred`.
#' Where that is above `tol`, or there is none (a Hessian that is not
#' positive definite), and the standard-error check's Rayleigh-Ritz step
#' measured a direction flat on the ridge's floor (se_ridge_ritz()), or a
#' design makes one exactly flat (headroom_ritz_flat()), the
#' quadratic model is taken over the other directions and the objective
#' is asked along the flat ones (headroom_off_flat()); that answer is
#' kept when it is at most `tol`.
#'
#' The quadratic model is wrong along a ridge the likelihood is flat on:
#' on test-se-tier.R's c0 + exp(a)^k every one of 41 draws a few ulps
#' apart ends at the same log-likelihood to 1e-8, and 9 of them warned
#' that a Newton step would gain more than grad_tol, or that the
#' curvature was unusable, because the ridge is curved, so the gradient
#' across it reads as a gain along it. Those fits then kept sdreport()'s
#' standard errors of the stop, a_(Intercept)'s among them, while the
#' other 32 lost it.
#'
#' Nothing but a measured flat direction lets the objective overrule the
#' prediction. A first version took the best of a few straight probes in
#' place of any prediction above `tol`, and on a curved valley (y = A
#' exp(B x), x on `[30, 31]` or `[100, 101]`) it called stops 0.003 to 10.5
#' short the maximum, three of them with the code-8 message.
#'
#' @noRd
headroom_checked <- function(fit, p, g, Hq, M, pred, tol) {
  if (isTRUE(pred <= tol)) return(pred)
  N <- headroom_ritz_flat(fit)
  if (!NCOL(N)) return(pred)
  r <- tryCatch(headroom_off_flat(fit, p, g, Hq, M, N, tol),
                error = keep_missing(NA_real_))
  if (isTRUE(r <= tol)) r else pred
}

#' The directions known to be flat (natural units, one column each): those
#' the standard-error check's Rayleigh-Ritz step measured flat on a
#' ridge's floor (`ritz_flat` of se_tier3(), from the fit's own analysis,
#' built here when it is not yet; se_check() reuses it), and those a design
#' makes exactly flat (se_design_null(): an alias, a mo() simplex split by
#' a category no row is in). The finite-difference eigenvalues along the
#' second kind are noise of either sign: on test-mo-coding.R's gap fit
#' (seed 23) -4.1e-6 and -5.9e-6 against a largest of 3.4, the gradient
#' along them 1e-11, and the quadratic model called the curvature
#' unusable. NULL when there is none, or under `check_se = "ignore"`,
#' where the check is not asked.
#'
#' @noRd
headroom_ritz_flat <- function(fit) {
  if (identical(fit$control$check_se, "ignore") ||
        !is.environment(fit$cache)) {
    return(NULL)
  }
  np <- length(fit$opt$par)
  an <- tryCatch(se_fit_analysis(fit, force = TRUE),
                 error = keep_missing(NULL))
  N <- an$ritz_flat
  if (!(is.matrix(N) && NROW(N) == np)) N <- matrix(0, np, 0L)
  # A design null is flat in the likelihood only: a prior with a density
  # curves the objective along it, and straight probes of at most 10
  # unit-diagonal lengths fall short of a weak one's quadratic. On y ~ x
  # + s(x) (s(x).fx1 is x's alias) under normal(0, 1e4) on both, stops
  # 0.00117 to 11.7 short along the null were called the maximum.
  # So it
  # is taken only where the objective has no such prior; elsewhere the
  # quadratic model, which has the prior's curvature exactly, decides
  if (!isTRUE(tryCatch(fit_prior_density(fit), error = function(e) TRUE))) {
    Nd <- tryCatch(se_design_null(fit), error = keep_missing(NULL))
    if (is.matrix(Nd) && NROW(Nd) == np) N <- cbind(N, Nd)
  }
  # and the split of two group terms on the same columns, which is none
  # under a prior on their covariances (re_alias_pairs())
  al <- tryCatch(re_alias_outer(fit), error = keep_missing(NULL))
  if (is.matrix(al) && NROW(al) == np) N <- cbind(N, al)
  if (NCOL(N)) N
}

#' The headroom with the directions `N` (natural units, one per column)
#' that the Rayleigh-Ritz step measured flat taken out: the quadratic
#' model's Newton gain over the rest of `Hq` (the Hessian in coordinates
#' `q`, `p = p0 + M q`), plus what the objective gains along each flat
#' direction, both ways, at unit-diagonal lengths of 1e-4 to 10. NA when
#' the rest curves downward beyond `se_flat_tol` of its largest
#' eigenvalue, when a direction it does not curve along carries more than
#' `tol` by its gradient, or when the objective is not finite at `p`.
#'
#' The objective is asked only along a direction measured flat on the
#' floor, where a straight step cannot miss a valley the quadratic model
#' sees; every other direction is the quadratic model's.
#'
#' @noRd
headroom_off_flat <- function(fit, p, g, Hq, M, N, tol) {
  gq <- drop(crossprod(M, g))
  if (!all(is.finite(gq)) || !all(is.finite(Hq))) return(NA_real_)
  Nq <- qr.solve(M, N)
  D <- sqrt(abs(diag(Hq)))
  D[!(D > 0)] <- 1
  qw <- qr(Nq * D)
  W <- qr.Q(qw)[, seq_len(qw$rank), drop = FALSE]
  if (!NCOL(W)) return(NA_real_)
  k <- NROW(Hq)
  P <- diag(1, k) - tcrossprod(W)
  S <- P %*% (Hq / outer(D, D)) %*% P
  S <- (S + t(S)) / 2
  gs <- drop(P %*% (gq / D))
  e <- eigen(S, symmetric = TRUE)
  big <- max(abs(e$values))
  bound <- se_flat_tol * big
  if (any(e$values < -bound)) return(NA_real_)
  gv <- drop(crossprod(e$vectors, gs))
  cv <- e$values > bound
  fb <- gv[!cv]^2 / (2 * bound)
  if (any(fb > tol)) return(NA_real_)
  gain <- 0.5 * sum(gv[cv]^2 / e$values[cv])
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit({
    obj_state_restore(obj, saved)
    try(obj$gr(p), silent = TRUE)
  }, add = TRUE)
  f <- function(x) {
    tryCatch(as.numeric(se_quiet(obj$fn(x))), error = function(e) NA_real_)
  }
  # a probe stays inside the box the optimizer ran in
  box <- tryCatch(fit_outer_box(fit), error = keep_missing(NULL))
  lo <- rep_len(box$lower %||% -Inf, length(p))
  hi <- rep_len(box$upper %||% Inf, length(p))
  f0 <- f(p)
  if (!is.finite(f0)) return(NA_real_)
  fx <- numeric(0)
  for (j in seq_len(NCOL(W))) {
    dn <- drop(M %*% (W[, j] / D))
    for (a in c(-1, 1) %o% 10^(-4:1)) {
      fx <- c(fx, f(pmin(pmax(p + a * dn, lo), hi)))
    }
  }
  structure(gain + max(0, f0 - min(c(f0, fx[is.finite(fx)]))),
            flat_bound = sum(fb))
}

#' How much log-likelihood a Newton step from the stop of a fit that did
#' not report convergence would gain, over the parameters no bound holds:
#' this decides whether the stop is the maximum (check_convergence()).
#' Every such fit pays for one Hessian; a fit that converged does not.
#'
#' Unlike grad_headroom(), a direction the likelihood is flat along does
#' not make the answer unusable: an exact alias leaves the Hessian
#' singular at every point, the maximum included, and the SE check names
#' it either way. The step is taken over the other directions, and a
#' flat one counts only through what it could gain (newton_room()). On
#' an ill-conditioned design the Hessian is taken in the design's
#' coordinates, as the standard errors are (hess_needs_reparam()).
#' `NA` when there is no usable Hessian or it curves upward somewhere.
#'
#' @noRd
conv_headroom <- function(fit, g) {
  p <- fit$opt$par
  np <- length(p)
  if (!np || length(g) != np || !all(is.finite(g))) return(NA_real_)
  act <- grad_bound_active(p, g, fit_outer_box(fit)) %in% TRUE
  free <- which(!act)
  if (!length(free)) return(0)
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  u <- rep_len(fit$par_units %||% 1, np)
  # a correlation run past the clamp is held, and the rest of the Hessian
  # read where it is pulled back, as the standard-error check reads it
  # (cov_from_hessian())
  ec <- headroom_edge_cor(fit, np)
  H <- headroom_pulled_hessian(fit, ec)
  g <- headroom_edge_gradient(fit, g, ec)
  # with random effects, fit_outer_hessian()'s differences, which
  # grad_headroom() and the SE check read again at this point
  if (is.null(H) && length(obj$env$random)) H <- fit_outer_hessian_at(fit, p)
  if (is.null(H)) {
    H <- tryCatch(if (length(obj$env$random)) {
      stats::optimHess(p, function(q) as.numeric(obj$fn(q)),
                       function(q) drop(obj$gr(q)),
                       control = list(parscale = u))
    } else {
      obj_he_cached(obj, p)
    }, error = function(e) NULL)
    # a Gauss-Kronrod tape's he() can be NaN where its gradient is finite
    # (grad_headroom())
    if (is.matrix(H) && !all(is.finite(H))) {
      H <- fit_outer_hessian_at(fit, p) %||% H
    }
  }
  if (!is.matrix(H) || !all(dim(H) == np)) return(NA_real_)
  H <- (H + t(H)) / 2
  # a parameter on its bound that the Newton step would push out is
  # held, whatever its gradient's sign (bound_held_by_step())
  act <- bound_held_by_step(fit, p, g, H)
  # and so is a covariance parameter at the edge of its range, as the
  # standard-error check holds it (cov_from_hessian()): a correlation run
  # past the clamp, or a log sd the likelihood ignores below its estimate.
  # Its row is noise, and nothing is gained along it. On brms's fixture 1
  # a correlation at -1 (its parameter at -723) left the curvature
  # unusable, so the fit was called short and every standard error was
  # NaN, sigma's included
  act <- act | headroom_edge(fit, H, ec)
  free <- which(!act)
  if (!length(free)) return(0)
  tol <- fit$control$grad_tol %||% 1e-3
  dr <- headroom_drop_rows(fit, H, g, u, tol)
  free <- setdiff(free, which(dr))
  extra <- attr(dr, "gain")
  if (!length(free)) return(extra)
  if (!all(is.finite(H[free, free]))) return(NA_real_)
  if (length(free) >= 2L) {
    h <- headroom_reparam_hessian(fit, H, free)
    if (!is.null(h)) {
      gq <- drop(crossprod(h$M, g))
      return(extra + headroom_checked(fit, p, g, h$H, h$M,
                                      newton_room(h$H, gq, tol), tol))
    }
  }
  Hf <- H[free, free, drop = FALSE]
  extra + headroom_checked(fit, p, g, Hf, diag(1, np)[, free, drop = FALSE],
                           newton_room(Hf, g[free], tol), tol)
}

#' The covariance parameters at the edge of their range that the
#' standard-error check holds (se_edge_cor(), se_edge_sd()), as a logical
#' vector over the outer parameters; `ec` is headroom_edge_cor()'s
#' answer. Not asked under importance sampling, where the check gives no
#' boundary verdict.
#'
#' @noRd
headroom_edge <- function(fit, H, ec = headroom_edge_cor(fit, NROW(H))) {
  np <- NROW(H)
  out <- logical(np)
  if (!is.null(fit$importance)) return(out)
  es <- tryCatch(se_edge_sd(fit, H), error = keep_missing(out))
  if (length(ec) != np) ec <- out
  if (length(es) != np) es <- out
  as.vector(ec) | es
}

#' se_edge_cor() for the headroom, with its `scale` attribute, or all
#' FALSE under quadrature or importance sampling.
#'
#' @noRd
headroom_edge_cor <- function(fit, np) {
  out <- logical(np)
  if (isTRUE(fit$quadrature) || !is.null(fit$importance)) return(out)
  ec <- tryCatch(se_edge_cor(fit, np), error = keep_missing(out))
  if (length(ec) != np) out else ec
}

#' The outer Hessian with the correlations `ec` marks pulled back
#' (fit_outer_hessian(pull = )), symmetrized, or NULL when none is marked
#' or it cannot be built.
#'
#' @noRd
headroom_pulled_hessian <- function(fit, ec) {
  np <- length(fit$opt$par)
  if (!any(ec)) return(NULL)
  H <- tryCatch(fit_outer_hessian(fit, pull = ec)$H,
                error = keep_missing(NULL))
  if (!is.matrix(H) || !all(dim(H) == np)) return(NULL)
  (H + t(H)) / 2
}

#' The outer gradient `g` with the correlations `ec` marks (at their
#' edge, headroom_edge_cor()) moved back to `headroom_edge_theta`, for a
#' Newton step whose Hessian is read with them pulled back too. `g` itself
#' when none is marked, when none lies further out than that, or when the
#' gradient there is not finite.
#'
#' Read at the stop, the gradient of the block's log sds is rounding: the
#' covariance is singular to within `1 / t^2`, and at t = 7800 the two
#' gradients read 5.4 and -5.4. Against the curvature at the clamp that
#' is a gain of 0.083, and the fit warned that it was short, where it was
#' 1.4e-6 below the limit.
#'
#' @noRd
headroom_edge_gradient <- function(fit, g, ec) {
  if (!any(ec)) return(g)
  p <- fit$opt$par
  big <- abs(p)
  # a row of a wider block moves along itself, by its largest entry
  sc <- attr(ec, "scale")
  row <- if (length(sc) == length(p)) ec & sc != 1 else logical(length(p))
  # where its curvature is read, times headroom_edge_row
  big[row] <- headroom_edge_theta / (headroom_edge_row * sc[row])
  far <- as.vector(ec) & big > headroom_edge_theta
  if (!any(far)) return(g)
  q <- p
  q[far] <- p[far] * headroom_edge_theta / big[far]
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  gq <- tryCatch(as.numeric(fit_outer_gr(fit, q)), error = keep_missing(NULL))
  if (length(gq) != length(g) || !all(is.finite(gq))) return(g)
  g[] <- gq
  g
}

#' Where headroom_edge_gradient() reads the gradient. Further out the
#' rounding grows with the square of the parameter; nearer, the limit's
#' own pull on the sds shows, which falls with its square. Over 100 fits
#' at a correlation limit (binomial, poisson and gaussian, 25 and 250
#' groups) the gain at the stop read at most 2.9e-6 here, 1e-5 at the
#' clamp (70.7) and 1.5e-5 at 2000, and stops moved short by 3e-5 to 0.1
#' read a gain within 10 percent of that.
#'
#' @noRd
headroom_edge_theta <- 500

#' How many times further out than its curvature a row of a wider block is
#' read for its gradient (headroom_edge_gradient()). Another row of the
#' block at 10 to 15 multiplies the rounding: read at the stop, 337, the
#' gain was 5.0e-5 at a maximum.
#'
#' @noRd
headroom_edge_row <- 3

#' Rows of a natural Hessian `H` that the Newton steps leave where they
#' are: the row is one tier 3 empties (`se_empty_row`, in the
#' optimizer's units `u`) or is not finite (taken out one at a time, the
#' worst first, as tier 3 does), and the gradient along it is small
#' (`(g u)^2 / (2 se_empty_row) <= tol`). That bound is not a bound on
#' what a step along the row gains: an empty row can curve by far less
#' than `se_empty_row`. So a
#' verdict about the maximum reads headroom_drop_rows(), which asks the
#' likelihood itself.
#'
#' @noRd
headroom_flat_rows <- function(H, g, u, tol) {
  np <- NROW(H)
  bad <- logical(np)
  repeat {
    f <- which(!bad)
    nbad <- rowSums(!is.finite(H[f, f, drop = FALSE]))
    if (!length(f) || !any(nbad > 0)) break
    bad[f[which.max(nbad)]] <- TRUE
  }
  Hu <- abs(H * outer(u, u))
  Hu[!is.finite(Hu)] <- 0
  rmax <- apply(Hu, 1L, max)
  small <- is.finite(g) & (g * u)^2 / (2 * se_empty_row) <= tol
  (bad | rmax <= se_empty_row) & small
}

#' The rows of headroom_flat_rows() that the headroom of
#' conv_headroom() and grad_headroom() leaves out of its Hessian: only
#' log standard deviations, whose larger values the SE check's upward
#' probe asks the likelihood about, the rest held (se_sd_gain_up()).
#' What that probe gains is added to the headroom (attribute `gain`),
#' so a stop short along the sd is called short, by at least that much.
#' Every other such row stays, and its curvature, which is unusable,
#' says so.
#'
#' A log sd run to zero at the maximum is left out: on a degree-6 raw
#' polynomial with `(1 | g)` and no group effect the Newton steps
#' reached lm()'s maximum to 6.4e-9, but the sd's row left the Hessian
#' without a Cholesky factor, so the fit warned that it "may not have
#' converged" and every standard error was NaN.
#' A log sd held near zero short of an interior maximum is not:
#' `y ~ x + (1 | g)` with a true sd of 0.5, started at log sd -15 with
#' three iterations, stopped 92 and 139 below the maximum with the sd's
#' row empty and its gradient 5.6e-10, and the warning called the stop
#' the maximum.
#'
#' @noRd
headroom_drop_rows <- function(fit, H, g, u, tol) {
  out <- structure(logical(length(g)), gain = 0)
  fr <- headroom_flat_rows(H, g, u, tol)
  if (!any(fr)) return(out)
  th <- fit$estimates[["theta"]]
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  if (!length(th) || length(thpos) != length(th) ||
        length(om$comp) != length(g)) {
    return(out)
  }
  sd_i <- tryCatch(unique(log_sd_theta_index(fit)),
                   error = keep_missing(integer(0)))
  extra <- 0
  for (k in sd_i) {
    j <- thpos[k]
    if (!fr[j]) next
    gain <- tryCatch(as.numeric(se_sd_gain_up(fit, k)),
                     error = keep_missing(NA_real_))
    if (!is.finite(gain)) next
    out[j] <- TRUE
    extra <- extra + max(gain, 0)
  }
  attr(out, "gain") <- extra
  out
}

#' The Hessian in the design's coordinates over the parameters `free`,
#' for the headroom of conv_headroom() and grad_headroom(), when the
#' natural one over `free` needs them (hess_needs_reparam()) or a
#' covariance block does (outer_re_basis()). NULL otherwise. A
#' parameter left out of `free` (a bound holds it, or its row is empty)
#' is left out of its design's block (reparam_basis()).
#'
#' @noRd
headroom_reparam_hessian <- function(fit, H, free) {
  p <- fit$opt$par
  np <- length(p)
  # a covariance block ill-conditioned in the user's parameterization
  # (outer_re_basis()) is read along its centered coordinates whatever
  # the natural Hessian's condition: at a year's maximum the natural one
  # gave a Newton gain of noise and the fit warned of its gradient
  if (is.null(outer_re_basis(fit)) &&
        !hess_needs_reparam(H[free, free, drop = FALSE])) {
    return(NULL)
  }
  out <- setdiff(seq_len(np), free)
  M <- tryCatch(reparam_basis(fit$frame, names(p), est = fit$estimates,
                              drop = out),
                error = keep_missing(NULL))
  if (is.null(M) || !all(dim(M) == np)) return(NULL)
  if (length(intersect(out, attr(M, "pos")))) return(NULL)
  if (length(out)) M <- reparam_cols(M, free)
  # a covariance block far out is differenced along its exact map
  h <- outer_re_hessian(fit, p, free, M) %||%
    reparam_hessian_refined(fit$obj, p, M)
  if (is.null(h) || !all(is.finite(h$H))) return(NULL)
  h
}

#' `g' H^+ g / 2` over the directions of `H` (at unit diagonal) above
#' `se_flat_tol` of its largest curvature. Along a flatter direction the
#' step could gain as much as its gradient squared over twice that
#' bound; when that is more than `tol` the gain is not known and the
#' answer is `NA`, as it is when `H` curves upward beyond the same bound.
#' What those flatter directions could gain at most is attribute
#' `flat_bound`: the code-8 message reads it (check_convergence()), since
#' a weak prior's curvature along an alias, 1e-8 of the largest, is below
#' that bound, and a stop 0.0187 short along it read a gain of 0.
#'
#' @noRd
newton_room <- function(H, g, tol) {
  D <- sqrt(abs(diag(H)))
  if (!length(D) || !all(D > 0)) return(NA_real_)
  e <- eigen(H / outer(D, D), symmetric = TRUE)
  big <- max(abs(e$values))
  bound <- se_flat_tol * big
  if (any(e$values < -bound)) return(NA_real_)
  gs <- drop(crossprod(e$vectors, g / D))
  flat <- e$values <= bound
  fb <- gs[flat]^2 / (2 * bound)
  if (any(fb > tol)) return(NA_real_)
  structure(0.5 * sum(gs[!flat]^2 / e$values[!flat]), flat_bound = sum(fb))
}

#' The Newton gain at or below which a stop with a non-zero code is
#' reported as converged at the maximum (check_convergence()), when
#' every standard error is finite and nothing else warned. The bound was
#' measured on nlminb's "false convergence (8)", and it holds for any
#' code: the code is the optimizer's stopping rule (a cap on evaluations,
#' a relative-change test), and what the fit asks is where it stopped,
#' which the gain measures whatever the rule was.
#'
#' The gain is the shortfall: on code-8 stops forced short (nlminb's
#' `xf.tol` made coarse) it matched the distance below the default fit to
#' three digits from 3.6e-6 to 1e-4, and within a factor of 0.86 to 1.64
#' on the 80 stops short by more than 2e-5, every one of which keeps its
#' warning. So the bound is
#' the shortfall a code-8 stop may have and not warn, and it must clear
#' what rounding alone reads at the maximum: on the 109 code-8 stops of
#' the shifted-column battery, all at the maximum (6.1e-6 below to 2.3e-5
#' above the centered fit), the gain was 2.4e-11 to 9.92e-6.
#' Twice that largest reading leaves a margin for
#' another platform's rounding; a proposed 1e-5 sits within 1 percent of
#' the largest reading.
#'
#' @noRd
conv_at_max_tol <- 2e-5

#' Does the standard-error check give every outer parameter a finite
#' standard error? Read from the sdreport() taken at the fit (`se =
#' TRUE`), else from the check's own analysis, which is built here if it
#' is not yet (se_check() then reuses it). Under `check_se = "ignore"`
#' the question is not asked, and the answer is no.
#'
#' @noRd
conv_se_all_finite <- function(fit, control) {
  if (identical(control$check_se, "ignore") || !is.environment(fit$cache)) {
    return(FALSE)
  }
  sdr <- fit$cache$sdr
  if (!is.null(sdr)) {
    V <- sdr$cov.fixed
    return(!length(sdr$se_lost) && is.matrix(V) &&
             all(is.finite(diag(V))) && all(diag(V) > 0))
  }
  an <- tryCatch(se_fit_analysis(fit, force = TRUE),
                 error = keep_missing(NULL))
  !is.null(an) && !length(an$lost)
}

#' Are the standard errors the check loses at a stop all boundary ones?
#' Asked where a Newton step over the other parameters gains at most
#' `conv_at_max_tol` (conv_headroom() holds a parameter at its edge), it
#' makes the stop a boundary stop as se_boundary_stop() does, whose own
#' test reads the gradient: on a year column beside a block of zeros the
#' slope's gradient was 0.0075 to 0.011 at the maximum, by rounding,
#' where the step gained 2e-8, and the code decided which fits warned.
#'
#' @noRd
conv_se_boundary_only <- function(fit, control) {
  if (identical(control$check_se, "ignore") || !is.environment(fit$cache)) {
    return(FALSE)
  }
  an <- tryCatch(se_fit_analysis(fit, force = TRUE),
                 error = keep_missing(NULL))
  if (!length(an$lost) || !all(an$lost == "boundary")) return(FALSE)
  se_boundary_stop_set(fit)
  TRUE
}

#' The clause the "did not report convergence" warning ends with: what a
#' Newton step from the stop gains (conv_headroom()) and what that
#' makes of the standard errors, which the check judges either way.
#'
#' @noRd
conv_headroom_clause <- function(room, tol) {
  if (!is.finite(room)) {
    return(paste0(". The curvature at the stop is unusable, so whether ",
                  "it is the maximum could not be measured; the standard ",
                  "errors are those of the stop"))
  }
  # The warning is raised only where the stop is not certified (a stop
  # measured at the maximum says nothing), so it never claims the
  # maximum: it says what was measured
  if (room <= tol) {
    return(paste0(". A Newton step from the stop gains ",
                  format(room, digits = 3), " in log-likelihood, within ",
                  "frmtmb_control(grad_tol = ", format(tol, digits = 3),
                  "), so the standard errors are judged as for a ",
                  "converged fit; the stop is not measured to be the ",
                  "maximum, which needs a gain of at most ",
                  format(min(conv_at_max_tol, tol), digits = 3),
                  ", no other verdict and every standard error finite"))
  }
  paste0(". A Newton step from the stop would still gain ",
         format(room, digits = 3), " in log-likelihood, so the estimates ",
         "and their standard errors are those of a point short of the ",
         "maximum")
}


#' The gradient verdict one fit raises once: what the largest component
#' is, which components a bound holds, what the largest component no
#' bound holds is, how much log likelihood a Newton step would still
#' buy, and whether that is worth warning about.
#'
#' Two readings of `grad_tol`, in this order, because they cost
#' different amounts. The projected gradient is free, and it is a
#' trip-wire only: it can never warn on its own. The headroom costs a
#' Hessian and is what decides. Measured over 720 correct fits on nine
#' designs at four sample sizes: the
#' gradient alone warned on 289 of them, the projected gradient on 251,
#' and the headroom on none.
#'
#' The trip-wire keeps one gap the absolute gradient already had: a
#' direction flat enough to hide real headroom behind a small gradient
#' is not looked at. `autoscale_small_sd`'s comment records the same gap
#' from the other side, and the autoscale default is what closes it.
#'
#' Cached, so `diagnose()` right after a fit does not build the Hessian
#' a second time.
#'
#' @noRd
grad_verdict <- function(fit, g = NULL, control = fit$control) {
  p <- fit$opt$par
  tol <- control$grad_tol %||% 1e-3
  out <- list(gmax = NA_real_, gmax_par = NA_character_, proj = NA_real_,
              proj_par = NA_character_, bound_held = character(0),
              headroom = NA_real_, warn = FALSE, tol = tol)
  if (!length(p)) return(out)
  cached <- if (is.environment(fit$cache)) fit$cache$grad_verdict
  if (!is.null(cached) && identical(cached$tol, tol)) return(cached)
  if (is.null(g)) g <- try(fit_outer_gr(fit, p), silent = TRUE)
  if (inherits(g, "try-error") || length(g) != length(p) || anyNA(g)) {
    return(out)
  }
  # under autoscale the gradient is judged in the same natural units the
  # optimizer used (a 1e6-scale column bounds its coefficient's absolute
  # gradient near machine noise times 1e6)
  gu <- g * (fit$par_units %||% 1)
  act <- grad_bound_active(p, g, fit_outer_box(fit))
  nm <- outer_par_names(fit)
  out$gmax <- max(abs(gu))
  out$gmax_par <- nm[which.max(abs(gu))]
  gp <- gu
  gp[act] <- 0
  out$proj <- max(abs(gp))
  # the parameter the verdict is ABOUT. `gmax_par` is the argmax of the
  # raw gradient, which on a bounded fit is the one parameter the
  # projection removed, so a report that named only that named the wrong
  # one
  out$proj_par <- if (all(act)) NA_character_ else nm[which.max(abs(gp))]
  out$bound_held <- nm[act]
  if (out$proj > tol) {
    gfree <- g
    gfree[act] <- 0
    out$headroom <- grad_headroom(fit, gfree, act)
    out$warn <- !is.finite(out$headroom) || out$headroom > tol
  }
  if (is.environment(fit$cache)) fit$cache$grad_verdict <- out
  out
}

#' The sentence the gradient verdict warns with.
#'
#' The opening phrase "Large maximum absolute gradient" is kept verbatim,
#' because `tests/testthat/helper-fuzz.R`'s `FUZZ_NONCONVERGENCE` greps
#' for it to decide whether a fuzz invariant was measured on a fit that
#' warned, and muting the wrong invariants is how that harness has gone
#' wrong before. Checked before touching it: that one line, this file and
#' `test-grad-verdict.R` are the only matches in `R/`, `tests/` and every
#' extension's tests and sources.
#'
#' The NUMBER after it is now the maximum absolute gradient, which is
#' what the phrase says. It used to be the projected gradient, so on a
#' fit with a bound holding a component the sentence named one quantity
#' and printed another: 52.5 where the maximum was 5971.25.
#' The projected gradient, the
#' parameter it belongs to and the headroom follow in their own clauses,
#' so every number the verdict used is on the page. The old sentence
#' deferred to `diagnose()` for "the offending parameter" and
#' `diagnose()` named the argmax of the RAW gradient, which on a bounded
#' fit is the one parameter the verdict deliberately excluded.
#'
#' @noRd
grad_warning_msg <- function(v) {
  at <- function(nm) if (is.na(nm) || !nzchar(nm)) "" else paste0(" at ", nm)
  held <- if (length(v$bound_held)) {
    one <- length(v$bound_held) == 1L
    paste0(", of which ", length(v$bound_held),
           if (one) " component is" else " components are",
           " held by a bound (", paste(v$bound_held, collapse = ", "),
           "), leaving ", format(v$proj, digits = 3), at(v$proj_par),
           " as the largest no bound holds")
  } else ""
  paste0("Large maximum absolute gradient at the optimum (",
         format(v$gmax, digits = 3), at(v$gmax_par), ")", held, ": ",
         if (is.finite(v$headroom)) {
           paste0("one Newton step over the parameters no bound holds ",
                  "would still gain ", format(v$headroom, digits = 3),
                  " in log-likelihood, more than frmtmb_control(grad_tol",
                  " = ", format(v$tol, digits = 3), ")")
         } else {
           paste0("the curvature there is unusable, so how much ",
                  "log-likelihood is left could not be measured")
         },
         ". The fit may not have converged. diagnose() reports all three ",
         "numbers; see the 'Convergence problems' section of ",
         "vignette('diagnostics') for the remedies")
}

#' The post-fit verdict: the optimizer status, the maximum absolute
#' gradient, and, when a report is already there, the Hessian and the
#' standard errors. Each failure is a separate warning, so
#' `suppressWarnings()` silences them and the fit is still returned.
#'
#' @noRd
check_convergence <- function(fit, control) {
  # collected first, warned second, so the verbose summary line can
  # report how many diagnostics the fit raised
  msgs <- character(0)
  # the parameters a verdict names, by its reason
  pars <- list()
  # whether a stop nlminb did not call converged was measured to be the
  # maximum (below)
  at_max <- FALSE
  # a stop with a non-zero code measured to be the maximum to
  # conv_at_max_tol, and its warning, held until the other verdicts are in
  max_8 <- FALSE
  code_msg <- NULL
  # Separation sends the optimizer toward infinity, so where it stops,
  # and with which code, is a platform's rounding: it is named whatever
  # the code, and in place of the optimizer's own verdict, which it
  # explains. On a fit that converged it is not a convergence warning,
  # and the standard-error check still looks at the other parameters.
  sep <- if (is.null(fit$importance)) {
    tryCatch(separation_check(fit), error = keep_missing(NULL))
  }
  # an asym_laplace() fit with every row censored, run off the same way
  if (is.null(sep)) {
    sep <- tryCatch(ald_cens_sep(fit), error = keep_missing(NULL))
  }
  if (!is.null(sep) && is.environment(fit$cache)) {
    # both kinds below drop the standard errors of the coefficients they
    # name, whatever the convergence switch does with the others
    fit$cache$se_explained_sep <- unique(c(sep$pars, sep$held$pars))
    fit$cache$se_sep_named <- unique(c(sep$named, sep$held$named))
    # an sdreport taken at the fit (se = TRUE) predates the verdict
    if (!is.null(fit$cache$sdr)) {
      fit$cache$sdr <- sdr_sep_lost(fit, fit$cache$sdr,
                                    fit$cache$se_sep_named)
    }
  }
  # separation that no prior holds runs toward infinity
  sep_inf <- !is.null(sep$message)
  if (sep_inf) {
    # an edge of the certificate: the code it explains does not make the
    # stop short, so the standard-error check still reads the other
    # parameters (a group sd at 0 beside it)
    cert_signal(sep$message, "separation", pars = sep$named)
  }
  if (!is.null(sep$held)) {
    # a prior holds it at a maximum that the data do not determine; the
    # stop is a maximum of the objective, so the code, gradient and
    # Newton checks below still read it, and a short verdict fires beside
    # this one
    cert_signal(sep$held$message, "separation_held", pars = sep$held$named)
  }
  # neither is a maximum for the gp() condition to certify
  if (!is.null(sep) && is.environment(fit$cache)) {
    fit$cache$conv_classes <- c(if (sep_inf) "separation",
                                if (!is.null(sep$held)) "separation_held")
  }
  if (sep_inf && !isTRUE(fit$opt$convergence == 0)) {
    return(invisible(list(grad = NA_real_,
                          warnings = c(sep$message, sep$held$message),
                          short = FALSE)))
  }
  gvec <- if (!length(fit$opt$par)) NULL else {
    try(fit_outer_gr(fit), silent = TRUE)
  }
  if (inherits(gvec, "try-error")) gvec <- NULL
  # under autoscale the gradient is judged in the same natural units
  # the optimizer used (a 1e6-scale column bounds its coefficient's
  # absolute gradient near machine noise times 1e6)
  g <- if (is.null(gvec)) NA_real_ else {
    max(abs(gvec * (fit$par_units %||% 1)))
  }
  # the certificate's evidence (cert_evidence())
  if (is.environment(fit$cache)) fit$cache$conv_grad <- g
  # nlminb stops with "singular convergence (7)" where a variance
  # component runs to its boundary: on y ~ x + (1 + x | g) with no slope
  # variance, 69 of 100 seeds, every one singular for lme4, at its
  # log-likelihood to 2.6e-6, the largest gradient at most 4.8e-4.
  # lme4's checkConv() skips its derivative
  # checks on a singular fit and gives its boundary message instead;
  # so does this, when the gradient is within grad_tol and every
  # standard error the check loses is a boundary one (se_check() then
  # gives the message)
  # A gradient above grad_tol on a coefficient at the end of its range,
  # along which the likelihood is level, is the rounding of the density
  # there (se_boundary_stop()); the rest of the gradient decides
  bstop <- FALSE
  # a fit reported at a pre-fit's boundary stop (autoscale_route_b()) keeps
  # the verdict the pre-fit's check took at that point in the centered
  # coordinates. Taken to the user's, where the boundary direction runs
  # off, its gradient read 0.074 to 0.28 on a year slope proportional to
  # its intercept, against 2.3e-4 to 6.7e-4 centered
  if (isTRUE(fit$opt$prefit_point$boundary) && is.environment(fit$cache)) {
    bstop <- TRUE
    fit$cache$se_boundary_stop <- TRUE
    gvec <- NULL
    g <- fit$opt$prefit_point$grad
    # what diagnose() reports beside it
    fit$cache$grad_verdict <- list(
      gmax = g, gmax_par = NA_character_, proj = g,
      proj_par = NA_character_, bound_held = character(0),
      headroom = NA_real_, warn = FALSE, tol = control$grad_tol %||% 1e-3)
    # and the boundary it names now, as se_boundary_stop() has it named
    tryCatch(se_fit_analysis(fit, force = TRUE), error = keep_missing(NULL))
  }
  # an asym_laplace() fit proved to stop at the exact quantile regression
  # solution, a maximum (ald_polish()): its gradient there is a one-sided
  # derivative at the kinks, not a distance from the maximum. One proved
  # only a local maximum says so in a warning of its own
  ald_ok <- isTRUE(fit$opt$ald_cert$ok)
  if (ald_ok && !isTRUE(fit$opt$ald_cert$global)) {
    msgs <- c(msgs, ald_local = ald_local_message(fit))
  }
  if (!sep_inf && !ald_ok && !bstop &&
        (fit$opt$convergence != 0 || isTRUE(g > control$grad_tol)) &&
        is.null(fit$importance)) {
    bstop <- se_boundary_stop(fit, g, control, gvec)
    if (isTRUE(bstop)) g <- attr(bstop, "grad") %||% g
  }
  if (!sep_inf && fit$opt$convergence != 0 && !bstop && !ald_ok &&
        !identical(fit$opt$elf_scan$code, 0L)) {
    # Whether the stop is the maximum is measured, not read off the code:
    # nlminb's "false convergence (8)" also fires at the maximum (a group
    # sd 1000 times sigma stopped there at lmer's maximum),
    # and on a ridge the code is rounding's choice,
    # so the same model got its standard errors judged on one platform
    # and not on the other. The standard-error check runs on
    # every fit (se_check()); this says which kind of point it judged
    room <- if (is.null(fit$importance)) conv_headroom(fit, gvec)
    if (is.environment(fit$cache)) fit$cache$conv_room <- room
    at_max <- isTRUE(is.finite(room) && room <= control$grad_tol)
    # the warm start of an exact gp() knows the marginal's maximum, which is another
    # route to one number. A Newton step alone does not see a ridge: of 73 fits at
    # that clause, 18 were short, up to 1 nat
    # (one value per start the marginal gave, gp_start_scan())
    gp_ok <- at_max && isTRUE(any(abs(fit$opt$objective -
      fit$obj$env$.frmtmb_gp_marginal) <= control$grad_tol))
    # a nonlinear model that started at zero is the likeliest cause, and
    # `start` is the only lever, so name it here [brms#734]
    nl_hint <- if (!at_max &&
                     any(vapply(fit$spec$responses,
                                function(r) length(r$nlpars) > 0L, TRUE))) {
      paste0(". This is a nonlinear model; unless `start` or a ",
             "located prior placed them, the fit began at zero, which ",
             "is rarely in the right region (see par_template())")
    } else ""
    if (!gp_ok) {
      code_msg <- paste0(
        "Optimizer did not report convergence: ", fit$opt$message, nl_hint,
        if (is.null(fit$importance)) {
          ald_conv_clause(fit) %||%
            conv_headroom_clause(room, control$grad_tol)
        })
      # any non-zero code at a measured maximum is certified, decided
      # below once the gradient verdict is in: the code is the optimizer's
      # stopping rule (a cap on evaluations, a relative-change test), and
      # what the fit asks is where it stopped. Not on an exact gp(), whose
      # Newton step does not see the marginal's ridge (gp_ok above is that
      # model's proof). What the directions too flat for the quadratic
      # model could hold counts against the bound too (newton_room(),
      # `flat_bound`)
      max_8 <- at_max && is.null(fit$importance) &&
        isTRUE(room + (attr(room, "flat_bound") %||% 0) <=
                 min(conv_at_max_tol, control$grad_tol)) &&
        !any(vapply(fit$frame[["re_blocks"]] %||% list(), function(bk) {
          identical(bk[["covstruct"]], "gp")
        }, NA))
      if (!max_8) msgs <- c(msgs, code = code_msg)
    }
  }
  if (!is.null(fit$importance)) {
    # An importance-corrected objective is a Monte Carlo estimate, and
    # its gradient carries an O(N^-1/2) error that is exactly zero only
    # where the estimator itself is exact (a gaussian response at its
    # own anchor). No optimizer drives that below `grad_tol`, so
    # judging this fit by it would warn on every correct fit. The fit
    # has its OWN convergence criterion, the round-to-round parameter
    # move, and its own accuracy report, the effective sample sizes and
    # the Monte Carlo standard error; the gradient stays visible in
    # `fit$importance$grad`.
    if (isTRUE(fit$importance$capped)) {
      msgs <- c(msgs, importance_rounds = paste0(
        "The importance correction used all ",
        fit$importance$rounds, " of its rounds and ",
        "the estimates were still moving by ",
        format(fit$importance$moved, digits = 3),
        " at the last one. Raise ",
        "frmtmb_control(importance_rounds =), or ",
        "raise the draw count so each round lands ",
        "in the same place. If neither settles it, check whether the ",
        "Laplace fit converged and whether the groups have enough rows to ",
        "identify every variance component"))
    }
  } else if (!sep_inf && is.finite(g) && g > control$grad_tol &&
               !ald_ok) {
    # (a separated fit's gradient and curvature are those of a run toward
    # infinity, which its warning has named)
    # the absolute gradient is the trip-wire and not the verdict: a
    # component a bound holds is not evidence, and what decides is how
    # much log likelihood one Newton step would still buy. See
    # grad_verdict().
    v <- grad_verdict(fit, gvec, control)
    if (isTRUE(v$warn)) {
      msgs <- c(msgs, gradient = grad_warning_msg(v))
      pars[["gradient"]] <- v$proj_par[!is.na(v$proj_par)]
    }
  } else if (!sep_inf && !is.null(gvec) && length(gvec) &&
               any(!is.finite(gvec))) {
    # A gradient that is not finite at the reported optimum used to pass
    # in silence: the test above needs a finite number to compare. The
    # optimizer can still report convergence there (nlminb's
    # X-convergence on a three-component ordinal mixture whose probit
    # component saturated, gradient Inf).
    bad <- names(fit$opt$par)[!is.finite(gvec)]
    pars[["gradient_nonfinite"]] <- unique(bad)
    msgs <- c(msgs, gradient_nonfinite = paste0(
      "The gradient at the reported optimum is not finite (",
      paste(unique(bad), collapse = ", "), "), so convergence could not ",
      "be checked: the objective's derivative is undefined there, which ",
      "puts a parameter at a boundary of the likelihood, such as a ",
      "saturated link or a degenerate mixture component. Treat the ",
      "estimates as unreliable, and refit from other starting values"))
  }
  # Standard errors that are not finite are se_check()'s verdict, which
  # runs after this on every fit and names the parameters. What stays
  # here is the se = TRUE verdict on a Hessian that is not positive
  # definite while every standard error is finite.
  sdr <- fit$cache$sdr
  if (!is.null(sdr) && isFALSE(sdr$pdHess) && !length(sdr$se_lost)) {
    # "overparameterized" is one of two causes and the wrong one when a
    # direction is flat; flat_par_note() names the parameters when it is
    msgs <- c(msgs, hessian_not_pd = paste0(
      "Hessian is not positive definite; standard ",
                           "errors are unreliable. The model may be ",
                           "overparameterized", flat_par_note(fit)))
  }
  # An optimizer's code also fires at the maximum (nlminb's "false
  # convergence (8)", an evaluation cap reached there). Where a Newton
  # step from the stop gains at most conv_at_max_tol, nothing else here
  # warned, and every standard error is finite, the stop is the maximum by
  # every measure the fit has: it is certified and says nothing, and the
  # certificate's evidence keeps the measurement (`at_max`). With a
  # boundary's standard errors lost and no others it is a boundary stop,
  # which the standard-error check reports. Otherwise the warning stays: a
  # curvature that is unusable, a standard error lost for another reason
  # (a flat direction) or another verdict means the stop is not known to
  # be a maximum
  if (max_8) {
    if (!length(msgs) && conv_se_all_finite(fit, control)) {
      if (is.environment(fit$cache)) fit$cache$conv_at_max <- TRUE
    } else if (length(msgs) || !conv_se_boundary_only(fit, control)) {
      msgs <- c(code = code_msg, msgs)
    }
  }
  # a quantile_elf() fit on a local maximum of its Laplace sawtooth, which
  # code 0 and a small gradient do not see; found by
  # elf_sawtooth_mark() on the user's own call only
  if (!sep_inf && !is.null(fit$opt$elf_scan)) {
    msgs <- c(msgs, laplace_sawtooth = fit$opt$elf_scan$message)
  }
  # kept for the end-of-fit gp() condition, which a doubted stop turns
  # back into a warning (gp_basis_message())
  if (is.environment(fit$cache)) {
    fit$cache$conv_classes <- c(if (sep_inf) "separation",
                                if (!is.null(sep$held)) "separation_held",
                                names(msgs))
  }
  # every verdict here is short of the maximum but the curvature one,
  # which is about the standard errors; the reason is what
  # nl_stop_warning() reads
  lv <- ifelse(names(msgs) == "hessian_not_pd", "se", "short")
  for (i in seq_along(msgs)) {
    cert_signal(msgs[[i]], names(msgs)[i],
                pars = pars[[names(msgs)[i]]])
  }
  invisible(list(grad = g, warnings = unname(msgs),
                 short = sum(lv == "short"),
                 at_max = at_max || ald_ok))
}

#' Define a model family
#'
#' Constructs a family object for use with [frm()]. The log-density
#' function must be vectorized and AD-compatible: it is evaluated on RTMB
#' 'advector' objects during taping, so it must use RTMB-overloaded
#' operations (RTMB and RTMBdist `d*` functions, plain arithmetic) and must
#' not branch on parameter values.
#'
#' @param family Character name of the family.
#' @param dpars Character vector of distributional parameter names. The
#'   first entry must be `"mu"`.
#' @param links Named list mapping each dpar to a link name or a link
#'   object. [frmtmb-links] lists the names and says what a link object
#'   has to carry.
#' @param lpdf Function `(y, dpars, aterms)` returning the vectorized
#'   log-density. `dpars` is a named list of advector vectors; `aterms` is a
#'   named list of numeric addition-term values (for example `trials`).
#'   Read `dpars` by name, never by position: it also carries reserved
#'   entries that are not distributional parameters. Take `log(mu)`,
#'   `log(1 - mu)` and `1 - mu` from [frmtmb-robust-dpars] rather than
#'   writing them out, because an inverse link saturates and the plain
#'   arithmetic returns `NaN` for the value and the gradient alike in
#'   the tail.
#' @param valid_y Optional function `(y, aterms)` that signals an error for
#'   invalid responses. Called once at assembly time.
#' @param init_dpars Optional named list of functions `(y, aterms)` giving a
#'   response-scale starting value per dpar (applied to the intercept
#'   through the link).
#'
#'   A function that declares a THIRD argument, `(y, aterms, resid)`,
#'   is given the response with its `mu` predictor taken out: any
#'   `offset()` subtracted, then least squares on that predictor's own
#'   design. A start that depends on the SHAPE of the residual rather
#'   than on the response cannot be read off `y`: a covariate can give
#'   the raw response the opposite skew, whether it enters as a column
#'   or as an offset (see `skew_normal()`). When `mu` is an intercept
#'   alone and carries no offset there is nothing to take out and
#'   `resid` is the response itself, so such a model starts exactly
#'   where it did. A two-argument function is called with two
#'   arguments, so nothing already written has to change.
#'
#'   The value an initializer returns names the PREDICTOR, and it is
#'   placed in whichever coefficients that design uses to carry one: an
#'   intercept when there is one, and otherwise the least-squares
#'   solution, which puts the value in every cell of `~ 0 + g`. A
#'   design that was skipped for having no intercept used to start
#'   every coefficient at zero.
#' @param type One of `"continuous"`, `"discrete"`, `"ordinal"`,
#'   `"categorical"`. The last two say the modelled response is a
#'   distribution over `1..K` categories rather than a number, so
#'   [fitted()] returns an `n x K` probability matrix; `"ordinal"`
#'   shares one latent predictor across the categories and
#'   `"categorical"` gives each non-reference category its own.
#' @param post Named list of numeric helper functions used by
#'   [fitted()], [predict()] and [residuals()]: `mean_fn(dpars,
#'   aterms)` (the response mean), `var_fn(dpars, aterms)` (for pearson
#'   residuals) and `dev_fn(y, dpars, aterms)` (the unit deviance
#'   `2 * (loglik of the saturated fit - loglik at the fitted value)`,
#'   for `residuals(type = "deviance")`). A family that omits one is
#'   refused by the method that needs it.
#'
#'   `post$fit_check(fit, resp)` is different in kind: it is run once,
#'   when a fit FINISHES, and its return value is discarded. It is where
#'   a family says something about where the optimizer landed, which
#'   nothing else can: `logLik()` reads the optimizer's own value, so a
#'   family whose likelihood is floored or degenerate in some region had
#'   no way to report it. Warn from it rather than stopping; a hook that
#'   throws is caught, reported as a warning naming the family, and the
#'   fit is returned regardless. A warning that says the estimate is not
#'   the maximum, or that a standard error means nothing, is a verdict of
#'   the fit's certificate: give it with `frm_warning(cert = )` (see
#'   [frm_warning()]), or the fit reads "certified".
#'
#'   `post$curve_check(fit, resp)` is the refusal that `fit_check` is
#'   not. [frm_curve()], [frm_curve_deriv()] and [frm_curve_feature()]
#'   run it before they read a curve off a response of this family, and
#'   discard its return value. Stop from it when the fit has no curve to
#'   report, for example because its likelihood is a floor artifact at
#'   the fitted parameters: the curve of such a fit is an artifact too.
#'   The error reaches the caller unchanged. frmtmb.survival's
#'   `royston_parmar()` uses it to refuse a fit whose cumulative hazard
#'   is not monotone.
#'
#'   `post$stationary` is a declaration rather than a function: a named
#'   list, one entry per dpar, each `list(at =, tol =, from =)`. It says
#'   that the likelihood has a stationary point where that dpar's
#'   PREDICTOR equals `at` on the LINK scale at every row. A fit whose
#'   fitted predictor is within `tol` of that everywhere is refitted
#'   from each value in `from`, with the coefficients solved so the
#'   predictor takes that value, and whichever optimum is best is kept.
#'
#'   Reading the predictor rather than the coefficients is what makes
#'   this work for a design without an intercept: `alpha ~ 0 + g` sits
#'   on the same point as `alpha ~ g` with no coefficient named
#'   `"(Intercept)"` to read or to write a restart into. Declaring a
#'   stationary point is ALSO what earns a dpar a starting value on an
#'   intercept-less design at all: a dpar that declares none keeps the
#'   plain rule, an intercept or nothing, because a least-squares start
#'   is right on the predictor scale and can be ruinous on the
#'   parameter scale. Non-finite entries in `from` are dropped, so
#'   `from = c(Inf, -2)` restarts from one side only. Declare one
#'   only for a point the likelihood has at EVERY sample, such as
#'   `alpha = 0` for the skew normal, where the information is singular
#'   and no convergence test can separate a stall from a maximum. The
#'   extra fits only ever run when the declared point is reached.
#'
#'   `mixture()` carries a component's declaration through under the
#'   dpar name the mixture gives it (`alpha1`, `alpha2`, ...).
#' @param sim Optional numeric simulator `(dpars, aterms, n)` returning `n`
#'   response draws; used by [simulate()], `posterior_predict()` and
#'   [frm_simulate()]. It is stateless and rowwise: it sees the
#'   distributional parameters and nothing else. A family whose extra
#'   parameters (`extra_pars`) enter the draw declares a fourth
#'   argument `extra` instead.
#' @param sim_ctx Optional structured simulator `(ctx)` for a family
#'   whose draws are not rowwise (see Structured simulators). It takes
#'   precedence over `sim`.
#' @param sim_refusal Optional one-sentence reason why the family has no
#'   simulator, appended to the refusal each entry point raises. Use it
#'   when the omission is a decision rather than a gap.
#' @param primary_dpars Which dpars receive the main model formula
#'   (default `"mu"`). Families with several location predictors (for
#'   example multinomial's per-category `mu2`, `mu3`, ...) list them all;
#'   these live in the `beta` parameter vector and are integrated out
#'   under REML.
#' @param cdf Optional vectorized AD CDF `(q, dpars, aterms)` returning
#'   probabilities; enables `cens()` and `trunc()` addition terms. It
#'   returns `F(q)` on the probability scale, not `log F(q)`; `lccdf` and
#'   `cdf_log` are the slots on the log scale. It is
#'   the only thing either term asks of a family, whatever the family's
#'   `type`. A discrete family is read on the integer lattice (see
#'   Censoring a discrete response), so `trunc(lb = )` calls this at one
#'   below the bound.
#' @param lccdf Optional vectorized AD LOG SURVIVOR function
#'   `(q, dpars, aterms)` returning `log(1 - F(q))` directly. A family
#'   that declares it scores the upper tail from it instead of from
#'   `log(1 - F)`, which cannot be accurate once `F` rounds to one (see
#'   Censoring and the representable tail). It is optional and
#'   independent of `cdf`: a family that supplies only `lccdf` accepts
#'   right censoring and refuses left censoring, interval censoring and
#'   `trunc()`, each by name.
#' @param cdf_log Optional vectorized AD function `(q, dpars, aterms)`
#'   returning `list(lF = log F(q), lS = log S(q))`, both tails on the
#'   log scale. A family that declares it has every censored row and
#'   every truncation window read from it, and `cdf` and `lccdf` are
#'   derived from it when they are not given. It is how a family whose
#'   two tails are both exact passes that to core: a probability-scale
#'   `cdf` ends at `1e-308`.
#' @param required_aterms The addition-term values the density cannot do
#'   without, named as they reach `aterms`: `"vint1"`, `"vreal2"`,
#'   `"trials"`. A character vector names the terms it needs ALL of. A
#'   LIST adds the alternative: an element of length one is a term that
#'   must be there, and an element of length more than one is a set of
#'   spellings, ANY one of which will do, so
#'   `required_aterms = list(c("dec", "vint1"), "vreal1")` reads as one
#'   of `dec` or `vint1`, and `vreal1`. A family that reads the same
#'   datum from either of two terms declares it that way instead of
#'   hand-rolling the refusal.
#'
#'   Frame assembly refuses a model that leaves a requirement unmet,
#'   naming the family, the terms and the spelling that supplies them;
#'   for a set of alternatives it names all of them and writes the first
#'   into the example formula. Without the declaration an absent term
#'   reaches the density as `NULL`, arithmetic on it gives `numeric(0)`,
#'   and the log-likelihood becomes a sum over nothing: a fit that
#'   returns, with a log-likelihood of zero. Declare every per-row datum
#'   the density indexes.
#' @param mi_chart The chart of a missing value of this family's response
#'   under `mi()`, for a family with `"mi"` in `accepts_aterms`: `"log"`
#'   for support on `(0, Inf)`, `"logit"` for support on `(0, 1)`,
#'   `"circle"` for support on `(-pi, pi)`, and `"identity"` (the default)
#'   for a density on the whole line. A family with a bounded support must
#'   set one: on the identity chart a latent value leaves the support, and
#'   the density there is not a number. The latent value is held
#'   on this chart with the map's log-Jacobian in the objective, so that
#'   it is unconstrained, and its density has an interior mode whatever
#'   the family's parameters: an exponential density has none in the
#'   value itself. `"no_mode"` is the identity chart for a density with
#'   no curvature at its mode, such as `asym_laplace()`, whose log density
#'   is piecewise linear: [frm()] refuses a value another density reads,
#'   because a Laplace approximation needs that curvature, and
#'   `frmtmb.sample::frm_sample()` samples it. A value no density reads
#'   needs no chart on [frm()], where its row leaves the objective.
#' @param accepts_aterms The addition terms this family reads or lets the
#'   core act on, named as a formula writes them and without
#'   parentheses: `c("weights", "trials", "cens")`. Frame assembly
#'   refuses any other term on the response, by name, and lists the ones
#'   the family takes. `character(0)` declares a family that takes none.
#'   `NULL`, the default, accepts every registered term, which is what a
#'   family written before this argument existed keeps.
#'
#'   `required_aterms` is a conjunction of what the density cannot do
#'   without; this is the complementary allow-list, and the two are read
#'   together, so a required term need not be repeated here. Without a
#'   declaration an unread term is parsed, stored on the fit and
#'   silently ignored: `wiener()` accepted a `vint()` it cannot use, and
#'   `lba()` accepted a `dec()`, both giving a fit bit-identical to the
#'   one without the term.
#'
#'   Naming `"se"` here is more than an allow-list entry: it is how a
#'   family OPTS IN to `se()`. That term is the one whose entire effect
#'   is inside the density - the core hands over `aterms[["se"]]` and
#'   maps out the residual scale it replaces, and does nothing else with
#'   it - so a family that does not declare it is refused the term
#'   rather than given one it would ignore. `NULL`, which accepts every
#'   other term, declares nothing and so does not open this one. Read
#'   `aterms[["se"]]` as the known standard deviation, and
#'   `aterms[["se_sigma"]]` to honor `se(x, sigma = TRUE)`, which asks
#'   for the known and estimated scales in quadrature.
#' @param se_dpar The dpar that a known standard error replaces, named
#'   so that the core can map it out: `se_dpar = "tau"` maps out `tau`
#'   exactly as the convention maps out `sigma`. `NA` declares that
#'   `se()` replaces NO dpar, which is the shape of a family whose whole
#'   scale IS the known standard error. `NULL`, the default, reads the
#'   convention: the dpar named `sigma`, if the family has one.
#'
#'   Only a family that declares `se()` reaches this. `se()` without
#'   `sigma = TRUE` says the residual scale is known, so the dpar it
#'   replaces has to stop being estimated. A dpar the density never
#'   reads is a flat direction and a NaN standard error, so a declaring
#'   family with no `sigma` and another free dpar is refused: the core
#'   cannot tell a second SCALE from a genuine SHAPE. This argument is
#'   how the family says which one it has. `se_dpar = NA` is a promise
#'   that every remaining dpar is read alongside the known standard
#'   error, the way a skew or a tail index is.
#' @param exclusive_aterms Sets of addition-term values that say the SAME
#'   thing to the density, so that at most one of each set may be
#'   supplied. Named as `required_aterms` names them, in values rather
#'   than in terms: `exclusive_aterms = list(c("dec", "vint1"))`. A
#'   character vector is one such set; a list is several. The FIRST name
#'   of a set is the spelling the density reads, and the refusal tells
#'   the user to keep it.
#'
#'   This is what an allow-list cannot express, because both spellings
#'   are legitimately on it. `wiener()` reads its boundary indicator from
#'   `dec()` and falls back to `vint1`, so `rt | dec(u) + vint(1 - u)`
#'   passed every guard and fitted with a log-likelihood bit-identical to
#'   the `dec()`-only model: the user said one thing twice, and
#'   inconsistently, and nothing complained. Declare the alternatives of
#'   an any-of `required_aterms` group here when the density reads only
#'   one of them; leave them undeclared when it reads both, as `gddm()`
#'   does, where `dec()` and `vint1` carry different data.
#'
#'   Read WITH `required_aterms`, not instead of it: an any-of group in
#'   one and the same set in the other together mean "exactly one".
#'   Declaring a set that holds two values `required_aterms` demands
#'   TOGETHER is refused here, because no model could then be fitted.
#' @param family_finalize Optional function `(fam, y, aterms)` returning
#'   a family. It runs once at frame assembly, after the response is
#'   coerced and validated and before any link is used, and whatever it
#'   returns is the family the rest of the fit sees. It is how a family
#'   derives a link bound, a default, or an extra slot FROM the data
#'   instead of asking the user for a quantity the framework already
#'   holds (see Deriving a family from the data).
#' @param extra_pars Optional function `(y, aterms)` returning a named
#'   list of numeric starting vectors for family-level parameters outside
#'   the dpar system (for example ordinal thresholds). They join the
#'   parameter template under their own names and reach `lpdf` as its
#'   fourth argument.
#'   Keep each on a scale near 1: `frm(importance =)` differentiates by steps of
#'   1e-4 on it.
#' @param aterm_data Optional function `(y, aterms)` returning a named
#'   list of DATA the densities read, built once from the observed
#'   response at frame assembly (step 3 of "Slot call order") and added
#'   to the addition terms every slot receives. It is for a quantity
#'   that is a function of the observed response and not a parameter,
#'   such as a spline basis over the observed times. [refit()] calls it
#'   again with the new response, and `aterms` then also holds what it
#'   returned at the fit, so that it can keep fixed what the fit fixed
#'   (knots, a grid) and rebuild only the rows.
#' @param simplex_pars Optional named character vector that declares
#'   which extra parameters (`extra_pars`) are simplexes. A name is the
#'   simplex's brms name, which is its prior class and the stem of its
#'   draw names. A value is the extra parameter that holds the simplex's
#'   `D - 1` free coordinates. `c(sbhaz = "sbhaz_raw")` is
#'   frmtmb.survival's `cox()` baseline.
#'
#'   The densities read the weights as `mo_simplex(extra[[par]],
#'   aterms[[paste0(name, "_chart")]])`. The second argument is the
#'   chart of the coordinates: `NULL` for the chart of the fit, and
#'   `"softmax"` on frmtmb.sample's sampler. A declared simplex gets
#'   what a `mo()` simplex gets (see "Monotonic effects" in [frm()]):
#'   the search off a pole and off a face that the likelihood rises
#'   from (`frmtmb_control(mo_search = )`), the softmax chart and brms's
#'   `dirichlet(1)` default on the sampler, and the prior
#'   `set_prior("dirichlet(...)", class = name)`. A name must not be
#'   one of frmtmb's own prior classes other than `"sbhaz"`, which is
#'   brms's class for a baseline hazard.
#' @param drop_intercept If `TRUE`, the intercept column is removed from
#'   the main formula's design matrix (ordinal families: thresholds take
#'   its place).
#' @param structure Optional [frmtmb_structure()] for a family whose
#'   likelihood does not factorize over rows (a group-level [mixture()],
#'   a hidden Markov chain). It carries the non-rowwise log-likelihood,
#'   the frame block that likelihood reads, and the capability flags
#'   that say which post-fit methods the family can answer. `lpdf` stays
#'   required even then, for the rowwise contract, and may be a stub
#'   that refuses.
#' @param tier What is known about the maxima of this family's
#'   likelihood, which sets what [frm()] checks and what "certified"
#'   means for its fits (see "Scope" in [frmtmb-certificate]): `"T1"`
#'   for a family whose generalized linear model has one maximum by a
#'   theorem at its links, `"T2"` for one maximum per data set in
#'   practice, `"T3"` for a likelihood that can have several maxima (the
#'   start check runs on its fits), or `"U"` for no statement. `NULL`,
#'   the default, reads as `"U"` for a family of an extension package
#'   and for a custom family: frmtmb claims nothing that the family does
#'   not state. A fit of tier `"U"` gets the local checks only, and no
#'   start check runs on it, whatever `frmtmb_control(starts = )` says.
#'   frmtmb's own families take their tier from its own table.
#' @param admissible Optional function `(y, dpars, aterms)` that returns
#'   `TRUE` where the distributional parameters `dpars` (each a vector
#'   over the rows, on the response scale) lie in the region where the
#'   family's likelihood is a likelihood and not a degenerate limit of
#'   it, and `FALSE` elsewhere. The start check of [frm()] does not
#'   report an end of a start outside that region. `NULL`, the default,
#'   states no region.
#' @param ... Must be empty. An argument named after the CDF slot's
#'   former name stops with an error that names `cdf`, and so does a
#'   family list that stores that name, wherever it reaches frmtmb.
#' @return An object of class `frmtmb_family`. `$` on it also answers
#'   brms's link fields, computed from `links` when read: `link`, the
#'   name of the link for the mean (for an ordinal family, the
#'   distribution function its thresholds are read through;
#'   `"logit"` for a categorical or multinomial family, whose categories
#'   share one joint link; `"identity"` for a family with no `mu`, such
#'   as a [mixture()]), `linkfun` and `linkinv` for that link, and
#'   `link_<dpar>`, the link name of every other distributional
#'   parameter, as in `beta_binomial()$link_phi`. Because they are
#'   read from `links` each time, a `family_finalize()` that replaces a
#'   link, or any other edit, cannot leave them stale.
#'
#'   The family records the package that built it: the namespace of the
#'   function that called `frmtmb_family()`, read with
#'   [frm_family_package()], and `"frmtmb"` for a family built outside
#'   any package. A saved fit keeps that record. When the fit is read
#'   back in a session where that package is not installed, frmtmb stops
#'   at the first method that needs the family's functions (`summary()`,
#'   `vcov()`, `predict()`, `fitted()`, `simulate()`, `update()`,
#'   [frm_curve()] and the rest) with a message that names the package,
#'   rather than with the "could not find function" of one of its
#'   internals. A [mixture()] records the packages of its components
#'   the same way.
#'
#'   `$` does not partial-match on a family object. `fam$lpd` is an
#'   error naming the field it would have matched, rather than
#'   silently returning it. Use the full name.
#' @seealso [frmtmb-robust-dpars] for the accessors a density uses to
#'   stay exact where an inverse link saturates,
#'   [frmtmb_structure()] for a likelihood that does not
#'   factorize over rows, [frmtmb_register_aterm()] for giving the
#'   family's per-row data a name of its own instead of `vint()`,
#'   [frmtmb_register_compat()] for telling [frm_compat()] what the
#'   family does and does not combine with, and
#'   [frmtmb-extension-api] for the accessors a family outside frmtmb
#'   may use after a fit
#' @section Structured simulators:
#' Some families cannot draw a response one row at a time: a group-level
#' [mixture()] draws one class per group, a multivariate normal mixture
#' (frmtmb.latent's `mixture_mvn()`) needs the class covariances, which
#' are family-level extras rather than dpars, and a hidden Markov family
#' walks a chain per sequence. Those
#' families supply `sim_ctx(ctx)` instead of `sim(dpars, aterms, n)`.
#'
#' `ctx` is a list with `fit` (any object carrying `spec`, `frame` and
#' `estimates` - a fitted model, one posterior draw, or the de novo
#' shim), `family`, `rspec`, `resp`, `dpars` (the evaluated numeric
#' distributional parameters), `aterms`, `n`, `extra` (the family-level
#' extra parameters) and the frame structures `autocor` and `block`
#' (the structured family's own data; see [frmtmb_structure()]).
#' Read its fields with `[[ ]]`.
#'
#' The same `sim_ctx()` serves [simulate()], `posterior_predict()` and
#' [frm_simulate()]. Because a structured draw covers whole sequences or
#' groups, `trunc()` rejection and `newdata` cannot apply to it and are
#' refused.
#' @examples
#' # a custom family is a plain R log-density over taped parameters
#' dd <- data.frame(y = rbinom(100, 5, 0.4),
#'                  size = 5, x = rnorm(100))
#' fam <- custom_family(
#'   "vbinom", dpars = "mu", links = list(mu = "logit"),
#'   lpdf = function(y, dpars, aterms) {
#'     RTMB::dbinom(y, aterms$vint1, dpars$mu, log = TRUE)
#'   },
#'   # the density indexes vint1, so a model without it is refused
#'   # rather than fitted against a zero-length log-likelihood
#'   required_aterms = "vint1",
#'   type = "discrete"
#' )
#' fit <- frm(bf(y | vint(size) ~ x) + fam, data = dd)
#' fixef(fit)
#' @srrstats {G2.0,G2.1} The family contract is asserted on both length
#'   and type before anything is built: `family` must be a length-one
#'   character vector, `dpars` a character vector of length at least one,
#'   and `lpdf` a function. A family supplied as a `stats::family()`
#'   object, a family constructor, or a name is dispatched to a single
#'   internal representation, and an unrecognized value errors naming the
#'   supported families.
#' @srrstats {RE4.12} The transform used on each linear predictor and its
#'   inverse are both available. Every distributional parameter carries a
#'   link with `linkfun`, `linkinv`, and `mu_eta` (the derivative), and
#'   `links` selects them per parameter. They are reachable through the
#'   fit with `family()`, through `insight::link_function()` and
#'   `insight::link_inverse()`, and are applied by `frm_linpred(type =)` to
#'   move between the link and response scales. Link functions are
#'   written out over plain arithmetic rather than taken from
#'   `stats::make.link()`, because the latter clamps at C level in ways
#'   the AD tape cannot see.
#'
#' @section Slot call order:
#' The order the slots run in is part of the contract, because a family
#' that derives anything from the data depends on it. Measured on an
#' instrumented family, one fit of one response:
#'
#' 1. `valid_y(y, aterms)`, once, at frame assembly, with the response
#'    coerced and the addition terms evaluated.
#' 2. `family_finalize(fam, y, aterms)`, once, immediately after, and
#'    still before any link function is called.
#' 3. `aterm_data()` and `extra_pars(y, aterms)`, once each, at
#'    assembly.
#' 4. `init_dpars[[dpar]](y, aterms)`, once per dpar, when the starting
#'    values are built; each value goes straight through that dpar's
#'    `linkfun`.
#' 5. `linkinv` and `lpdf`, on the tape, from then on.
#'
#' `post$mean_fn`, `post$var_fn`, `post$dev_fn` and `sim` are never
#' called by [frm()]. They run only when a post-fit method asks for
#' them.
#'
#' So a link may read anything `valid_y` or `family_finalize` computed,
#' and neither of those may read anything a link produced.
#'
#' @section Deriving a family from the data:
#' Some families are not fully determined until the response is in hand.
#' A shifted family whose density is zero below a non-decision time
#' wants a link bounded above by `min(y)`, so that the constraint is
#' structural rather than left to the optimizer. The bound is a property
#' of the data, and the family object is built before [frm()] sees any.
#'
#' `family_finalize` closes that gap. It receives the family, the
#' coerced response and the evaluated addition terms, and returns the
#' family the fit will use:
#'
#' ```r
#' shifted <- frmtmb_family(
#'   "shifted", dpars = c("mu", "ndt"),
#'   links = list(mu = "log", ndt = "log"),
#'   lpdf = function(y, dpars, aterms) { ... },
#'   family_finalize = function(fam, y, aterms) {
#'     # a logit onto (0, min(y)): ndt cannot reach the smallest
#'     # observation, whatever the optimizer tries
#'     ub <- min(y)
#'     fam$links$ndt <- list(
#'       name    = paste0("scaled_logit(0, ", signif(ub, 4), ")"),
#'       linkfun = function(mu) log(mu / (ub - mu)),
#'       linkinv = function(eta) ub / (1 + exp(-eta)),
#'       mu_eta  = function(eta) {
#'         p <- 1 / (1 + exp(-eta))
#'         ub * p * (1 - p)
#'       }
#'     )
#'     fam
#'   }
#' )
#' ```
#'
#' Replacing a link this way replaces it everywhere: the starting
#' values, the tape, and every post-fit method read the finalized
#' family. The alternative an extension reached for before this slot
#' existed was to have `valid_y` write the bound into an environment the
#' link closures read at call time, which works only for as long as the
#' call order happens to hold and leaves the family object lying about
#' what it is.
#'
#' @section Censoring and the representable tail:
#' For a family that declares `cdf_log`, every censored row and every
#' truncation window is the mass of a window `(lo, hi]` (`row_lpdf()`),
#' and core forms it on the log scale from both tails of the family's
#' CDF, in the small tail at the lower edge, as brms 2.24.0 does: from
#' `lS = log S` where `S(lo) < 1/2`, as
#' `lS(lo) + log(1 - exp(lS(hi) - lS(lo)))`, and from `lF = log F`
#' otherwise. Neither form then subtracts two probabilities near one,
#' so a window far out in either tail keeps its digits as long as the
#' small tail does. A window open above is `lS(lo)` and one open below
#' is `lF(hi)`, so a right-censored row and `trunc(lb = )` read the log
#' survivor itself. A `cdf_log` pair must therefore hold each tail to
#' relative accuracy where it is the small one; a log near zero needs
#' only absolute accuracy.
#'
#' The probability scale cannot do this. A double cannot represent the
#' complement of a probability that has rounded to one, so `log(1 - F)`
#' past that point is not merely inaccurate: it is CONSTANT, and its
#' gradient is exactly zero. An optimizer then prices such a row the
#' same however far it moves. That failure is silent: the fit converges,
#' and `logLik()` and `AIC()` report the floored number. Measured on a
#' standard normal tail, one process:
#'
#' \tabular{lrr}{
#'   \strong{z} \tab \strong{log(1 - pnorm(z))} \tab
#'     \strong{pnorm(z, lower.tail = FALSE, log.p = TRUE)} \cr
#'   8.0 \tab -35.013 \tab -35.013 \cr
#'   8.3 \tab -Inf \tab -37.494 \cr
#'   37 \tab -Inf \tab -689.031 \cr
#'   500 \tab -Inf \tab -125007.13
#' }
#'
#' Every built-in family with a CDF declares `cdf_log`, and so does a
#' [mixture()] of such families. A family without it
#' is read through `cdf` and `lccdf` as before: a right-censored row is
#' `lccdf` (or `log(1 - cdf)` without it), a left-censored row
#' `log(F(y) - F(lb))`, an interval `log(F(y2) - F(y))`, the window
#' `log(F(ub) - F(lb))`, and `trunc(lb = )` with no upper bound
#' `lccdf(lb)`. Each slot is called where it always was, because a
#' family may read the censoring codes to know which rows a call is
#' for, as the frmtmb.eam Wiener families do, and may supply a `cdf`
#' that is not the complement of its `lccdf`. The probability scale
#' ends at `1e-308`, below which a left-censored row is `log(0)`, and an
#' interval in an upper tail loses its digits; a family that declares
#' `cdf_log` has neither limit.
#'
#' The built-in `cdf_log` pairs compute the tail on the far side of `q`
#' directly, as an integral or a series whose terms are all positive:
#' the incomplete beta for [student()], [Beta()], [binomial()] and
#' [negbinomial()], the incomplete gamma for [Gamma()] and for [poisson()]
#' past a count of 30 (a smaller count is a finite sum of its masses),
#' Owen's `T` as an angle integral for [skew_normal()], the density's
#' own angle integral for [von_mises()], and `pnorm()`'s two log tails
#' for [gaussian()] and [lognormal()]. [inverse.gaussian()] and
#' [exgaussian()] are log-scale differences. [exponential()],
#' [weibull()], [frechet()], [gen_extreme_value()] and
#' [discrete_weibull()] have the closed form `F = exp(-exp(-w))` or
#' `S = exp(-exp(w))`, and both logs are formed from `w`: one as
#' `-exp(-w)`, the other as `log(1 - exp(-exp(-w)))`, each exact in its
#' own small tail (brms 2.24.0, brms#1899). A mixture's tails are the
#' log-sums of its components'. A zero-inflated or hurdle family is
#' built from its base family's pair. Two are complements in
#' part of the range: [brmsfamily("com_poisson")][brmsfamily()], whose
#' support has no top, takes its survivor as the complement of the
#' summed CDF until that is below about `1e-3` and as an upper sum
#' beyond; and a hurdle family takes `F` as the complement of `S` where
#' `S < 1/2`.
#'
#' `RTMB::ppois(lower.tail = FALSE, log.p = TRUE)` and
#' `RTMB::pgamma()`'s upper tail do not tape (inside `MakeADFun` they
#' reach `stats::ppois()` and `stats::pgamma()` and stop at
#' "Non-numeric argument to mathematical function"), which is why
#' poisson had no `lccdf` through frmtmb 0.72.0; its survivor is exact
#' now (`-2773.28` at `q = 700`, `lambda = 5`, where `log(1 - F)` is
#' `-Inf`).
#'
#' @section Censoring a discrete response:
#' A discrete response's bounds are read as brms 2.24.0 reads them:
#'
#' \tabular{lll}{
#'   \strong{term} \tab \strong{means} \tab \strong{scored as} \cr
#'   `cens()` `0` "none" \tab `Y == y` \tab `f(y)` \cr
#'   `cens()` `-1` "left" \tab `Y <= y` \tab `F(y)` \cr
#'   `cens()` `1` "right" \tab `Y > y` \tab `S(y)` \cr
#'   `cens()` `2` "interval" \tab `y < Y <= y2` \tab `F(y2) - F(y)` \cr
#'   `trunc(lb, ub)` \tab `lb <= Y <= ub` \tab `F(ub) - F(lb - 1)` \cr
#'   `trunc(lb)` \tab `Y >= lb` \tab `S(lb - 1)`
#' }
#'
#' A censoring bound is the edge of a continuous-style window `(lo, hi]`,
#' and only the truncation lower bound is inclusive. `trunc(lb = 0)`, or
#' any `lb <= 0` on a count, is no truncation and is accepted, as it is
#' in brms. `frm()` refuses a bound that is not a whole number. A
#' fractional `trunc()` bound in `newdata` admits the counts inside it:
#' `lb = 2.5` is `Y >= 3` and `ub = 6.5` is `Y <= 6`. An interval whose
#' ends agree (`y2 == y`) is an event of probability zero and is refused,
#' as on a continuous response; an exact observation is code 0. To score
#' "6 or more", right censor at 5.
#'
#' Under `trunc()` a censored row is the event inside the window, on any
#' response: right censoring at `y` is `P(y < Y <= ub)` and left
#' censoring `P(lb <= Y <= y)`, each over the window's mass. brms 2.24.0
#' divides `P(Y > y)` or `P(Y <= y)`, the event over the whole line, by
#' the window's mass, which can exceed one, so the two differ where a
#' censored event reaches past a bound: right censoring with an upper
#' bound, left censoring with a lower one. With no bound on that side,
#' and for every interval, they agree.
#'
#' `simulate(censored = TRUE)` records a draw above a right-censoring
#' point `k` as `k`, and a draw at `k` is the uncensored value `k`, so
#' the simulated values are the same under either reading of a bound.
#'
#' `residuals(type = "osa")` is refused on a censored discrete fit: an
#' uncensored row's support is `[lo + 1, hi]` rather than the `[lo, hi]`
#' the one-step window is built on.
#'
#' @section Tape-safe scope:
#' `lpdf` and `cdf` run with RTMB's tape-safe `c()`, `[<-` and
#' `diag<-` in scope automatically (the
#' `"c" <- RTMB::ADoverload("c")` boilerplate is spliced in unless the
#' function already binds it), so base spellings keep the
#' automatic-differentiation class. A helper the density CALLS still
#' needs its own bindings: lexical scope does not travel into other
#' functions.
#'
#' @export
frmtmb_family <- function(family, dpars, links, lpdf, valid_y = NULL,
                          init_dpars = list(), type = "continuous",
                          post = list(), sim = NULL, sim_ctx = NULL,
                          sim_refusal = NULL,
                          primary_dpars = "mu", cdf = NULL,
                          lccdf = NULL, cdf_log = NULL,
                          required_aterms = character(0),
                          accepts_aterms = NULL, se_dpar = NULL,
                          exclusive_aterms = list(),
                          family_finalize = NULL,
                          extra_pars = NULL, drop_intercept = FALSE,
                          structure = NULL, aterm_data = NULL,
                          simplex_pars = NULL, mi_chart = NULL,
                          tier = NULL, admissible = NULL, ...) {
  refuse_family_dots(...)
  if (!is.character(family) || length(family) != 1L || is.na(family)) {
    frm_stop("frmtmb_family(family =) must be one string, the name of ",
             "the family, not ", arg_desc(family), call. = FALSE)
  }
  if (!is.character(dpars) || !length(dpars) || anyNA(dpars)) {
    frm_stop("frmtmb_family(dpars =) must name at least one distributional ",
             "parameter as a character vector, not ", arg_desc(dpars),
             call. = FALSE)
  }
  if (!is.function(lpdf)) {
    frm_stop("frmtmb_family(lpdf =) must be a function (y, dpars, aterms) ",
             "returning the log density of each row, not ", arg_desc(lpdf),
             call. = FALSE)
  }
  check_required_aterms(required_aterms)
  accepts_aterms <- check_accepts_aterms(accepts_aterms)
  se_dpar <- check_se_dpar(se_dpar, dpars, primary_dpars, family)
  exclusive_aterms <- check_exclusive_aterms(exclusive_aterms,
                                             required_aterms)
  if (!is.null(family_finalize) && !is.function(family_finalize)) {
    frm_stop("frmtmb_family(family_finalize =) must be a function ",
             "(fam, y, aterms) returning the family", call. = FALSE)
  }
  # `type` selects the response check, the residual scale and what
  # "response" means to predict(), so an unrecognized string used to
  # produce a family that silently behaved as none of them
  check_string_choice(type, "type",
                      c("continuous", "discrete", "ordinal", "categorical"))
  check_flag(drop_intercept, "drop_intercept")
  if (!all(primary_dpars %in% dpars)) {
    frm_stop("`primary_dpars` must be a subset of `dpars`", call. = FALSE)
  }
  if (!setequal(names(links), dpars)) {
    frm_stop("`links` must name every dpar exactly once", call. = FALSE)
  }
  links <- Map(function(lk, dp) get_link(lk, dpar = dp), links, names(links))
  # user-written densities run with the AD overloads in scope; a
  # function that already binds them itself is left untouched
  lpdf <- frmtmb_ad_overload(lpdf)
  if (!is.null(cdf_log)) {
    if (!is.function(cdf_log)) {
      frm_stop("frmtmb_family(cdf_log =) must be a function (q, dpars, ",
               "aterms) returning list(lF = log F(q), lS = log S(q)), or ",
               "NULL", call. = FALSE)
    }
    cdf_log <- frmtmb_ad_overload(cdf_log)
    # the two one-tail slots every other reader of a family knows, from
    # the same pair, so they cannot disagree with it
    pair <- cdf_log
    four <- length(formals(pair)) >= 4L
    if (is.null(cdf)) {
      cdf <- if (four) {
        function(q, dpars, aterms, extra) {
          exp(pair(q, dpars, aterms, extra)[["lF"]])
        }
      } else {
        function(q, dpars, aterms) exp(pair(q, dpars, aterms)[["lF"]])
      }
    }
    if (is.null(lccdf)) {
      lccdf <- if (four) {
        function(q, dpars, aterms, extra) pair(q, dpars, aterms, extra)[["lS"]]
      } else {
        function(q, dpars, aterms) pair(q, dpars, aterms)[["lS"]]
      }
    }
  }
  if (!is.null(cdf)) cdf <- frmtmb_ad_overload(cdf)
  if (!is.null(lccdf)) {
    if (!is.function(lccdf)) {
      frm_stop("frmtmb_family(lccdf =) must be a function (q, dpars, ",
               "aterms) returning log S(q), or NULL", call. = FALSE)
    }
    lccdf <- frmtmb_ad_overload(lccdf)
  }
  if (!is.null(structure) && !inherits(structure, "frmtmb_structure")) {
    frm_stop("frmtmb_family(structure =) must come from frmtmb_structure(), ",
             "which is what declares a likelihood that does not factorize ",
             "over rows", call. = FALSE)
  }
  if (!is.null(aterm_data) && !is.function(aterm_data)) {
    frm_stop("frmtmb_family(aterm_data =) must be a function (y, aterms) ",
             "returning a named list of data, or NULL", call. = FALSE)
  }
  check_simplex_pars(simplex_pars, extra_pars, dpars)
  slots <- list(family = family, dpars = dpars, links = links, lpdf = lpdf,
                valid_y = valid_y, init_dpars = init_dpars, type = type,
                post = post, sim = sim, sim_ctx = sim_ctx,
                sim_refusal = sim_refusal, primary_dpars = primary_dpars,
                cdf = cdf, lccdf = lccdf, cdf_log = cdf_log,
                required_aterms = required_aterms,
                accepts_aterms = accepts_aterms, se_dpar = se_dpar,
                exclusive_aterms = exclusive_aterms,
                family_finalize = family_finalize, extra_pars = extra_pars,
                drop_intercept = isTRUE(drop_intercept),
                structure = structure)
  # added only when given, so every family that declares neither keeps
  # the slot names, and the partial matches of `$` on them, it had
  if (!is.null(aterm_data)) slots[["aterm_data"]] <- aterm_data
  if (!is.null(simplex_pars)) slots[["simplex_pars"]] <- simplex_pars
  if (!is.null(mi_chart)) {
    ok <- c("identity", "log", "logit", "circle", "no_mode")
    if (!is.character(mi_chart) || length(mi_chart) != 1L ||
          !mi_chart %in% ok) {
      frm_stop("frmtmb_family(mi_chart =) must be one of ",
               paste0("\"", ok, "\"", collapse = ", "), ", not ",
               arg_desc(mi_chart), call. = FALSE)
    }
    slots[["mi_chart"]] <- mi_chart
  }
  if (!is.null(tier)) {
    check_string_choice(tier, "tier", family_tier_levels)
    slots[["tier"]] <- tier
  }
  if (!is.null(admissible)) {
    if (!is.function(admissible)) {
      frm_stop("frmtmb_family(admissible =) must be a function (y, dpars, ",
               "aterms) returning TRUE or FALSE, or NULL, not ",
               arg_desc(admissible), call. = FALSE)
    }
    slots[["admissible"]] <- admissible
  }
  # base::structure(), spelled out: the `structure` ARGUMENT above masks
  # the base function inside this body
  base::structure(
    slots,
    class = "frmtmb_family",
    # the package whose code built the family: a refusal core raises
    # about this family's declarations is that package's
    # (?frmtmb-conditions). An attribute, so the list's names and the
    # partial matches of `$` on them do not move.
    frmtmb_package = frm_env_package(parent.frame())
  )
}

#' @rdname frmtmb_family
#' @export
custom_family <- frmtmb_family

#' The names brms reads off a family object for its links. They are not
#' stored on a `frmtmb_family`: `$` computes them from `links` at the
#' moment they are read.
#'
#' Storing them was tried first and went stale through every write path
#' that does not dispatch to a replacement method with a character name
#' (`[<-`, a numeric `[[<-`, an unclass-and-rebuild), and a fit saved
#' before they existed errored on `$link`.
#' A value computed
#' at read time has no copy to go stale and needs nothing saved.
#'
#' @noRd
family_link_view_names <- function(x) {
  c("link", "linkfun", "linkinv",
    paste0("link_", family_link_secondary(x)))
}

#' The parameters that get a `link_<dpar>`: every one but the mean, and
#' for a family whose categories share one joint link (categorical,
#' multinomial) not the per-category predictors either, whose `identity`
#' in `links` is where the softmax starts rather than their scale.
#'
#' @noRd
family_link_secondary <- function(x) {
  dpars <- .subset2(x, "dpars")
  out <- setdiff(dpars, "mu")
  if (family_joint_link(x)) out <- setdiff(out, .subset2(x, "primary_dpars"))
  out
}

#' brms's `is_polytomous()`, for the families this package has: the
#' response is a category (ordinal, categorical), a vector of counts
#' over categories (multinomial, dirichlet_multinomial) or a composition
#' over them (the simplex families). brms refuses a predictive error and
#' `pp_check(type = "error_binned")` for every one of them.
#'
#' @noRd
fam_is_polytomous <- function(fam) {
  isTRUE(fam[["type"]] %in% c("ordinal", "categorical")) ||
    fam_is_multinomial(fam) ||
    !is.null(fam[["simplex"]])
}

#' @noRd
family_joint_link <- function(x) {
  identical(.subset2(x, "type"), "categorical") ||
    isTRUE(.subset2(x, "family") %in% multinomial_families) ||
    !is.null(.subset2(x, "joint_link"))
}

#' The value of one of brms's link fields, read from `links`.
#'
#' `link` is the mean's link name; an ordinal family reports the
#' distribution function its thresholds are read through, a joint-link
#' family "logit", and a family with no `mu` (a mixture) "identity", which
#' are brms's values. A link still spelled as a string, as an extension
#' writes one inside `family_finalize()`, is resolved for its functions;
#' an unknown name gives `NULL` functions and is left to frame assembly,
#' which refuses it with the dpar named.
#'
#' @noRd
family_link_view <- function(x, name) {
  links <- .subset2(x, "links")
  lk_name <- function(lk) {
    nm <- if (is.list(lk)) lk[["name"]] else lk
    if (is.character(nm) && length(nm) == 1L) nm else NA_character_
  }
  if (startsWith(name, "link_")) {
    return(lk_name(links[[substring(name, 6L)]]))
  }
  ol <- .subset2(x, "ord_link")
  main <- if (!is.null(ol)) {
    ol
  } else if (family_joint_link(x)) {
    # a simplex family names its own: logistic_normal()'s is identity
    .subset2(x, "joint_link") %||% "logit"
  } else if ("mu" %in% .subset2(x, "dpars")) {
    # NULL when the object has lost its links: reported as NA, not as a
    # link the family does not carry
    links[["mu"]]
  } else {
    "identity"
  }
  if (identical(name, "link")) return(lk_name(main))
  obj <- if (is.list(main)) main else {
    tryCatch(get_link(main), error = function(e) NULL)
  }
  obj[[name]]
}

#' Family object field access
#'
#' A family object is a list, and `$` on a list PARTIAL-matches: before
#' frmtmb answered brms's field names, `student()$link` returned the
#' `links` list rather than the link name brms code expects.
#'
#' `$` on a `frmtmb_family` answers brms's link fields, `link`, `linkfun`,
#' `linkinv` and `link_<dpar>` for every parameter but the mean, by
#' reading `links` at the moment of the call, so they always describe the
#' links the fit uses, however the object was edited and whenever it was
#' saved. Every other name matches exactly. A name that is only the
#' prefix of one field is an error naming that field, and a name that
#' matches nothing is `NULL`, as on any list, except the CDF slot's
#' former name, which is an error naming `cdf`. The name of a slot that
#' [frmtmb_family()] defines is `NULL` when the object does not hold it,
#' even where it is the prefix of another field (`cdf` of `cdf_log`).
#'
#' The link fields are not elements of the list, so `names()`, `[[` and
#' `str()` do not show them. An element stored under one of those names
#' is refused when it is read, because `$` would otherwise have to choose
#' between it and the links the fit actually applies.
#'
#' @param x A `frmtmb_family`.
#' @param name The field name.
#' @return The field.
#' @examples
#' fam <- beta_binomial()
#' fam$link
#' fam$link_phi
#' try(fam$link_p)   # a prefix of link_phi, refused
#' @name frmtmb_family-access
#' @keywords internal
NULL

#' @rdname frmtmb_family-access
#' @export
`$.frmtmb_family` <- function(x, name) {
  nms <- names(x)
  # Every derived field is spelled `link`, `linkfun`, `linkinv` or
  # `link_*`, so any other exact name is a stored element whatever the
  # dpars are. Returning it before the view names are built from the
  # dpars removes most of the cost of a read.
  if (!(name %in% c("link", "linkfun", "linkinv") ||
        startsWith(name, "link_")) && name %in% nms) {
    return(.subset2(x, name))
  }
  view <- family_link_view_names(x)
  if (name %in% view) {
    if (name %in% nms) {
      frm_stop("This family object stores an element named `", name, "`, ",
               "which is one of the link fields `$` derives from `links`. ",
               "Remove the element and set the link in `links` instead",
               call. = FALSE)
    }
    return(family_link_view(x, name))
  }
  if (name %in% nms) return(.subset2(x, name))
  hit <- c(nms, view)[startsWith(c(nms, view), name)]
  # an extension that still reads the slot's former name would get NULL,
  # which every reader takes to mean "no CDF"
  if (identical(name, old_cdf_slot)) {
    frm_stop("A family object has no field `", old_cdf_slot, "`, the CDF ",
             "slot's former name. The slot is `cdf`, which returns F(q) ",
             "on the probability scale", call. = FALSE,
             class = "frmtmb_cdf_slot_renamed")
  }
  # A slot frmtmb_family() defines is a field whether or not this object
  # still holds it (assigning NULL drops an element), so its absence is
  # NULL, not the prefix of another slot: `cdf` is a prefix of `cdf_log`
  if (name %in% setdiff(names(formals(frmtmb_family)), "...")) return(NULL)
  if (length(hit) == 1L) {
    frm_stop("A family object has no field `", name, "`. `$` would have ",
             "partial-matched `", hit, "`, and it does not do that on a ",
             "family: write `$", hit, "` if that is the field you mean",
             call. = FALSE)
  }
  NULL
}

#' Make a response validator that rejects any value less than or equal
#' to zero. The families with support on `(0, Inf)` use it so a bad
#' response fails at assembly time with the family name in the message.
#'
#' @noRd
positive_y <- function(name) {
  force(name)
  function(y, aterms) {
    if (any(y <= 0)) {
      frm_stop(name, ": response must be strictly positive", call. = FALSE)
    }
  }
}

#' Make a response validator that rejects a response which is not a
#' non-negative integer. The count families use it.
#'
#' @noRd
count_y <- function(name) {
  force(name)
  function(y, aterms) {
    if (any(y < 0) || any(y != round(y))) {
      frm_stop(name, ": response must be non-negative integers", call. = FALSE)
    }
  }
}

# --- Robust (linear-predictor scale) density inputs ------------------
#
# The dpar contract hands a log-density the INVERSE-LINKED value, which
# is what every numeric post-fit path wants. On the tape it throws away
# the far tail: plogis(40) is exactly 1, so `1 - mu` is exactly 0 and a
# binomial log-density is -Inf where the truth is -40, with a gradient
# of NaN. `build_objective()` therefore stores the linear predictor
# beside each dpar under `.eta_<dpar>`, and the accessors below recover
# the quantity a robust density needs from it. Off the tape the entries
# are absent and every accessor returns the plain form. That is correct
# there, because nothing off the tape is differentiated.

#' Resolve the `link` argument of a public accessor.
#'
#' A family outside frmtmb usually holds only the NAME it wrote in
#' `links = list(coh = "logit")`, since [get_link()] is not part of the
#' public surface, so a name is resolved here rather than making that
#' family carry a link object it has no way to build.
#'
#' An object goes through [get_link()] too, rather than being taken on
#' trust. A list that is not an frmtmb link carries no `logit_eta` and
#' no `log_eta`, so trusting it means falling back to the plain
#' arithmetic and returning `-Inf` where the accessor exists to return
#' -40, with nothing said. `stats::make.link("logit")` is exactly such
#' a list: it spells the derivative `mu.eta` where the contract here is
#' `mu_eta`. The validation costs about 26 us, and a density runs in R
#' once per tape build rather than once per iteration, so it is paid
#' once per fit.
#'
#' @noRd
robust_link <- function(link, dpar) {
  get_link(link, dpar = dpar)
}

#' The value of one dpar, or a refusal that names it.
#'
#' `dpars[[dpar]]` is `NULL` for a name that is not there, and `NULL`
#' propagates instead of stopping: `1 - NULL` is `numeric(0)`, so
#' [dpar_complement()] answered a misspelled dpar with an empty density
#' term and no message. The name is written in the family author's own
#' source, so the refusal says which one was not found and what was.
#'
#' @noRd
robust_dpar_value <- function(dpars, dpar, what) {
  v <- dpars[[dpar]]
  if (is.null(v)) {
    have <- setdiff(names(dpars), grep("^\\.eta_", names(dpars),
                                       value = TRUE))
    frm_stop(what, "(): `dpars` has no distributional parameter '", dpar,
             "'. It carries: ", paste(have, collapse = ", "), call. = FALSE)
  }
  v
}

#' The log-odds behind a probability dpar, on the linear-predictor
#' scale, or NULL when the objective did not supply the linear predictor
#' or the dpar's link has no exact log-odds form (identity, inverse).
#'
#' PARTIAL on purpose, and internal for the same reason: the NULL is how
#' a core family switches between two whole density EXPRESSIONS, which
#' is more than the public accessors offer. A family that only needs the
#' quantity uses [dpar_log_complement()] or [dpar_complement()], which
#' fold the fallback in.
#'
#' @noRd
robust_logit <- function(dpars, link, name = "mu") {
  e <- dpars[[paste0(".eta_", name)]]
  if (is.null(e) || is.null(link$logit_eta)) return(NULL)
  link$logit_eta(e)
}

#' The log mean behind a positive-mean dpar, on the linear-predictor
#' scale, or NULL as in [robust_logit()]. Only the log link supplies it,
#' where it is the linear predictor itself.
#'
#' @noRd
robust_logmu <- function(dpars, link, name = "mu") {
  e <- dpars[[paste0(".eta_", name)]]
  if (is.null(e) || is.null(link$log_eta)) return(NULL)
  link$log_eta(e)
}

#' Exact distributional parameters for a custom density
#'
#' The `dpars` list a [frmtmb_family()] log-density is handed carries
#' each distributional parameter on its own response scale. That is what
#' a density can usually use directly, and it is not enough in the tail.
#' An inverse link SATURATES: `stats::plogis(eta)` is exactly one in
#' double precision from `eta = 36.7368005696771` upward, so a density
#' that forms `1 - mu` by subtraction gets exactly zero there and
#' returns `NaN` for the value AND for the gradient, where the truth is
#' an ordinary large negative number. Below that point the subtraction
#' is not fatal, only wrong: the complement it forms is off by 1.0e-3
#' relative at `eta = 30`.
#'
#' The linear predictor never saturated. [frm()] stores it beside each
#' distributional parameter while the objective is taped, and these
#' four accessors recover from it the quantity the density needs.
#' Write a density over them instead of over `log(mu)`, `log(1 - mu)`
#' and `1 - mu`.
#'
#' \describe{
#'   \item{`dpar_log()`}{`log(x)`, for a dpar that must stay positive
#'     (a `shape`, a `phi`, a `sigma`) and for one on the unit
#'     interval alike.}
#'   \item{`dpar_log1m()`}{`log(1 - x)` for a dpar on the unit
#'     interval: a `zi` or `hu` gate, a probability, a coherence. This
#'     is the term that dies first, and it stays finite and exactly
#'     differentiable at a value the optimizer has pushed against 1.}
#'   \item{`dpar_log_complement()`}{Both of the above at once, as `l`
#'     and `l1m`, from ONE log odds, for a density that needs the pair.
#'     A mixture gate does. Take a one-sided function when you need
#'     one term. The pair records a second `RTMB::logspace_add()` over
#'     the whole response and the tape REPLAYS it on every gradient
#'     evaluation: at 1000 rows the accessor tapes 14002 AD nodes
#'     against 10002, and one gradient sweep of the `cross_wishart()`
#'     density costs 633 us against 480 us. What you are not paying
#'     for is the R call, which happens once per fit, when the tape is
#'     built.}
#'   \item{`dpar_complement()`}{`x` as `p` and `1 - x` as `q`, for a
#'     density that needs the natural scale. You call it for `q`; `p`
#'     comes back with it because one log-odds gives both, and a pair
#'     taken from one source cannot disagree with itself.}
#' }
#'
#' @section How far this reaches:
#' The relative error of the plain arithmetic on a logit gate,
#' against what these accessors return, at the linear predictors an
#' optimizer can visit. One process, the log-scale form as the
#' reference:
#'
#' \tabular{lrr}{
#'   \strong{eta} \tab \strong{`1 - plogis(eta)`} \tab
#'     \strong{`log(1 - plogis(eta))`} \cr
#'   20 \tab 3.6e-08 \tab 1.8e-09 \cr
#'   30 \tab 1.0e-03 \tab 3.4e-05 \cr
#'   36 \tab 4.3e-02 \tab 1.2e-03 \cr
#'   36.7368005696771 \tab 1 (exactly 0) \tab 1.9e-02 \cr
#'   40 \tab 1 (exactly 0) \tab Inf, the log is -Inf \cr
#'   700 \tab 1 (exactly 0) \tab Inf, the log is -Inf
#' }
#'
#' The plain form does not fail suddenly. It loses digits from
#' `eta = 20`, is down to three at 30 and to one at 36, and only
#' then becomes `-Inf` with a `NaN` gradient. A fit that walks out
#' there converges to a floored likelihood without a word.
#'
#' @section On the tape and off it:
#' The `.eta_` entries exist only while the objective is taped. Your
#' density reads them exactly once, when the tape is built; what runs
#' on every gradient sweep after that is the arithmetic that read
#' RECORDED, not your R code. Anywhere else the dpar values arrive
#' alone, every accessor falls back to the plain arithmetic, and that
#' is correct because nothing outside the tape is differentiated.
#'
#' Anywhere else is a smaller place than it sounds. `fitted()`,
#' `predict()`, `logLik()`, `simulate()` and `vcov()` do not evaluate
#' the density at all: they read `post$mean_fn`, the link, the
#' optimizer's own value and `sim`. What can reach these accessors off
#' the tape is a family's OWN numeric helpers, `post$dev_fn` and
#' `post$var_fn` among them, and [check_custom_family()]. Counted on a
#' fitted `cross_wishart()`, whose deviance helper is the one that
#' calls them, fourteen post-fit entry points reach the arithmetic
#' exactly once between them, through `residuals(type = "deviance")`.
#'
#' **Test your density on both paths.** A family author who exercises
#' only the off-tape path never runs the branch these accessors exist
#' for, and a density that is wrong on the tape still fits: it converges
#' to the wrong place, or dies at `NA/NaN gradient evaluation` with
#' nothing naming the cause. Build the on-tape list by hand to test it,
#' as the example below does, and put the value under
#' `.eta_<dpar>` yourself for that one purpose.
#'
#' @section The `.eta_` entries are not the API:
#' `.eta_<dpar>` is a reserved name, and reading it directly is not
#' supported even though you can see it in `dpars`. It holds the linear
#' predictor on the LINK scale, so what it means depends on the dpar's
#' link, and a density that assumes one link reads a different quantity
#' the moment the family gains a `link_<dpar>` argument. `-log1p(exp(e))`
#' is `log(1 - x)` on a logit and is nothing at all on an identity link;
#' `e` is `log(x)` on a log link and is not on a softplus. The accessors
#' take the link and branch on what it can supply, which is why they
#' take it as an argument and why it is not optional. Whether an entry
#' is present is also a property of the phase, not of the model, and
#' folding that branch in is most of what these do.
#'
#' @section If you need the raw log odds:
#' There is no accessor for it, and there does not need to be:
#' `dpar_log(d, p, lk) - dpar_log1m(d, p, lk)` reconstructs it. Measured
#' on a logit at `eta` in `{-700, -40, 0, 40, 700}` the absolute error
#' is 0, and it peaks at 5.0e-17 near `eta = 0` where the two terms
#' nearly cancel. A density term linear in the natural parameter cares
#' about that absolute error, not the relative one.
#'
#' @param dpars The named list of distributional parameters the density
#'   was handed. Read it by name, never by position.
#' @param dpar The name of the distributional parameter to read, as
#'   `dpars` names it: `"mu"`, `"zi"`, `"shape"`.
#' @param link That dpar's OWN link, as the link name your family gave
#'   in `links = ` (`"logit"`) or as a link object. It is not optional:
#'   the linear predictor is on the link scale, so nothing can be
#'   recovered from it without knowing which link put it there.
#' @return `dpar_log()` and `dpar_log1m()` a numeric or advector
#'   vector. The other two a list of two such vectors: `l` and `l1m`
#'   for `dpar_log_complement()`, which are what the two one-sided
#'   functions return, and `p` and `q` for `dpar_complement()`.
#' @seealso [frmtmb_family()] for the density these serve,
#'   [frmtmb-links] for which links carry an exact form and which fall
#'   back, and [frmtmb-extension-api] for the accessors a family uses
#'   AFTER a fit, at the estimates
#' @examples
#' # a gate at plogis(40), which is exactly 1 in double precision
#' on_tape <- list(zi = stats::plogis(40), .eta_zi = 40)
#' off_tape <- list(zi = stats::plogis(40))
#'
#' # the value a density needs, and what the subtraction gives instead
#' dpar_log1m(on_tape, "zi", "logit")
#' log(1 - off_tape$zi)
#'
#' # off the tape the entry is absent and the plain form comes back
#' dpar_log1m(off_tape, "zi", "logit")
#'
#' # both terms from one log odds, for a density that needs the pair
#' unlist(dpar_log_complement(on_tape, "zi", "logit"))
#'
#' # the log of a positive dpar, through that dpar's own link
#' dpar_log(list(shape = exp(3), .eta_shape = 3), "shape", "log")
#' dpar_log(list(shape = log1p(exp(3)), .eta_shape = 3), "shape",
#'          "softplus")
#'
#' # a density written over the pair rather than over 1 - mu
#' d <- list(mu = stats::plogis(40), .eta_mu = 40)
#' mp <- dpar_complement(d, "mu", "logit")
#' c(p = mp$p, q = mp$q)
#' @name frmtmb-robust-dpars
NULL

#' @rdname frmtmb-robust-dpars
#' @export
dpar_log <- function(dpars, dpar, link) {
  lk <- robust_link(link, dpar)
  lm <- robust_logmu(dpars, lk, dpar)
  if (!is.null(lm)) return(lm)
  # A unit-interval dpar has no log mean; it has a log odds, and log(x)
  # comes out of that exactly. Without this branch the same call that
  # is exact at eta = -800 on a log link returns -Inf on a logit, where
  # plogis(-800) is exactly 0. One function, two answers, would have
  # been a trap of its own.
  lo <- robust_logit(dpars, lk, dpar)
  if (!is.null(lo)) return(log_inv_logit(lo))
  log(robust_dpar_value(dpars, dpar, "dpar_log"))
}

#' @rdname frmtmb-robust-dpars
#' @export
dpar_log1m <- function(dpars, dpar, link) {
  lo <- robust_logit(dpars, robust_link(link, dpar), dpar)
  # log1p(-p), not log(1 - p): see dpar_log_complement() below
  if (is.null(lo)) {
    return(log1p(-robust_dpar_value(dpars, dpar, "dpar_log1m")))
  }
  log1m_inv_logit(lo)
}

#' @rdname frmtmb-robust-dpars
#' @export
dpar_log_complement <- function(dpars, dpar, link) {
  lo <- robust_logit(dpars, robust_link(link, dpar), dpar)
  if (is.null(lo)) {
    # log1p(-p), not log(1 - p). The two are bit-identical from
    # p = 0.25 up, where `1 - p` is exact, so this buys nothing at the
    # saturating end. It buys the OTHER boundary, which a gate reaches
    # just as often: at p = 1e-17 the subtraction rounds `1 - p` to 1
    # and log(1 - p) is exactly 0, where the value is -1e-17. Measured
    # over 800 points spread through (0, 1), the two spellings differ
    # at 397 of them and every one has p < 0.1.
    p <- robust_dpar_value(dpars, dpar, "dpar_log_complement")
    return(list(l = log(p), l1m = log1p(-p)))
  }
  list(l = log_inv_logit(lo), l1m = log1m_inv_logit(lo))
}

#' @rdname frmtmb-robust-dpars
#' @export
dpar_complement <- function(dpars, dpar, link) {
  lo <- robust_logit(dpars, robust_link(link, dpar), dpar)
  if (is.null(lo)) {
    mu <- robust_dpar_value(dpars, dpar, "dpar_complement")
    return(list(p = mu, q = 1 - mu))
  }
  list(p = exp(log_inv_logit(lo)), q = exp(log1m_inv_logit(lo)))
}

#' `P(a < Z < b)` for standard normal bounds. `pnorm(b) - pnorm(a)`
#' loses every significant digit when both bounds sit in the upper tail,
#' which is exactly where truncated means are computed; the mirrored
#' form keeps full precision there.
#'
#' @noRd
pnorm_diff <- function(a, b) {
  ifelse(a > 0,
         stats::pnorm(-a) - stats::pnorm(-b),
         stats::pnorm(b) - stats::pnorm(a))
}

#' Residual SD including a known `se()` component (meta-analysis):
#' `se()` alone replaces `sigma`; `se(x, sigma = TRUE)` adds them in
#' quadrature.
#'
#' @noRd
resid_sd <- function(sigma, aterms) {
  if (is.null(aterms[["se"]])) return(sigma)
  if (isTRUE(aterms[["se_sigma"]])) sqrt(sigma^2 + aterms[["se"]]^
    2) else aterms[["se"]]
}

#' The number of trials a binomial-type family reads, or a refusal that
#' names the term.
#'
#' Frame assembly refuses a binomial-type model without `trials()`
#' (`check_trials_given()`), so a missing value here is a caller that
#' built the term list without it. One trial in its place is the reason
#' `predict(newdata =)` drew 0/1 counts where newdata held 1000 trials,
#' and raised nothing.
#'
#' @noRd
aterm_trials <- function(aterms, family) {
  tr <- aterms[["trials"]]
  if (is.null(tr)) {
    frm_stop(family, ": the number of trials, trials(), did not reach ",
             "the family, and one trial is no stand-in for it. Give ",
             "newdata the variable trials() reads", call. = FALSE)
  }
  tr
}

#' Refuse a term list that lacks what the family declares it cannot do
#' without, `frmtmb_family(required_aterms =)`, at the post-fit entry
#' points (`sim_response()`, `response_mean()`).
#'
#' Frame assembly enforces the declaration on the data, but every
#' post-fit path builds its own list. Where one dropped a term, a
#' custom family's simulator met `NULL` and stopped in `rbinom()`'s
#' "invalid arguments", or gave a zero-length answer. A term that no
#' post-fit path evaluates on newdata (`weights()`, `cens()`, `mi()`)
#' is not asked for, as a declaration naming one would otherwise refuse
#' every prediction.
#'
#' @noRd
check_family_aterms <- function(fam, aterms) {
  miss <- Filter(function(g) {
    !any(g %in% names(aterms)) && !any(g %in% newdata_unread_aterms)
  }, required_aterm_groups(fam[["required_aterms"]]))
  if (!length(miss)) return(invisible(NULL))
  needs <- vapply(miss, function(g) {
    paste(paste0("`", g, "`"), collapse = " or ")
  }, "")
  spell <- vapply(miss, function(g) aterm_spelling(g[[1L]]), "")
  frm_stop(fam[["family"]], ": ", paste(needs, collapse = ", "),
           " did not reach the family, which declares that it cannot do ",
           "without ", if (length(miss) > 1L) "them" else "it",
           ". Give newdata the variable that ",
           paste(spell, collapse = " and "), " reads", call. = FALSE,
           package = frm_family_package(fam))
}

#' `trunc()` bounds from an aterm-value list as a pair of length-n
#' numeric vectors, or `NULL` when the response is not truncated. An
#' absent bound is the family's unbounded default; the per-family
#' truncated means all handle the infinities.
#'
#' @noRd
trunc_bounds <- function(aterms, n) {
  lb <- aterms[["trunc_lb"]]
  ub <- aterms[["trunc_ub"]]
  if (is.null(lb) && is.null(ub)) return(NULL)
  list(lb = rep(lb %||% -Inf, length.out = n),
       ub = rep(ub %||% Inf, length.out = n))
}

# On a truncated response this is E[Y | lb <= Y <= ub], the quantity
# fitted(), residuals() and frm_linpred(type = "response") report; per-dpar
# predictions stay untruncated, because they describe the latent
# parameter rather than the observable.

#' @rdname frmtmb-extension-api
#' @export
response_mean <- function(fam, dpars, aterms) {
  require_model_packages(fam)
  check_family_aterms(fam, aterms)
  mu <- if (!is.null(fam[["post"]]$mean_fn)) {
    fam[["post"]]$mean_fn(dpars, aterms)
  } else if ("mu" %in% names(dpars)) {
    # the convention custom_family() writes down: no mean function, the
    # mean is mu
    dpars[["mu"]]
  } else {
    # a family with neither has no mean, and reporting its first
    # parameter as one reported a race model's drift rate
    frm_stop("family '", fam[["family"]], "' declares no mean: it has no dpar ",
             "named mu and no post$mean_fn, so fitted() and ",
             "frm_linpred(type = \"response\") have nothing to return. ",
             "Ask for type = \"link\" or a dpar by name.", call. = FALSE,
             package = frm_family_package(fam))
  }
  tb <- trunc_bounds(aterms, length(mu))
  if (is.null(tb)) return(mu)
  tmf <- fam[["post"]]$trunc_mean_fn
  if (is.null(tmf)) {
    frm_stop("Family '", fam[["family"]], "' has no truncated mean; ",
             "fitted(), residuals() and frm_linpred(type = \"response\") ",
             "would report the untruncated mean", call. = FALSE,
             package = frm_family_package(fam))
  }
  if (identical(fam[["type"]], "discrete")) {
    # the counts a bound that is not a whole number admits, as the
    # likelihood's window reads them (trunc_edges())
    tb$lb <- ceiling(tb$lb)
    tb$ub <- floor(tb$ub)
  }
  tmf(dpars, aterms, tb$lb, tb$ub)
}

# --- Unit deviances ---
#
# d_i = 2 * (loglik of the saturated fit - loglik at the fitted value),
# with the dispersion parameter held at its estimate, which is the
# quantity glm() calls the unit deviance. Families that are exponential
# dispersion models reproduce stats::glm()'s dev.resids exactly; the
# rest (negbinomial, beta, tweedie) use the same saturated-likelihood
# definition at a fixed shape.

#' `y log(y / mu)` under the `0 log 0 = 0` convention the saturated fit
#' needs at a zero count.
#'
#' @noRd
ylogy_mu <- function(y, mu) ifelse(y > 0, y * log(y / mu), 0)

#' Negative-binomial unit deviance at a given size (shape). nbinom1
#' feeds it the row's own size `mu / phi`.
#'
#' @noRd
nbinom_deviance <- function(y, mu, size) {
  2 * (ylogy_mu(y, mu) - (y + size) * log((y + size) / (mu + size)))
}

#' Binomial unit deviance on COUNTS out of `size` trials; both terms
#' vanish at the boundaries `y = 0` and `y = size`.
#'
#' @noRd
binomial_deviance <- function(y, mu, size) {
  2 * (ylogy_mu(y, size * mu) + ylogy_mu(size - y, size * (1 - mu)))
}

#' Gamma unit deviance; also the exponential one (shape fixed at 1).
#'
#' @noRd
gamma_deviance <- function(y, mu) 2 * ((y - mu) / mu - log(y / mu))

#' Families that define a unit deviance, for the `residuals()` refusal
#' message. Read off the registry so the list cannot drift; the
#' constructors that need arguments (multinomial) simply drop out.
#'
#' @noRd
deviance_family_names <- function() {
  nms <- names(family_registry)
  ok <- vapply(nms, function(nm) {
    fam <- tryCatch(family_registry[[nm]](), error = function(e) NULL)
    !is.null(fam) && !is.null(fam[["post"]]$dev_fn)
  }, TRUE)
  sort(unique(nms[ok]))
}

#' Deviance residuals: `sign(y - E[Y]) * sqrt(w_i d_i)`. Weights
#' multiply the unit deviance, as in `glm()`. A truncated or censored
#' response is refused: the fitted likelihood is not the family's own
#' density there, so the saturated comparison the unit deviance is built
#' on does not describe the model that was estimated.
#'
#' @noRd
deviance_residuals <- function(fam, y, dpars, aterms, n) {
  dev <- fam[["post"]]$dev_fn
  if (is.null(dev)) {
    frm_stop("residuals(type = \"deviance\") is not available for family '",
             fam[["family"]], "': it has no standard unit deviance. Families ",
             "with one: ", paste(deviance_family_names(), collapse = ", "),
             ". Use type = \"osa\" or dharma_residuals() instead.",
             call. = FALSE,
             package = frm_family_package(fam))
  }
  if (!is.null(trunc_bounds(aterms, n))) {
    frm_stop("residuals(type = \"deviance\") is not defined for a trunc()ed ",
             "response: the unit deviance compares against the untruncated ",
             "family, not the likelihood the model was fitted with. Use ",
             "type = \"osa\", which builds its CDF on [lb, ub]", call. = FALSE)
  }
  if (!is.null(aterms[["cens"]]) && any(aterms[["cens"]] != 0)) {
    frm_stop("residuals(type = \"deviance\") is not defined on a cens()ed ",
             "response: a censored row observes an event, not a value, so it ",
             "has no unit deviance. Use type = \"osa\"", call. = FALSE)
  }
  d <- dev(y, dpars, aterms)
  w <- aterms[["weights"]] %||% 1
  # rounding can push an exactly saturated row a few ulps below zero
  sign(y - response_mean(fam, dpars, aterms)) * sqrt(pmax(w * d, 0))
}

#' Per-observation subset of dpar / aterm vectors, for resampling the
#' rows a rejection step has not accepted yet.
#'
#' @noRd
subset_obs <- function(x, idx, n) {
  lapply(x, function(v) {
    if (is.numeric(v) && length(v) %in% c(1L, n)) {
      rep(v, length.out = n)[idx]
    } else {
      v
    }
  })
}

#' One simulated response vector, respecting `trunc()` bounds by
#' rejection: out-of-bounds draws are redrawn until every row is inside
#' its own interval. A row that rejection has not filled after `inv_after`
#' passes is drawn by inverting its CDF (`sim_trunc_inverse()`), for a
#' family of this package's that has one: a valid truncated fit may put
#' a row's mean far outside its window, and a weibull fit with a
#' `diag()` term left 1 of 120 rows unfilled after 100 passes. Another
#' package's family keeps rejection alone, because its CDF slots may
#' read the call for other purposes (the frmtmb.eam Wiener families'
#' are a boundary's), and the cap reports the acceptance rate instead
#' of spinning.
#'
#' @noRd
sim_response <- function(fam, dpars, aterms, n, max_iter = 100L,
                         extra = NULL, inv_after = 20L) {
  check_family_aterms(fam, aterms)
  # families whose draws need parameters outside the dpar system
  # (ordinal thresholds) declare a fourth argument; the rest keep the
  # three-argument contract
  fam_sim <- if (length(formals(fam[["sim"]])) >= 4L) {
    function(dp, av, nn) fam[["sim"]](dp, av, nn, extra)
  } else {
    fam[["sim"]]
  }
  y <- fam_sim(dpars, aterms, n)
  tb <- trunc_bounds(aterms, n)
  if (is.null(tb)) return(y)
  drawn <- n
  bad <- which(y < tb$lb | y > tb$ub)
  it <- 0L
  # a family with extra parameters may read its CDF from a design built
  # at the recorded bounds, as frmtmb.survival's cox() does, so a
  # bisection point has no row in it
  cdf <- fam_cdf_slot(fam)
  invert <- identical(frm_family_package(fam), "frmtmb") &&
    is.null(fam[["extra_pars"]]) &&
    (!is.null(fam[["cdf_log"]]) || !is.null(cdf))
  while (length(bad)) {
    it <- it + 1L
    if (invert && it > inv_after) {
      y[bad] <- sim_trunc_inverse(fam, dpars, aterms, n, bad, tb$lb, tb$ub,
                                  extra)
      break
    }
    if (it > max_iter) {
      frm_stop("trunc(): rejection sampling did not fill ", length(bad),
               " of ", n, " rows in ", max_iter, " passes (acceptance rate ",
               format((n - length(bad)) / drawn, digits = 2),
               "). The bounds exclude nearly all of the fitted ",
               "distribution's mass.", call. = FALSE)
    }
    drawn <- drawn + length(bad)
    yb <- fam_sim(subset_obs(dpars, bad, n), subset_obs(aterms, bad, n),
                  length(bad))
    y[bad] <- yb
    bad <- bad[yb < tb$lb[bad] | yb > tb$ub[bad]]
  }
  y
}

# --- the structured simulator contract --------------------------------
#
# `fam$sim(dpars, aterms, n)` is stateless and ROWWISE: it sees one
# column of numbers per distributional parameter and draws each row on
# its own. Three model classes cannot be written that way.
#
#   - family-level EXTRAS. An lca() draw needs the item-profile
#     parameters, which live outside the dpar system. That case already
#     has an answer: a four-argument `sim` receives the extra vector.
#   - GROUP or TIME structure. A group-level mixture draws one class per
#     GROUP, and an hmm() draw walks a Markov chain per SEQUENCE. Both
#     structures are resolved at frame-assembly time and live on the
#     frame, as the structured family's `blocks` entry, not on the
#     family object.
#   - CROSS-ROW dependence. An autocor residual is one multivariate draw
#     per group, so no per-row simulator exists at all.
#
# `fam$sim_ctx(ctx)` is the extension: one function per family, taking a
# CONTEXT that carries the fit-like object as well as the evaluated
# dpars. The context is built the same way from all three entry points -
# `simulate()` on a fit, `posterior_predict()` on one draw (where
# `draws_fit_at()` makes a real fit out of it), and `frm_simulate()` on
# the de novo shim - so a structured family has exactly ONE
# implementation and every entry point reaches it.
#
# `[[ ]]`, never `$`, on the context and on frame fields: `$` partial
# matching once let a `ctx$mix` read return the group structure instead.

#' The simulation context: everything a simulator may read, assembled
#' identically from a fit, from one posterior draw, and from the de novo
#' shim. `fit` is any object carrying `spec`, `frame` and `estimates`.
#'
#' @noRd
sim_context <- function(fit, rspec, dpars, aterms = NULL, n = NULL,
                        extra = NULL, max_iter = NULL) {
  resp <- rspec[["resp_name"]]
  frame <- fit[["frame"]]
  list(fit = fit,
       family = rspec[["family"]],
       rspec = rspec,
       resp = resp,
       dpars = dpars,
       aterms = aterms %||% frame[["aterm_values"]][[resp]] %||% list(),
       n = n %||% frame[["n_obs"]],
       # a multivariate fit's extras are namespaced by response; the
       # simulator reads its own block under its family's names
       extra = resp_extras(frame, extra %||% fit_extras(fit), resp),
       autocor = frame[["autocor"]][[resp]],
       # the rejection-sampling limit a trunc()ed response needs, which
       # predict() exposes as brms's `ntrys`; absent means the
       # simulator's own default
       max_iter = max_iter,
       block = frame_block_of(frame, resp))
}

#' The family's structured simulator, from its structure or, for a
#' family that has one without a structure, from its own slot.
#'
#' @noRd
fam_sim_ctx <- function(fam) {
  fam_structure(fam)[["sim_ctx"]] %||% fam[["sim_ctx"]]
}

#' Whether a family can simulate at all, by either half of the contract.
#'
#' @noRd
sim_can <- function(fam) {
  !is.null(fam[["sim"]]) || !is.null(fam_sim_ctx(fam))
}

#' The family's own explanation for having no simulator, appended by
#' whichever entry point refused. Empty for a family that simply has not
#' been given one yet.
#'
#' @noRd
sim_note <- function(fam) {
  note <- fam[["sim_refusal"]]
  if (is.null(note)) "" else paste0(". ", note)
}

#' Whether the draws of this context come whole rather than row by row,
#' which is what makes `trunc()` rejection and `newdata` inapplicable.
#'
#' @noRd
sim_is_structured <- function(ctx) {
  !is.null(ctx[["autocor"]]) || !is.null(fam_sim_ctx(ctx[["family"]]))
}

#' One simulated response for a context: the single implementation every
#' entry point calls. Cross-row structure is resolved first (a residual
#' correlation belongs to the frame, not to the family), then the
#' family's structured simulator, then the rowwise contract.
#'
#' @noRd
sim_draw <- function(ctx) {
  require_model_packages(ctx[["family"]])
  ac <- ctx[["autocor"]]
  sf <- fam_sim_ctx(ctx[["family"]])
  if (is.null(ac) && is.null(sf)) {
    return(sim_response(ctx[["family"]], ctx[["dpars"]], ctx[["aterms"]],
                        ctx[["n"]],
                        max_iter = ctx[["max_iter"]] %||% 100L,
                        extra = ctx[["extra"]]))
  }
  # drawn one within-group position at a time, each row by the family's
  # own rowwise simulator, so trunc() rejection applies row by row
  if (autocor_is_cond(ac)) return(sim_autocor_cond(ctx, ac))
  if (!is.null(trunc_bounds(ctx[["aterms"]], ctx[["n"]]))) {
    frm_stop("trunc() cannot be combined with a structured draw (here: '",
             ctx[["family"]][["family"]], "'): a hidden state sequence, a ",
             "group-level latent class and a correlated residual are each ",
             "drawn whole, so a row outside its bounds cannot be redrawn ",
             "on its own and the rejection step has nothing to resample",
             call. = FALSE,
             package = frm_family_package(ctx[["family"]]))
  }
  if (!is.null(ac)) return(sim_autocor_rows(ctx, ac))
  sf(ctx)
}

#' The autocor branch: one multivariate residual draw per group added to
#' the mean predictor, rather than n independent family draws.
#'
#' @noRd
sim_autocor_rows <- function(ctx, ac) {
  n <- ctx[["n"]]
  dp <- ctx[["dpars"]]
  th <- ctx[["fit"]][["estimates"]][["thetaac"]]
  if (autocor_is_seam(ac)) {
    # the whole response is one draw through the term's map, whose mean
    # is not mu for brms's lag SAR
    check_autocor_seam_newdata(ac, seq_len(n), "A simulation")
    return(autocor_seam_draw(
      ac, th[ac[["theta_idx"]]], dp[["mu"]],
      if (length(dp[["sigma"]]) == 1L) dp[["sigma"]] else
        rep(dp[["sigma"]], length.out = n),
      nu = if (isTRUE(ac[["student"]])) dp[["nu"]][1]))
  }
  tac <- th[ac[["theta_idx"]]]
  R <- autocor_cor(tac, ac)
  sg <- autocor_marg_sigma(rep(dp[["sigma"]], length.out = n), tac, ac)
  rep(dp[["mu"]], length.out = n) +
    autocor_draw_resid(ac, R, sg, n,
                       nu = if (isTRUE(ac[["student"]])) dp[["nu"]][1],
                       se = ctx[["aterms"]][["se"]])
}

#' The `cov = FALSE` branch: a fresh replicate of brms's recursion.
#'
#' A replicate has no observed past, so the lagged errors are the ones
#' it draws itself: at each within-group position the rows present get
#' `mu` plus the ARMA term of their own earlier draws, are drawn by the
#' family's rowwise simulator, and leave `err = y - mu - MA` behind for
#' the next position. The first row of a group has no lagged term, which
#' is exactly the conditioning the likelihood makes.
#'
#' @noRd
sim_autocor_cond <- function(ctx, ac) {
  n <- ctx[["n"]]
  dp <- ctx[["dpars"]]
  av <- ctx[["aterms"]]
  th <- ctx[["fit"]][["estimates"]][["thetaac"]][ac[["theta_idx"]]]
  cf <- autocor_cond_coefs(th, ac)
  mu <- rep_len(as.numeric(dp[["mu"]]), n)
  y <- numeric(n)
  err <- vector("list", length(ac[["pos_rows"]]))
  for (t in seq_along(ac[["pos_rows"]])) {
    rows <- ac[["pos_rows"]][[t]]
    k <- seq_along(rows)
    sma <- 0
    for (i in seq_len(min(length(cf$ma), t - 1L))) {
      sma <- sma + cf$ma[i] * err[[t - i]][k]
    }
    sar <- 0
    for (i in seq_len(min(length(cf$ar), t - 1L))) {
      sar <- sar + cf$ar[i] * err[[t - i]][k]
    }
    dpt <- subset_obs(dp, rows, n)
    dpt[["mu"]] <- mu[rows] + sma + sar
    yt <- sim_response(ctx[["family"]], dpt, subset_obs(av, rows, n),
                       length(rows), max_iter = ctx[["max_iter"]] %||% 100L,
                       extra = ctx[["extra"]])
    y[rows] <- yt
    err[[t]] <- yt - mu[rows] - sma
  }
  y
}

#' Gaussian family, dpars `mu` and `sigma`. A known `se()` term enters
#' the residual SD, which is what makes meta-analysis work. It supplies
#' a CDF, so `cens()` and `trunc()` apply to it.
#'
#' @noRd
fam_gaussian <- function(link = "identity", link_sigma = "log") {
  lk_sigma <- dpar_link(link_sigma, "sigma", "gaussian", dpar_links_positive)
  frmtmb_family(
    "gaussian",
    accepts_aterms = c("weights", "cens", "trunc", "se", "mi"),
    se_dpar = "sigma",
    dpars = c("mu", "sigma"),
    links = list(mu = mu_link(link, "gaussian"), sigma = lk_sigma),
    lpdf = function(y, dpars, aterms) {
      RTMB::dnorm(y, dpars[["mu"]], resid_sd(dpars[["sigma"]], aterms),
                log = TRUE)
    },
    cdf_log = function(q, dpars, aterms) {
      normal_cdf_log((q - dpars[["mu"]]) / resid_sd(dpars[["sigma"]], aterms))
    },
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      sigma = function(y, aterms) stats::sd(y)
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) resid_sd(dpars[["sigma"]], aterms)^2,
      # sigma is the dispersion, so it divides out of the unit deviance.
      # se() breaks that: the residual sd is row-specific, and a raw
      # squared residual would then compare rows of different precision
      # on one scale. The known variance enters exactly as a glm prior
      # weight sigma^2 / s_i^2, which is 1 without se(); se() alone maps
      # sigma out at 1, so the row weight is the usual 1 / se_i^2.
      dev_fn = function(y, dpars, aterms) {
        s <- resid_sd(dpars[["sigma"]], aterms)
        (y - dpars[["mu"]])^2 * (dpars[["sigma"]] / s)^2
      },
      # mu + sigma * (phi(a) - phi(b)) / (Phi(b) - Phi(a))
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        s <- resid_sd(dpars[["sigma"]], aterms)
        a <- (lb - dpars[["mu"]]) / s
        b <- (ub - dpars[["mu"]]) / s
        dpars[["mu"]] + s * (stats::dnorm(a) - stats::dnorm(b)) /
          pnorm_diff(a, b)
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rnorm(n, dpars[["mu"]], resid_sd(dpars[["sigma"]], aterms))
    }
  )
}

#' brms's `rate(denom)` on a count family: the exposure multiplies the
#' mean, `mu * denom`. Without the term this returns `dpars$mu` itself,
#' so a model without it is unchanged.
#'
#' Under a log link the product is taken on the linear-predictor scale,
#' `exp(eta + log(denom))`, which is brms's `eta + log_denom` and is
#' the same arithmetic as `offset(log(denom))`; the numeric post-fit
#' paths, where no linear predictor rides along, multiply.
#'
#' @noRd
rate_mu <- function(dpars, link, aterms) {
  d <- aterms[["rate"]]
  if (is.null(d)) return(dpars[["mu"]])
  lm <- robust_logmu(dpars, link)
  if (!is.null(lm)) return(exp(lm + log(d)))
  dpars[["mu"]] * d
}

#' The mean of a count family under `rate()`, for the post-fit paths.
#' A mean function spelled this way still counts as "the mean is mu"
#' (`mean_is_mu()`), because it is exactly mu when the term is absent;
#' `has_rate()` routes a response that carries it through the mean.
#'
#' @noRd
rate_mean <- function(dpars, aterms) {
  d <- aterms[["rate"]]
  if (is.null(d)) dpars[["mu"]] else dpars[["mu"]] * d
}

#' A count family's shape under `rate()`: brms multiplies it by the
#' exposure too (`shape .* denom`), so the variance becomes
#' `mu d (1 + mu / shape)`.
#'
#' @noRd
rate_shape <- function(shape, aterms) {
  d <- aterms[["rate"]]
  if (is.null(d)) shape else shape * d
}

#' Poisson family, single dpar `mu` (the mean). It supplies a CDF and a
#' truncated mean, so `cens()` and `trunc()` apply to it. `rate()`
#' multiplies the mean by an exposure, as in brms.
#'
#' @noRd
fam_poisson <- function(link = "log") {
  lk <- mu_link(link, "poisson")
  frmtmb_family(
    "poisson",
    accepts_aterms = c("weights", "cens", "trunc", "rate"),
    dpars = "mu",
    links = list(mu = lk),
    lpdf = function(y, dpars, aterms) {
      RTMB::dpois(y, rate_mu(dpars, lk, aterms), log = TRUE)
    },
    cdf_log = function(q, dpars, aterms) {
      poisson_cdf_pair(q, dpars, aterms, lk)
    },
    valid_y = count_y("poisson"),
    init_dpars = list(mu = function(y, aterms) {
      mean(y / (aterms[["rate"]] %||% 1)) + 0.1
    }),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) rate_mean(dpars, aterms),
      var_fn = function(dpars, aterms) rate_mean(dpars, aterms),
      dev_fn = function(y, dpars, aterms) {
        mu <- rate_mean(dpars, aterms)
        2 * (ylogy_mu(y, mu) - (y - mu))
      },
      # sum_{lb}^{ub} y dpois(y) = mu * (F(ub-1) - F(lb-2)), over the
      # same F(ub) - F(lb-1) normalizer the likelihood uses: the
      # inclusive lower bound keeps its own mass (brms#1903)
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        mu <- rate_mean(dpars, aterms)
        mu * (stats::ppois(ub - 1, mu) - stats::ppois(lb - 2, mu)) /
          (stats::ppois(ub, mu) - stats::ppois(lb - 1, mu))
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rpois(n, rate_mean(dpars, aterms))
    }
  )
}

#' Binomial family, single dpar `mu` (the success probability). The
#' number of trials comes from the `trials()` addition term, which the
#' model must have (`check_trials_given()`), so the response is a count
#' out of `trials`.
#'
#' On the tape it uses `RTMB::dbinom_robust()`, TMB's log-odds
#' parameterization of the same density, which is what glmmTMB fits
#' with. `dbinom(y, n, plogis(eta))` is -Inf from `|eta| = 37` and
#' already wrong in the second decimal at 30, so a separated predictor
#' takes the optimizer into a region where it has no gradient at all.
#'
#' @noRd
fam_binomial <- function(link = "logit") {
  lk <- mu_link(link, "binomial")
  frmtmb_family(
    "binomial",
    accepts_aterms = c("weights", "trials", "cens", "trunc"),
    dpars = "mu",
    links = list(mu = lk),
    lpdf = function(y, dpars, aterms) {
      size <- aterm_trials(aterms, "binomial")
      lo <- robust_logit(dpars, lk)
      if (is.null(lo)) {
        return(RTMB::dbinom(y, size, dpars[["mu"]], log = TRUE))
      }
      RTMB::dbinom_robust(y, size, lo, log = TRUE)
    },
    cdf_log = function(q, dpars, aterms) {
      binomial_cdf_pair(q, dpars, aterms, lk, "binomial")
    },
    valid_y = function(y, aterms) {
      size <- aterm_trials(aterms, "binomial")
      if (any(y < 0) || any(y > size) || any(y != round(y))) {
        frm_stop("binomial: response must be integer counts in [0, trials]",
                 call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) {
        size <- aterm_trials(aterms, "binomial")
        p <- mean(y / size)
        min(max(p, 0.02), 0.98)
      }
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) {
        dpars[["mu"]] * aterm_trials(aterms, "binomial")
      },
      var_fn = function(dpars, aterms) {
        aterm_trials(aterms, "binomial") * dpars[["mu"]] * (1 - dpars[["mu"]])
      },
      dev_fn = function(y, dpars, aterms) {
        binomial_deviance(y, dpars[["mu"]], aterm_trials(aterms, "binomial"))
      },
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        binomial_trunc_mean(dpars[["mu"]], aterm_trials(aterms, "binomial"),
                            lb, ub)
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rbinom(n, aterm_trials(aterms, "binomial"), dpars[["mu"]])
    }
  )
}

#' Gamma family in the mean parameterization, dpars `mu` and `shape`.
#' The scale is `mu / shape`, so `mu` stays the mean at any shape.
#'
#' @noRd
fam_Gamma <- function(link = "log", link_shape = "log") {
  lk_shape <- dpar_link(link_shape, "shape", "Gamma", dpar_links_positive)
  frmtmb_family(
    "Gamma",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "log",
    dpars = c("mu", "shape"),
    links = list(mu = mu_link(link, "Gamma"), shape = lk_shape),
    lpdf = function(y, dpars, aterms) {
      RTMB::dgamma(y, shape = dpars[["shape"]],
                                       scale = dpars[["mu"]] / dpars[["shape"]],
                   log = TRUE)
    },
    cdf_log = function(q, dpars, aterms) {
      gamma_cdf_log(q, dpars[["mu"]], dpars[["shape"]])
    },
    valid_y = positive_y("Gamma"),
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      shape = function(y, aterms) {
        max(mean(y)^2 / stats::var(y), 0.1)
      }
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) dpars[["mu"]]^2 / dpars[["shape"]],
      # 1 / shape is the dispersion and divides out
      dev_fn = function(y, dpars, aterms) gamma_deviance(y, dpars[["mu"]]),
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        gamma_trunc_mean(dpars[["mu"]], dpars[["shape"]], lb, ub)
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rgamma(n, shape = dpars[["shape"]],
                                      scale = dpars[["mu"]] / dpars[["shape"]])
    }
  )
}

#' Lognormal family, dpars `mu` and `sigma`. As in brms, they are the
#' mean and SD on the LOG scale, which is why `mu` takes the identity
#' link. It supplies a CDF and a truncated mean.
#'
#' @noRd
fam_lognormal <- function(link = "identity", link_sigma = "log") {
  lk_sigma <- dpar_link(link_sigma, "sigma", "lognormal", dpar_links_positive)
  frmtmb_family(
    "lognormal",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "log",
    dpars = c("mu", "sigma"),
    links = list(mu = mu_link(link, "lognormal"), sigma = lk_sigma),
    lpdf = function(y, dpars, aterms) {
      RTMB::dnorm(log(y), dpars[["mu"]], dpars[["sigma"]], log = TRUE) - log(y)
    },
    cdf_log = function(q, dpars, aterms) {
      lognormal_cdf_log(q, dpars[["mu"]], dpars[["sigma"]])
    },
    valid_y = positive_y("lognormal"),
    init_dpars = list(
      mu = function(y, aterms) mean(log(y)),
      sigma = function(y, aterms) stats::sd(log(y))
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) {
        exp(dpars[["mu"]] + dpars[["sigma"]]^2 / 2)
      },
      var_fn = function(dpars, aterms) {
        (exp(dpars[["sigma"]]^2) - 1) * exp(2 * dpars[["mu"]] +
          dpars[["sigma"]]^2)
      },
      # E[Y] * (Phi(b - sigma) - Phi(a - sigma)) / (Phi(b) - Phi(a)),
      # a, b the log-scale standardized bounds
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        sg <- dpars[["sigma"]]
        a <- (log(pmax(lb, 0)) - dpars[["mu"]]) / sg
        b <- (log(ub) - dpars[["mu"]]) / sg
        exp(dpars[["mu"]] + sg^2 / 2) * pnorm_diff(a - sg, b - sg) /
          pnorm_diff(a, b)
      }
    ),
    sim = function(dpars, aterms,
                   n) stats::rlnorm(n, dpars[["mu"]], dpars[["sigma"]])
  )
}

#' Binet's `mu(x)`: what `log Gamma(x)` has left over its Stirling
#' part, `(x - 1/2) log x - x + log(2 pi) / 2`.
#'
#' The series is asymptotic, so it has a smallest usable argument
#' rather than a largest, and that argument falls fast with the number
#' of terms. Smallest `x` whose truncation is 1e-16 or better, against
#' a 400-bit reference: 28 for four terms, 17 for five, 12 for six, 10
#' for seven, 8 for eight. `lgamma_shift_diff()` shifts by 12, so it
#' never calls this below `x = 12`, where these six terms are 5.8e-17
#' out.
#'
#' The coefficients are `B_{2n} / (2n(2n - 1))`, and each one is
#' confirmed by the truncation it predicts: the remainder after `k`
#' terms has the sign of, and is bounded by, the first omitted term,
#' and the measured error over that term is -0.96 at every `k` from 4
#' to 7 and every `x` from 8 to 28.
#'
#' Six terms with a shift of 12 replaced four with a shift of 25. The
#' pair is no less accurate anywhere measured, over 800 `(nu, z)`
#' points in six bands with neither ordering dominating, and it sits 4
#' times further from its own truncation floor at the smallest
#' argument it can be handed (5.8e-17 at `x = 12` against 2.2e-16 at
#' `x = 25`, where four terms were already inside where they reach
#' 1e-16). What the change buys is cost: 12 recurrence nodes rather
#' than 25 halves the objective when `nu` carries a linear predictor.
#'
#' @noRd
lgamma_binet <- function(x) {
  ix2 <- 1 / (x * x)
  (1 / 12 - ix2 * (1 / 360 - ix2 * (1 / 1260 - ix2 * (1 / 1680 -
    ix2 * (1 / 1188 - ix2 * (691 / 360360)))))) / x
}

#' `log Gamma(a + s) - log Gamma(a)`, formed so that nothing large
#' cancels.
#'
#' Subtracting the two `lgamma()` values directly loses the answer once
#' `a` is large: at `a = 1e10` each one is about 2.3e11, where a double
#' is spaced 3e-5 apart, and the difference they have to produce is
#' 11.5. Measured against a 300-bit reference the naive difference is
#' wrong by 1.4e-5 at `a = 1e10` and by 57 at `a = 1e50`. That is what
#' turns the flat large-`nu` tail of a student likelihood into noise:
#' the optimizer stops at whichever sign change of a noise-dominated
#' gradient it reaches first, so a permuted row order lands it
#' somewhere else. This form holds 1.3e-14 relative over 369 `(a, s)`
#' points, `a` from 1e-300 to 1e300 crossed with `s` from 1/2 to 100,
#' which covers both the density's `s = 1/2` and the `s = k/2` the
#' multivariate-t blocks ask for.
#'
#' Two steps. Push `a` up with `Gamma(x + 1) = x Gamma(x)`, one exact
#' `log1p` per step, until Binet's remainder series holds. Then take
#' the Stirling difference in a shape whose big terms are never formed:
#' `(a - 1/2) log1p(s/a) + s log(a + s) - s` is the whole of it, and
#' every piece stays the size of the answer.
#'
#' Branchless on purpose, for two reasons, neither of which is that a
#' branch is impossible. RTMB 1.9 exports no `CondExp*`, and a
#' comparison on an advector ERRORS under the default
#' `TapeConfig(comparison = "forbid")` ("Comparison is generally unsafe
#' for AD types"); under `TapeConfig(comparison = "tape")` it tapes
#' correctly, verified on an indicator that switched at the right
#' argument on re-evaluation, with jacobians 1 and 2 either side. But
#' `TapeConfig` is process-global, so a package
#' must not flip it under the user. And the one conditional that needs
#' no setting, a multiplicative blend of the naive and the asymptotic
#' form, evaluates both arms: `lgamma(a)` overflows to `Inf` at
#' `a = 2.533e305`, which is `nu = 5.07e305` and `log(nu - 1) = 703.9`,
#' inside the 709.78 the `logm1` link reaches, so the blend returns
#' `NaN` at a reachable `nu` where this form still gives the gaussian
#' limit to 2.0e-14.
#'
#' `m` is 12 for every `a`, and it cannot be shortened by reading one.
#' The shift needed falls with `a`, but `a` is `nu / 2` and `nu` is a
#' fitted parameter that the optimizer moves across the whole range
#' after taping. The only facts fixed at tape time are the link's, and
#' `logm1` bounds `a > 0.5`, which buys ONE step. The lever that does
#' work is the series length, which depends on no parameter at all:
#' `m` is whatever `lgamma_binet()` needs, so six terms buy 12 where
#' four needed 25.
#'
#' @noRd
lgamma_shift_diff <- function(a, s) {
  # steps of the recurrence that put any positive `a` above the point
  # where lgamma_binet() is accurate. m and the series length are one
  # choice: see lgamma_binet() for the table that pairs them.
  m <- 12L
  acc <- 0
  for (j in seq_len(m) - 1L) acc <- acc + log1p(s / (a + j))
  b <- a + m
  (b - 0.5) * log1p(s / b) + s * log(b + s) - s +
    lgamma_binet(b + s) - lgamma_binet(b) - acc
}

#' `lgamma(a + s) - lgamma(a)` for a whole number `s` that is data: the sum of
#' `log(a + j)` over `j < s` on rows with a short shift, and
#' `lgamma_shift_diff()` on the others.
#'
#' The sum is exact with no series, and a row's cost is one `log()` per step.
#' The tape's size is what a fit pays for. Whole fits at n = 3e4, against
#' `RTMBdist::dbetabinom()`: `lgamma_shift_diff()` alone
#' costs 3.0 to 3.7 times at every number of trials, and this 0.7 times at 5
#' trials, 0.9 at 10, 1.9 at 30 and 3.1 at 200. A longer sum (48) does not reduce
#' the middle, and a shorter one (6, 12) raises it.
#'
#' @noRd
lgamma_count_shift <- function(a, s) {
  "[<-" <- RTMB::ADoverload("[<-")
  n <- max(length(a), length(s))
  s <- rep_len(s, n)
  if (length(a) == 1L && n > 1L) a <- a[rep_len(1L, n)]
  long <- which(s > 24 | s != round(s))
  short <- s
  short[long] <- 0
  acc <- rep(0, n)
  for (j in seq_len(max(short, 0L)) - 1L) {
    i <- which(short > j)
    acc[i] <- acc[i] + log(a[i] + j)
  }
  if (length(long)) acc[long] <- lgamma_shift_diff(a[long], s[long])
  acc
}

#' Beta-binomial log mass at a count `y` (data) of `size` trials, with shapes
#' `a` and `b` and `phi = a + b`.
#'
#' `RTMBdist::dbetabinom()` adds raw `lgamma()` of the shapes, and those
#' differences cancel as `phi` grows. The true density is flat there, the
#' binomial's, but on data with no overdispersion the optimizer went to where
#' it read -66752 at log phi 39 and +327680 at 45, code 0, against -548.982078.
#' Each difference is formed here without the cancellation. `RTMB`'s `simref`
#' response goes to `dbetabinom()`, which simulates it.
#'
#' An `osa` response reaches here only under
#' `residuals(type = "osa", osa_method = "oneStepGeneric")`, where the
#' count is a parameter of the tape, so the shifts are formed by
#' `lgamma_shift_diff()`, which takes one, and the data-term indicator is
#' applied as `RTMB`'s own densities apply it. The default route,
#' `"cdf"`, hands this function the count as data.
#'
#' @noRd
beta_binomial_lpmf <- function(y, size, a, b, phi) {
  ov <- osa_unwrap(y)
  if (!is.null(ov)) {
    k <- ov$y
    ll <- lgamma(size + 1) - lgamma(k + 1) - lgamma(size - k + 1) +
      lgamma_shift_diff(a, k) + lgamma_shift_diff(b, size - k) -
      lgamma_count_shift(phi, size)
    return(ll * ov$keep)
  }
  if (inherits(y, "simref")) {
    return(RTMBdist::dbetabinom(y, size, a, b, log = TRUE))
  }
  lgamma(size + 1) - lgamma(y + 1) - lgamma(size - y + 1) +
    lgamma_count_shift(a, y) + lgamma_count_shift(b, size - y) -
    lgamma_count_shift(phi, size)
}

#' Negative-binomial log mass at a count `y`, from the log mean `lmu` and
#' the log shape `lsh`, with a value and a derivative in the shape that
#' stay right at every shape.
#'
#' `RTMB::dnbinom_robust()` forms `lgamma(y + shape) - lgamma(shape)`, and
#' its derivative `digamma(y + shape) - digamma(shape)`, as differences of
#' two numbers of order `log(shape)`. Their error times the shape is the
#' derivative's error in the log shape: noise from a log shape of about
#' 18, -0.18 against 1.6e-13 at 30 (an upstream RTMB issue). That
#' is where a fit at the poisson limit ends, so the convergence check
#' read the noise as a gradient no step could gain from.
#'
#' Here the mass is `R + y lmu - (shape + y) log1p(mu / shape) -
#' lgamma(y + 1)`, where `R = lgamma(y + shape) - lgamma(shape) -
#' y log(shape)` is `sum(log1p(j / shape))` over `0 < j < y`. Every
#' piece and its derivative is of the order of the count and the mean,
#' never of the shape, so the error stays near machine epsilon times
#' `y + mu`, as measured.
#'
#' A simulated response (`simref`) goes to `RTMB::dnbinom_robust()`,
#' which draws it. An `osa` response carries the count as a parameter of
#' the tape, so `R` comes from lgamma_shift_diff(), which takes one.
#'
#' @noRd
nb_lpmf <- function(y, lmu, lsh) {
  ov <- osa_unwrap(y)
  if (is.null(ov) && inherits(y, "simref")) {
    return(RTMB::dnbinom_robust(y, lmu, 2 * lmu - lsh, log = TRUE))
  }
  k <- if (is.null(ov)) y else ov$y
  rise <- if (is.null(ov)) {
    nb_rising(k, lsh)
  } else {
    lgamma_shift_diff(exp(lsh), k) - k * lsh
  }
  ll <- rise + k * lmu -
    (exp(lsh) + k) * RTMB::logspace_add(0 * lmu, lmu - lsh) - lgamma(k + 1)
  if (is.null(ov)) ll else ll * ov$keep
}

#' `lgamma(y + shape) - lgamma(shape) - y log(shape)` at counts `y`
#' (data) and log shapes `lsh`: `sum(log1p(j / shape))` over `0 < j < y`
#' on rows with a short count, as in lgamma_count_shift(), and
#' lgamma_shift_diff() on the others.
#'
#' @noRd
nb_rising <- function(y, lsh) {
  "[<-" <- RTMB::ADoverload("[<-")
  n <- max(length(y), length(lsh))
  y <- rep_len(y, n)
  one <- length(lsh) == 1L
  long <- which(y > 24 | y != round(y))
  short <- y
  short[long] <- 0
  top <- max(short, 1) - 1
  out <- 0 * (if (one) lsh[rep_len(1L, n)] else lsh)
  if (one && top > 0) {
    # one shape for every row: the partial sums serve all of them, which
    # keeps the tape at one node per count value rather than per row
    part <- cumsum(log1p(seq_len(top) * exp(-lsh)))
    i <- which(short > 1)
    out[i] <- part[short[i] - 1]
  } else if (top > 0) {
    inv <- exp(-lsh)
    for (j in seq_len(top)) {
      i <- which(short > j)
      out[i] <- out[i] + log1p(j * inv[i])
    }
  }
  if (length(long)) {
    l <- if (one) lsh else lsh[long]
    out[long] <- lgamma_shift_diff(exp(l), y[long]) - y[long] * l
  }
  out
}

#' Log density of a standard student-t, stable for every `nu`.
#'
#' `RTMB::dt()` sends a double straight to `stats::dt()`, which is
#' accurate, and an AD number to a tape that forms
#' `lgamma((nu + 1) / 2) - lgamma(nu / 2)` as written. Every fit runs on
#' the tape, so the objective the optimizer sees is the inaccurate one;
#' `lgamma_shift_diff()` carries the measurement. `log(nu) + log(pi)`
#' rather than `log(nu * pi)` because the product overflows near the top
#' of the double range while the density there is still defined.
#'
#' @noRd
dt_stable <- function(z, nu) {
  lgamma_shift_diff(nu / 2, 0.5) - (log(nu) + log(pi)) / 2 -
    (nu + 1) / 2 * log1p(z^2 / nu)
}

#' Student-t family, dpars `mu`, `sigma` and `nu`. The `logm1` link on
#' `nu` holds the degrees of freedom above one. A known `se()` term
#' enters the scale, as in the gaussian family.
#'
#' @noRd
fam_student <- function(link = "identity", link_sigma = "log",
                        link_nu = "logm1") {
  lk_sigma <- dpar_link(link_sigma, "sigma", "student", dpar_links_positive)
  lk_nu <- dpar_link(link_nu, "nu", "student", dpar_links_above1)
  frmtmb_family(
    "student",
    accepts_aterms = c("weights", "se", "mi", "cens", "trunc"),
    se_dpar = "sigma",
    dpars = c("mu", "sigma", "nu"),
    links = list(mu = mu_link(link, "student"), sigma = lk_sigma, nu = lk_nu),
    lpdf = function(y, dpars, aterms) {
      sd_t <- resid_sd(dpars[["sigma"]], aterms)
      dt_stable((y - dpars[["mu"]]) / sd_t, dpars[["nu"]]) - log(sd_t)
    },
    cdf_log = function(q, dpars, aterms) {
      student_cdf_pair(q, dpars, aterms)
    },
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      sigma = function(y, aterms) stats::sd(y),
      nu = function(y, aterms) 4
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) {
        sd_t <- resid_sd(dpars[["sigma"]], aterms)
        ifelse(dpars[["nu"]] > 2, sd_t^2 * dpars[["nu"]] / (dpars[["nu"]] - 2),
               NA_real_)
      },
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        student_trunc_mean(dpars[["mu"]], resid_sd(dpars[["sigma"]], aterms),
                           dpars[["nu"]], lb, ub)
      }
    ),
    sim = function(dpars, aterms, n) {
      dpars[["mu"]] + resid_sd(dpars[["sigma"]], aterms) * stats::rt(n,
        dpars[["nu"]])
    }
  )
}

#' Negative binomial with quadratic variance (brms negbinomial, glmmTMB
#' nbinom2), dpars `mu` and `shape`. The variance is
#' `mu + mu^2 / shape`.
#'
#' @noRd
fam_negbinomial <- function(link = "log", link_shape = "log") {
  lk_shape <- dpar_link(link_shape, "shape", "negbinomial", dpar_links_positive)
  lk <- mu_link(link, "negbinomial")
  frmtmb_family(
    "negbinomial",
    accepts_aterms = c("weights", "rate", "cens", "trunc"),
    dpars = c("mu", "shape"),
    links = list(mu = lk, shape = lk_shape),
    lpdf = function(y, dpars, aterms) {
      # in logs throughout: p = mu / var is 0 / 0 = NaN once exp(eta)
      # has underflowed, and nb_lpmf() never divides
      lmu <- robust_logmu(dpars, lk) %||% log(dpars[["mu"]])
      d <- aterms[["rate"]]
      lsh <- dpar_log(dpars, "shape", lk_shape)
      # rate(): brms's neg_binomial_2_log(eta + log d, shape * d)
      if (!is.null(d)) {
        lmu <- lmu + log(d)
        lsh <- lsh + log(d)
      }
      nb_lpmf(y, lmu, lsh)
    },
    # the CDF pair lives in negbinomial_cdf_pair(), which every family
    # built on these slots reaches
    cdf_log = function(q, dpars, aterms) {
      negbinomial_cdf_pair(q, dpars, aterms, lk, lk_shape)
    },
    valid_y = count_y("negbinomial"),
    init_dpars = list(
      mu = function(y, aterms) mean(y) + 0.1,
      shape = function(y, aterms) {
        m <- mean(y)
        v <- stats::var(y)
        if (v > m) max(m^2 / (v - m), 0.1) else 10
      }
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) rate_mean(dpars, aterms),
      var_fn = function(dpars, aterms) {
        mu <- rate_mean(dpars, aterms)
        mu + mu^2 / rate_shape(dpars[["shape"]], aterms)
      },
      dev_fn = function(y, dpars, aterms) {
        nbinom_deviance(y, rate_mean(dpars, aterms),
                        rate_shape(dpars[["shape"]], aterms))
      },
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        nbinom_trunc_mean(rate_mean(dpars, aterms),
                          rate_shape(dpars[["shape"]], aterms), lb, ub)
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rnbinom(n, size = rate_shape(dpars[["shape"]], aterms),
                     mu = rate_mean(dpars, aterms))
    }
  )
}

#' brms's negbinomial2: the negative binomial of `fam_negbinomial()`
#' with `sigma = 1 / shape`, dpars `mu` and `sigma`, so the variance is
#' `mu + sigma mu^2` and `sigma -> 0` is the Poisson.
#'
#' Every slot is negbinomial()'s own, reached through
#' `fam_reparam()`: the density, the simulator, the mean, variance and
#' deviance, the addition terms it accepts, and any CDF negbinomial()
#' carries. One implementation, so what negbinomial() gains this family
#' gains with it.
#'
#' @noRd
fam_negbinomial2 <- function(link = "log", link_sigma = "log") {
  lk_sigma <- dpar_link(link_sigma, "sigma", "negbinomial2",
                        dpar_links_positive)
  lk <- mu_link(link, "negbinomial2")
  inner <- fam_negbinomial(lk, "log")
  # negbinomial()'s density reads log(shape) as log(1 / sigma), which is
  # exact wherever sigma is a finite positive double: negbinomial2 is
  # exactly as robust as negbinomial() at the mirrored point
  to_shape <- function(dpars) {
    dpars[["shape"]] <- 1 / dpars[["sigma"]]
    dpars
  }
  init_shape <- inner[["init_dpars"]][["shape"]]
  out <- fam_reparam(
    inner, "negbinomial2", dpars = c("mu", "sigma"),
    links = list(mu = inner[["links"]][["mu"]], sigma = lk_sigma),
    to_inner = to_shape,
    init_dpars = list(
      mu = inner[["init_dpars"]][["mu"]],
      sigma = function(y, aterms) 1 / init_shape(y, aterms)
    )
  )
  # the response check names the family the user asked for, as brms's
  out[["valid_y"]] <- count_y("negbinomial2")
  out
}

#' A family that is another family under new distributional parameters.
#'
#' `to_inner(dpars)` adds the inner family's dpars to a list holding the
#' outer ones. Every slot of `inner` that takes `dpars` is wrapped to
#' translate first, and every other slot is kept as it is, so a slot
#' added to the inner family later (a CDF, a truncated mean) reaches the
#' outer one with no change here. The dpars, links and starting values
#' are the outer family's own.
#'
#' A `family_finalize` slot is refused: it returns a family, which would
#' be the inner one, and the outer parameters would be silently lost.
#'
#' @noRd
fam_reparam <- function(inner, family, dpars, links, to_inner, init_dpars) {
  if (!is.null(inner[["family_finalize"]])) {
    frm_stop("fam_reparam(): '", inner[["family"]], "' finalizes itself ",
             "from the data, and the finalized family would replace '",
             family, "'", call. = FALSE)
  }
  out <- inner
  for (nm in names(out)) {
    v <- out[[nm]]
    if (is.function(v)) {
      out[[nm]] <- reparam_slot(v, to_inner)
    } else if (identical(nm, "post") && is.list(v)) {
      for (k in names(v)) v[[k]] <- reparam_slot(v[[k]], to_inner)
      out[[nm]] <- v
    }
  }
  out[["family"]] <- family
  out[["dpars"]] <- dpars
  out[["links"]] <- Map(function(lk, dp) get_link(lk, dpar = dp), links,
                        dpars)
  out[["init_dpars"]] <- init_dpars
  out[["primary_dpars"]] <- intersect(inner[["primary_dpars"]], dpars)
  out
}

#' Wrap one family slot so that it translates `dpars` before the inner
#' slot reads them. A slot without a `dpars` argument (`valid_y`, a
#' finalizer) is returned as it is. The wrapper keeps the slot's
#' formals, because callers read their number (`fam_cdf()`), and keeps
#' the inner function as an attribute, because `mean_is_mu()` reads a
#' mean's body.
#'
#' @noRd
reparam_slot <- function(f, to_inner) {
  if (!is.function(f) || is.primitive(f) ||
        !"dpars" %in% names(formals(f))) {
    return(f)
  }
  nms <- names(formals(f))
  args <- lapply(nms, as.name)
  names(args) <- ifelse(nms == "...", "", nms)
  g <- f
  body(g) <- bquote({
    dpars <- .to_inner(dpars)
    .(as.call(c(list(quote(.inner)), args)))
  })
  environment(g) <- list2env(list(.inner = f, .to_inner = to_inner),
                             parent = environment(f))
  attr(g, "frmtmb_inner") <- f
  g
}

#' Negative binomial with linear variance (glmmTMB nbinom1), dpars `mu`
#' and `phi`. The variance is `mu * (1 + phi)`, so `phi` is a
#' quasi-Poisson style dispersion.
#'
#' @noRd
fam_nbinom1 <- function(link = "log", link_phi = "log") {
  lk_phi <- dpar_link(link_phi, "phi", "nbinom1", dpar_links_positive)
  lk <- mu_link(link, "nbinom1")
  frmtmb_family(
    "nbinom1",
    accepts_aterms = "weights",
    dpars = c("mu", "phi"),
    links = list(mu = lk, phi = lk_phi),
    lpdf = function(y, dpars, aterms) {
      # var - mu = mu * phi, so the shape is mu / phi
      lmu <- robust_logmu(dpars, lk) %||% log(dpars[["mu"]])
      nb_lpmf(y, lmu, lmu - dpar_log(dpars, "phi", lk_phi))
    },
    # the negative binomial of shape mu / phi; residuals(type = "osa")
    # reads its one-step CDF from this
    cdf_log = function(q, dpars, aterms) {
      lmu <- robust_logmu(dpars, lk) %||% log(dpars[["mu"]])
      nbinom_cdf_log(q, lmu, lmu - dpar_log(dpars, "phi", lk_phi))
    },
    valid_y = count_y("nbinom1"),
    init_dpars = list(
      mu = function(y, aterms) mean(y) + 0.1,
      phi = function(y, aterms) {
        m <- mean(y)
        v <- stats::var(y)
        max(v / max(m, 0.1) - 1, 0.1)
      }
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) dpars[["mu"]] * (1 + dpars[["phi"]]),
      # glmmTMB's convention: the negative-binomial unit deviance with
      # the size held at the FITTED row's mu / phi. Letting the size
      # follow the saturated mean instead is not a deviance at all - the
      # nbinom1 log-likelihood in mu is not maximized at mu = y once the
      # size moves with it, and the difference goes negative.
      dev_fn = function(y, dpars, aterms) {
        nbinom_deviance(y, dpars[["mu"]], dpars[["mu"]] / dpars[["phi"]])
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rnbinom(n,
                     size = dpars[["mu"]] / dpars[["phi"]], mu = dpars[["mu"]])
    }
  )
}

#' Beta family in the mean-precision parameterization, dpars `mu` and
#' `phi`. The two shapes are `mu * phi` and `(1 - mu) * phi`, and the
#' response must lie strictly inside `(0, 1)`.
#'
#' @noRd
fam_beta <- function(link = "logit", link_phi = "log") {
  lk_phi <- dpar_link(link_phi, "phi", "Beta", dpar_links_positive)
  lk <- mu_link(link, "beta")
  frmtmb_family(
    "beta",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "logit",
    dpars = c("mu", "phi"),
    links = list(mu = lk, phi = lk_phi),
    lpdf = function(y, dpars, aterms) {
      # the SECOND shape is (1 - mu) * phi, and 1 - plogis(eta) is
      # exactly 0 past eta = 37: dbeta at shape 0 is -Inf. Taking the
      # pair off the log-odds keeps both shapes strictly positive.
      mp <- dpar_complement(dpars, "mu", lk)
      RTMB::dbeta(y, mp$p * dpars[["phi"]], mp$q * dpars[["phi"]], log = TRUE)
    },
    cdf_log = function(q, dpars, aterms) {
      beta_cdf_pair(q, dpars, aterms, lk)
    },
    valid_y = function(y, aterms) {
      if (any(y <= 0) || any(y >= 1)) {
        frm_stop("beta: response must lie strictly in (0, 1)", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      phi = function(y, aterms) {
        m <- mean(y)
        max(m * (1 - m) / stats::var(y) - 1, 0.5)
      }
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) {
        dpars[["mu"]] * (1 - dpars[["mu"]]) / (1 + dpars[["phi"]])
      },
      # 2 (ll(y; y, phi) - ll(y; mu, phi)); the terms in y alone cancel
      # (the betareg deviance-residual definition). glmmTMB returns NA
      # for beta, so there is nothing to match there.
      dev_fn = function(y, dpars, aterms) {
        mu <- dpars[["mu"]]
        ph <- dpars[["phi"]]
        2 * (lgamma(mu * ph) + lgamma((1 - mu) * ph) -
               lgamma(y * ph) - lgamma((1 - y) * ph) +
               (y - mu) * ph * log(y / (1 - y)))
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rbeta(n, dpars[["mu"]] * dpars[["phi"]],
        (1 - dpars[["mu"]]) * dpars[["phi"]])
    }
  )
}

#' Tweedie family for a non-negative response with a mass at zero,
#' dpars `mu`, `phi` and `power`. The `power12` link holds `power`
#' between 1 and 2, the compound Poisson-gamma range.
#'
#' @noRd
fam_tweedie <- function(link = "log", link_phi = "log") {
  lk_phi <- dpar_link(link_phi, "phi", "tweedie", dpar_links_positive)
  frmtmb_family(
    "tweedie",
    accepts_aterms = "weights",
    dpars = c("mu", "phi", "power"),
    links = list(mu = mu_link(link, "tweedie"),
                 phi = lk_phi, power = "power12"),
    lpdf = function(y, dpars, aterms) {
      RTMB::dtweedie(y, dpars[["mu"]], dpars[["phi"]], dpars[["power"]],
                                       log = TRUE)
    },
    valid_y = function(y, aterms) {
      if (any(y < 0)) {
        frm_stop("tweedie: response must be non-negative", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) mean(y) + 0.1,
      phi = function(y, aterms) 1,
      power = function(y, aterms) 1.5
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars,
                        aterms) dpars[["phi"]] * dpars[["mu"]]^dpars[["power"]],
      # the standard Tweedie unit deviance (phi is the dispersion and
      # divides out); at y = 0 the first two terms vanish
      dev_fn = function(y, dpars, aterms) {
        mu <- dpars[["mu"]]
        p <- dpars[["power"]]
        2 * (y^(2 - p) / ((1 - p) * (2 - p)) -
               y * mu^(1 - p) / (1 - p) +
               mu^(2 - p) / (2 - p))
      }
    ),
    # The generative process, not the density inverted. The power12
    # link guarantees 1 < p < 2, and on that range the Tweedie IS a
    # compound Poisson sum of gamma variables, so a draw is a Poisson
    # count of gamma jumps. That is also where its point mass at zero
    # comes from, and it comes out on its own: a row that draws no
    # jumps has a gamma shape of exactly zero, which rgamma() returns
    # as an exact zero rather than something merely small.
    sim = function(dpars, aterms, n) {
      mu <- rep(dpars[["mu"]], length.out = n)
      phi <- rep(dpars[["phi"]], length.out = n)
      p <- rep(dpars[["power"]], length.out = n)
      # the reparameterization that makes the sum have mean mu and
      # variance phi * mu^p
      jumps <- stats::rpois(n, mu^(2 - p) / (phi * (2 - p)))
      stats::rgamma(n, shape = jumps * (2 - p) / (p - 1),
                    scale = phi * (p - 1) * mu^(p - 1))
    }
  )
}

#' The mean of the COM-Poisson at `(mu, shape)`, on doubles, by brms
#' 2.24.0's rule (`brms:::mean_com_poisson()`): Gaunt et al.'s expansion
#' (2019, Eq. A.31) where `mu * shape >= 200` and `mu / shape >= 50`,
#' and the sum outward from the mode elsewhere. The two agree with a
#' long series to about 1e-12 relative on a grid of pairs, so the rule is brms's
#' for parity, not for
#' accuracy. A pair outside the support (`mu` or `shape` not finite and
#' positive) has no mean and gives `NaN`.
#'
#' @noRd
com_poisson_mean <- function(mu, shape) {
  n <- max(length(mu), length(shape))
  m <- rep_len(as.numeric(mu), n)
  shape <- rep_len(as.numeric(shape), n)
  out <- rep(NaN, n)
  ok <- is.finite(m) & m > 0 & is.finite(shape) & shape > 0
  # placeholders off the support keep log() from warning there
  lmu <- log(ifelse(ok, m, 1))
  lsh <- log(ifelse(ok, shape, 1))
  ga <- ok & lmu + lsh >= log(200) & lmu - lsh >= log(50)
  if (any(ga)) {
    mg <- m[ga]
    s <- shape[ga]
    a <- s / mg
    b <- 1 / (s * mg)
    t1 <- (a - b) / 24
    t2 <- (a - b) * (a + 23 * b) / 1152
    t3 <- (a - b) * (5 * a^2 - 298 * a * b + 11237 * b^2) / 414720
    out[ga] <- mg - (1 - 1 / s) / 2 -
      (t1 + 2 * t2 + 3 * t3) / (s * (1 + t1 + t2 + t3))
  }
  su <- which(ok & !ga)
  if (length(su)) out[su] <- com_poisson_sum_mean(lmu[su], shape[su])
  if (length(out) == length(mu)) attributes(out) <- attributes(mu)
  out
}

#' The COM-Poisson mean by the sum outward from the mode `floor(mu)`,
#' each direction stopped once the next weight's ratio bounds the rest
#' of the mass and of the first moment by a geometric series below
#' `tol / 2` of what is summed. The ratios fall away from the mode, so
#' the bound holds from the first step whose ratio is below one
#' (Shmueli et al. 2005, Appendix B). Vectorized over the pairs; each
#' pass steps every pair that has not stopped.
#'
#' @noRd
com_poisson_sum_mean <- function(lmu, shape, tol = 1e-12, M = 100000L) {
  mode <- floor(exp(lmu))
  mass <- rep(1, length(mode))
  lmom <- log(mode)
  for (dir in c(-1, 1)) {
    k <- mode
    lt <- numeric(length(mode))
    act <- seq_along(mode)
    for (i in 0:M) {
      lr <- if (dir < 0) shape[act] * (log(k[act]) - lmu[act]) else
        shape[act] * (lmu[act] - log(k[act] + 1))
      tail <- mtail <- rep(Inf, length(act))
      h <- which(lr < 0)
      den <- -expm1(lr[h])
      tail[h] <- lt[act[h]] + lr[h] - log(den)
      fac <- if (dir < 0) pmax(k[act[h]] - 1, 0) else
        k[act[h]] + 1 + exp(lr[h]) / den
      mtail[h] <- tail[h] + log(fac)
      done <- tail <= log(tol / 2) + log(mass[act]) &
        mtail <= log(tol / 2) + lmom[act]
      if (dir < 0) done[k[act] == 0] <- TRUE
      lr <- lr[!done]
      act <- act[!done]
      if (!length(act)) break
      if (i == M) {
        frm_stop("The COM-Poisson mean did not converge in ", M,
                 " terms on each side of the mode", call. = FALSE)
      }
      lt[act] <- lt[act] + lr
      k[act] <- k[act] + dir
      mass[act] <- mass[act] + exp(lt[act])
      up <- act[k[act] > 0]
      v <- log(k[up]) + lt[up]
      lmom[up] <- pmax(lmom[up], v) + log1p(exp(-abs(lmom[up] - v)))
    }
  }
  exp(lmom - log(mass))
}

#' The COM-Poisson probability vector of the weights
#' `exp(y * llam - nu * lgamma(y + 1))`, truncated where they have
#' decayed to nothing. The support is unbounded, so `ymax` starts past the
#' mode `mode` by four standard deviations and doubles until the top
#' weight is `e^-40` below the largest. It stops at `cap` counts (`2^23`
#' by default, about one second per pair) and warns there: the draws and
#' the variance then miss the mass above it.
#'
#' @noRd
com_poisson_support <- function(llam, nu, mode, cap = 8388608L) {
  ymax <- min(cap, max(64L, as.integer(ceiling(mode + 4 * sqrt((mode + 1) /
                                               min(nu, 1)) + 32))))
  repeat {
    y <- seq.int(0L, ymax)
    lw <- y * llam - nu * lgamma(y + 1)
    lw <- lw - max(lw)
    if (lw[ymax + 1L] < -40) break
    if (ymax >= cap) {
      frm_warning("The COM-Poisson support stops at ", cap, " counts, ",
                  "where the weight is still exp(",
                  format(lw[ymax + 1L], digits = 3), ") of the mode's: ",
                  "draws and the variance miss the mass above it",
                  call. = FALSE)
      break
    }
    ymax <- min(ymax * 2L, cap)
  }
  w <- exp(lw)
  list(y = y, p = w / sum(w))
}

#' brms's com_poisson probability vector at `(mu, shape)`, from the
#' defining weights `(mu^y / y!)^shape`.
#'
#' @noRd
com_poisson_probs <- function(mu, shape) {
  com_poisson_support(shape * log(mu), shape, mu)
}

#' The variance of the probability vector `g` (`com_poisson_support()`).
#'
#' @noRd
cmp_var <- function(g) {
  m <- sum(g[["y"]] * g[["p"]])
  sum((g[["y"]] - m)^2 * g[["p"]])
}

#' Conway-Maxwell-Poisson family for counts that are under- or
#' over-dispersed, in brms's mode parameterization: dpars `mu` (the
#' location, near the mode) and `shape` (the dispersion, with
#' `shape = 1` giving the Poisson).
#'
#' @noRd
fam_com_poisson <- function(link = "log", link_shape = "log") {
  lk_shape <- dpar_link(link_shape, "shape", "com_poisson",
                        dpar_links_positive)
  frmtmb_family(
    "com_poisson",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "shape"),
    links = list(mu = mu_link(link, "com_poisson"), shape = lk_shape),
    lpdf = function(y, dpars, aterms) {
      s <- dpars[["shape"]]
      cmp_lpmf(y, s * log(dpars[["mu"]]), s)
    },
    cdf_log = function(q, dpars, aterms) {
      com_poisson_cdf_log(q, dpars[["mu"]], dpars[["shape"]])
    },
    valid_y = cmp_valid_y("com_poisson"),
    init_dpars = list(
      mu = function(y, aterms) mean(y) + 0.1,
      shape = function(y, aterms) 1
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) {
        com_poisson_mean(dpars[["mu"]], dpars[["shape"]])
      },
      # the second moment of the mass function itself, one pass over the
      # support per distinct pair
      var_fn = function(dpars, aterms) {
        n <- max(length(dpars[["mu"]]), length(dpars[["shape"]]))
        compois_by_pair(dpars[["mu"]], dpars[["shape"]], n,
                        function(m, s, k) cmp_var(com_poisson_probs(m, s)))
      }
    ),
    # The COM-Poisson has no constructive generative process the way a
    # Poisson or a gamma does: every published sampler works from the
    # unnormalized weights. This one does the same, from the defining
    # weights alone, so it shares no normalizer with the density and
    # checks it independently.
    #
    # Rows sharing a parameter pair share one weight vector. That pays
    # on a factor design, where a handful of pairs cover every row; a
    # continuous predictor gives every row its own pair.
    sim = function(dpars, aterms, n) {
      as.integer(compois_by_pair(dpars[["mu"]], dpars[["shape"]], n,
                                 function(m, s, k) {
        g <- com_poisson_probs(m, s)
        sample(g[["y"]], k, replace = TRUE, prob = g[["p"]])
      }))
    }
  )
}

#' compois()'s log rate on each of `n` rows, the one that puts the mean
#' at `mu` (`cmp_solve()`, the density's own), solved once per distinct
#' pair `(mu, nu)` and for all pairs at once.
#'
#' @noRd
compois_rows_llam <- function(dpars, n) {
  mu <- rep(dpars[["mu"]], length.out = n)
  nu <- rep(dpars[["nu"]], length.out = n)
  key <- paste(mu, nu)
  u <- !duplicated(key)
  cmp_solve(log(mu[u]), nu[u])[match(key, key[u])]
}

#' Fill `n` rows with `f(mu, nu, k)`, called once per distinct pair
#' `(mu, nu)` with `k` the rows that pair has. The work per pair is a
#' pass over the support, which a factor design shares across many rows.
#'
#' @noRd
compois_by_pair <- function(mu, nu, n, f) {
  mu <- rep(mu, length.out = n)
  nu <- rep(nu, length.out = n)
  key <- paste(mu, nu)
  out <- numeric(n)
  for (k in unique(key)) {
    idx <- which(key == k)
    out[idx] <- f(mu[idx[1L]], nu[idx[1L]], length(idx))
  }
  out
}

#' Conway-Maxwell-Poisson family in the MEAN parameterization of
#' glmmTMB's compois(), dpars `mu` (the mean) and `nu` (the dispersion,
#' glmmTMB's `1 / sigma`).
#'
#' @noRd
fam_compois <- function(link = "log", link_nu = "log") {
  lk_nu <- dpar_link(link_nu, "nu", "compois", dpar_links_positive)
  frmtmb_family(
    "compois",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "nu"),
    links = list(mu = mu_link(link, "compois"), nu = lk_nu),
    lpdf = function(y, dpars, aterms) {
      nu <- dpars[["nu"]]
      cmp_lpmf(y, cmp_loglambda(log(dpars[["mu"]]), nu), nu)
    },
    cdf_log = function(q, dpars, aterms) {
      compois_cdf_log(q, dpars[["mu"]], dpars[["nu"]])
    },
    valid_y = cmp_valid_y("compois"),
    init_dpars = list(
      mu = function(y, aterms) mean(y) + 0.1,
      nu = function(y, aterms) 1
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      # the second moment of the mass function itself, one pass over the
      # support per distinct pair
      var_fn = function(dpars, aterms) {
        n <- max(length(dpars[["mu"]]), length(dpars[["nu"]]))
        compois_by_pair(compois_rows_llam(dpars, n), dpars[["nu"]], n,
                        function(l, s, k) {
          cmp_var(com_poisson_support(l, s, exp(l / s)))
        })
      }
    ),
    # draws from the weights at the density's rate, which share no
    # normalizing constant with the density
    sim = function(dpars, aterms, n) {
      as.integer(compois_by_pair(compois_rows_llam(dpars, n), dpars[["nu"]],
                                 n, function(l, s, k) {
        g <- com_poisson_support(l, s, exp(l / s))
        sample(g[["y"]], k, replace = TRUE, prob = g[["p"]])
      }))
    }
  )
}

#' Zero-inflated Poisson, dpars `mu` (the Poisson mean) and `zi` (the
#' probability of a structural zero).
#'
#' @noRd
fam_zi_poisson <- function(link = "log", link_zi = "logit") {
  lk_zi <- dpar_link(link_zi, "zi", "zero_inflated_poisson", dpar_links_unit)
  frmtmb_family(
    "zero_inflated_poisson",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "zi"),
    links = list(mu = mu_link(link, "zero_inflated_poisson"), zi = lk_zi),
    lpdf = function(y, dpars, aterms) {
      # y == 0 is data, so the mixture stays branch-free in parameters.
      # The whole mixture runs in log space: log(1 - zi) is -Inf once
      # the zi predictor separates, and the Poisson's own log P(0) is
      # -mu exactly, with no exp() to underflow.
      i0 <- as.numeric(y == 0)
      g <- dpar_log_complement(dpars, "zi", lk_zi)
      i0 * RTMB::logspace_add(g$l, g$l1m - dpars[["mu"]]) +
        (1 - i0) * (g$l1m + RTMB::dpois(y, dpars[["mu"]], log = TRUE))
    },
    cdf_log = function(q, dpars, aterms) {
      zi_poisson_cdf_pair(q, dpars, aterms, lk_zi)
    },
    valid_y = count_y("zero_inflated_poisson"),
    init_dpars = list(
      mu = function(y, aterms) if (any(y > 0)) mean(y[y > 0]) else 1,
      zi = function(y, aterms) min(max(mean(y == 0) / 2, 0.05), 0.9)
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) (1 - dpars[["zi"]]) * dpars[["mu"]],
      var_fn = function(dpars, aterms) {
        (1 - dpars[["zi"]]) * dpars[["mu"]] * (1 + dpars[["zi"]] *
          dpars[["mu"]])
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rbinom(n, 1, 1 - dpars[["zi"]]) * stats::rpois(n, dpars[["mu"]])
    }
  )
}

#' Zero-inflated negative binomial (nbinom2 variance), dpars `mu`,
#' `shape` and `zi` (the probability of a structural zero).
#'
#' @noRd
fam_zi_negbinomial <- function(link = "log", link_shape = "log",
                               link_zi = "logit") {
  lk_shape <- dpar_link(
    link_shape, "shape", "zero_inflated_negbinomial", dpar_links_positive)
  lk_zi <- dpar_link(
    link_zi, "zi", "zero_inflated_negbinomial", dpar_links_unit)
  lk <- mu_link(link, "zero_inflated_negbinomial")
  frmtmb_family(
    "zero_inflated_negbinomial",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "shape", "zi"),
    links = list(mu = lk, shape = lk_shape, zi = lk_zi),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      g <- dpar_log_complement(dpars, "zi", lk_zi)
      lmu <- robust_logmu(dpars, lk) %||% log(dpars[["mu"]])
      # log P(0) = shape * log(shape / (shape + mu)), which is
      # -shape * log(1 + mu / shape) with the ratio taken in logs
      lsh <- dpar_log(dpars, "shape", lk_shape)
      lp0 <- -dpars[["shape"]] *
        RTMB::logspace_add(0 * lmu, lmu - lsh)
      base <- nb_lpmf(y, lmu, lsh)
      i0 * RTMB::logspace_add(g$l, g$l1m + lp0) + (1 - i0) * (g$l1m + base)
    },
    cdf_log = function(q, dpars, aterms) {
      zi_negbinomial_cdf_pair(q, dpars, aterms, lk, lk_shape, lk_zi)
    },
    valid_y = count_y("zero_inflated_negbinomial"),
    init_dpars = list(
      mu = function(y, aterms) if (any(y > 0)) mean(y[y > 0]) else 1,
      shape = function(y, aterms) 1,
      zi = function(y, aterms) min(max(mean(y == 0) / 2, 0.05), 0.9)
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) (1 - dpars[["zi"]]) * dpars[["mu"]]
    ),
    sim = function(dpars, aterms, n) {
      stats::rbinom(n, 1, 1 - dpars[["zi"]]) *
        stats::rnbinom(n, size = dpars[["shape"]], mu = dpars[["mu"]])
    }
  )
}

#' Hurdle Poisson, dpars `mu` and `hu`. `hu` is the probability of a
#' zero and the positive part is a zero-truncated Poisson, so zeros come
#' only from the hurdle.
#'
#' @noRd
fam_hurdle_poisson <- function(link = "log", link_hu = "logit") {
  lk_hu <- dpar_link(link_hu, "hu", "hurdle_poisson", dpar_links_unit)
  frmtmb_family(
    "hurdle_poisson",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "hu"),
    links = list(mu = mu_link(link, "hurdle_poisson"), hu = lk_hu),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      g <- dpar_log_complement(dpars, "hu", lk_hu)
      # nonzero part is a zero-truncated poisson. Its normalizer
      # log(1 - exp(-mu)) cancels to log(0) once mu underflows below
      # the double epsilon; expm1 keeps it, and the truth there is
      # simply log(mu).
      lztrunc <- log(-expm1(-dpars[["mu"]]))
      i0 * g$l +
        (1 - i0) * (g$l1m + RTMB::dpois(y, dpars[["mu"]], log = TRUE) -
                      lztrunc)
    },
    cdf_log = function(q, dpars, aterms) {
      hurdle_poisson_cdf_pair(q, dpars, aterms, lk_hu)
    },
    valid_y = count_y("hurdle_poisson"),
    init_dpars = list(
      mu = function(y, aterms) if (any(y > 0)) mean(y[y > 0]) else 1,
      hu = function(y, aterms) min(max(mean(y == 0), 0.05), 0.95)
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) {
        # -expm1(): 1 - exp(-mu) is 0 at a mu of 1e-17, and the mean there is 1
        (1 - dpars[["hu"]]) * dpars[["mu"]] / -expm1(-dpars[["mu"]])
      }
    ),
    # The generative process the family's name states: clear the hurdle
    # with probability 1 - hu, and if you do, draw a count that cannot
    # be zero.
    #
    # The positive part is drawn by inverse transform on the Poisson
    # CDF ABOVE its own zero, not by drawing Poisson variates until one
    # comes out positive. Both are correct; only this one has a bounded
    # cost, and the rejection loop degenerates exactly where hurdle
    # models are used, at a small mu, where almost every plain draw is
    # the zero the hurdle already accounts for.
    sim = function(dpars, aterms, n) {
      mu <- rep(dpars[["mu"]], length.out = n)
      hu <- rep(dpars[["hu"]], length.out = n)
      p0 <- exp(-mu)
      # The positive part's support starts at 1, so clamp it there.
      # Two things push qpois() under that floor. The pmin() keeps the
      # probability strictly below one, and at a tiny mu the double
      # grid just under one is too coarse to resolve
      # p0 + u (1 - p0), because 1 - p0 is about mu: below mu of about
      # 1e-14 the smallest representable draws round down to zero,
      # which is the hurdle's own atom rather than the positive part's.
      u <- p0 + stats::runif(n) * (1 - p0)
      (1 - stats::rbinom(n, 1L, hu)) *
        pmax(stats::qpois(pmin(u, 1 - .Machine$double.eps), mu), 1L)
    }
  )
}

#' Hurdle negative binomial (nbinom2 variance), dpars `mu`, `shape` and
#' `hu`. As in `fam_hurdle_poisson()`, `hu` is the probability of a zero
#' and the positive part is the negative binomial truncated at zero.
#'
#' @noRd
fam_hurdle_negbinomial <- function(link = "log", link_shape = "log",
                                   link_hu = "logit") {
  lk_shape <- dpar_link(
    link_shape, "shape", "hurdle_negbinomial", dpar_links_positive)
  lk_hu <- dpar_link(link_hu, "hu", "hurdle_negbinomial", dpar_links_unit)
  lk <- mu_link(link, "hurdle_negbinomial")
  frmtmb_family(
    "hurdle_negbinomial",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "shape", "hu"),
    links = list(mu = lk, shape = lk_shape, hu = lk_hu),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      g <- dpar_log_complement(dpars, "hu", lk_hu)
      # One expression for every mean link. Off the log link, log(mu)
      # is taken here rather than handing dnbinom2() the variance: that
      # forms var - mu by subtraction, which at mu = exp(-25) keeps
      # about five digits of mu^2 / shape
      lmu <- robust_logmu(dpars, lk) %||% log(dpars[["mu"]])
      lsh <- dpar_log(dpars, "shape", lk_shape)
      base <- nb_lpmf(y, lmu, lsh)
      # log P(0) = -shape * log(1 + mu / shape), with the ratio in logs
      lp0 <- -dpars[["shape"]] * RTMB::logspace_add(0 * lmu, lmu - lsh)
      # The truncation normalizer log(1 - P(0)). P(0) tends to one as mu
      # falls, where 1 - exp(lp0) cancels; logspace_sub() switches to
      # expm1() there. brms writes log1m((shape / (mu + shape))^shape),
      # the same quantity with the cancellation left in.
      i0 * g$l +
        (1 - i0) * (g$l1m + base - RTMB::logspace_sub(0 * lp0, lp0))
    },
    cdf_log = function(q, dpars, aterms) {
      hurdle_negbinomial_cdf_pair(q, dpars, aterms, lk, lk_shape,
                                  lk_hu)
    },
    valid_y = count_y("hurdle_negbinomial"),
    init_dpars = list(
      mu = function(y, aterms) if (any(y > 0)) mean(y[y > 0]) else 1,
      shape = function(y, aterms) 1,
      hu = function(y, aterms) min(max(mean(y == 0), 0.05), 0.95)
    ),
    type = "discrete",
    post = list(
      # brms's posterior_epred_hurdle_negbinomial(), with 1 - P(0)
      # formed without the subtraction, as in the density
      mean_fn = function(dpars, aterms) {
        (1 - dpars[["hu"]]) * dpars[["mu"]] /
          nb_mass_above_zero(dpars[["mu"]], dpars[["shape"]])
      },
      var_fn = function(dpars, aterms) {
        mu <- dpars[["mu"]]
        q <- (1 - dpars[["hu"]]) / nb_mass_above_zero(mu, dpars[["shape"]])
        # E[Y^2] of the untruncated NB is mu + mu^2 (1 + 1 / shape)
        q * (mu + mu^2 * (1 + 1 / dpars[["shape"]])) - (q * mu)^2
      }
    ),
    # Inverse transform on the NB CDF above its own zero, for the reason
    # fam_hurdle_poisson() gives: a rejection loop degenerates at the
    # small mu where hurdle models are used. brms's own
    # posterior_predict_hurdle_negbinomial() draws rnbinom(mu - t) + 1,
    # which is not the zero-truncated NB, so frmtmb does not copy it.
    sim = function(dpars, aterms, n) {
      mu <- rep(dpars[["mu"]], length.out = n)
      shape <- rep(dpars[["shape"]], length.out = n)
      hu <- rep(dpars[["hu"]], length.out = n)
      p0 <- 1 - nb_mass_above_zero(mu, shape)
      u <- p0 + stats::runif(n) * (1 - p0)
      (1 - stats::rbinom(n, 1L, hu)) *
        pmax(stats::qnbinom(pmin(u, 1 - .Machine$double.eps),
                            size = shape, mu = mu), 1L)
    }
  )
}

#' `1 - P(Y = 0)` of a negative binomial with mean `mu` and size `shape`,
#' off the tape. Formed without subtracting from one, so a hurdle mean
#' at a small `mu` keeps its digits.
#'
#' @noRd
nb_mass_above_zero <- function(mu, shape) -expm1(-shape * log1p(mu / shape))

#' Bernoulli family for a 0/1 response, single dpar `mu` (the success
#' probability). Robust in the linear predictor, as [fam_binomial()]
#' describes; separation is this family's normal failure mode, so the
#' saturating form is exactly the wrong one here.
#'
#' @noRd
fam_bernoulli <- function(link = "logit") {
  lk <- mu_link(link, "bernoulli")
  frmtmb_family(
    "bernoulli",
    accepts_aterms = "weights",
    dpars = "mu",
    links = list(mu = lk),
    lpdf = function(y, dpars, aterms) {
      lo <- robust_logit(dpars, lk)
      if (is.null(lo)) return(RTMB::dbinom(y, 1, dpars[["mu"]], log = TRUE))
      RTMB::dbinom_robust(y, 1, lo, log = TRUE)
    },
    # residuals(type = "osa") reads its one-step CDF from this; no addition
    # term of this family reads it
    cdf_log = function(q, dpars, aterms) {
      binomial_cdf_log(q, 1, dpar_complement(dpars, "mu", lk))
    },
    valid_y = function(y, aterms) {
      if (!all(y %in% c(0, 1))) {
        frm_stop("bernoulli: response must be 0/1", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) min(max(mean(y), 0.02), 0.98)
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) dpars[["mu"]] * (1 - dpars[["mu"]]),
      dev_fn = function(y, dpars, aterms) {
        binomial_deviance(y, dpars[["mu"]], 1)
      }
    ),
    sim = function(dpars, aterms, n) stats::rbinom(n, 1, dpars[["mu"]])
  )
}

#' Geometric family, single dpar `mu` (the mean). It is the negative
#' binomial with the shape held at one. Under `rate(d)` brms multiplies
#' that shape by `d` as well as the mean, so the density becomes the
#' negative binomial of size `d`.
#'
#' @noRd
fam_geometric <- function(link = "log") {
  lk <- mu_link(link, "geometric")
  frmtmb_family(
    "geometric",
    accepts_aterms = c("weights", "rate", "cens", "trunc"),
    dpars = "mu",
    links = list(mu = lk),
    lpdf = function(y, dpars, aterms) {
      # the negative binomial at shape 1
      lmu <- robust_logmu(dpars, lk) %||% log(dpars[["mu"]])
      d <- aterms[["rate"]]
      if (!is.null(d)) {
        # brms's neg_binomial_2_log(eta + log d, 1 .* d)
        return(nb_lpmf(y, lmu + log(d), log(d)))
      }
      nb_lpmf(y, lmu, 0)
    },
    # negbinomial()'s CDF with the shape held at 1
    cdf_log = function(q, dpars, aterms) {
      negbinomial_cdf_pair(q, dpars, aterms, lk, NULL)
    },
    valid_y = count_y("geometric"),
    init_dpars = list(mu = function(y, aterms) mean(y) + 0.1),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) rate_mean(dpars, aterms),
      var_fn = function(dpars, aterms) {
        mu <- rate_mean(dpars, aterms)
        mu * (1 + mu / rate_shape(1, aterms))
      },
      # negbinomial with the shape fixed at 1
      dev_fn = function(y, dpars, aterms) {
        nbinom_deviance(y, rate_mean(dpars, aterms), rate_shape(1, aterms))
      },
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        nbinom_trunc_mean(rate_mean(dpars, aterms), rate_shape(1, aterms),
                          lb, ub)
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rnbinom(n, size = rate_shape(1, aterms),
                     mu = rate_mean(dpars, aterms))
    }
  )
}

#' Exponential family in the mean parameterization, single dpar `mu`
#' (the mean, that is one over the rate). It supplies a CDF and a
#' truncated mean.
#'
#' @noRd
fam_exponential <- function(link = "log") {
  frmtmb_family(
    "exponential",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "log",
    dpars = "mu",
    links = list(mu = mu_link(link, "exponential")),
    lpdf = function(y, dpars, aterms) {
      -log(dpars[["mu"]]) - y / dpars[["mu"]]
    },
    # a q at or below 0 has F = 0 and S = 1: a trunc(lb = ) below 0 is no
    # truncation, and read at q itself it took |lb| / mu off every row.
    # log F is log(1 - exp(-q / mu)) from log(q / mu), so that it keeps
    # its digits where q / mu is below 1e-16 (positive_pair())
    cdf_log = function(q, dpars, aterms) {
      weibull_cdf_log(q, log(dpars[["mu"]]), 1)
    },
    valid_y = positive_y("exponential"),
    init_dpars = list(mu = function(y, aterms) mean(y)),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) dpars[["mu"]]^2,
      # Gamma with the shape fixed at 1
      dev_fn = function(y, dpars, aterms) gamma_deviance(y, dpars[["mu"]]),
      # int_lb^ub y f(y) dy = (lb + mu) e^{-lb/mu} - (ub + mu) e^{-ub/mu}
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        mu <- dpars[["mu"]]
        lo <- pmax(lb, 0)
        el <- exp(-lo / mu)
        eu <- exp(-ub / mu)
        # Inf * 0 at an absent upper bound; the term is zero there
        hi_term <- ifelse(is.finite(ub), (ub + mu) * eu, 0)
        ((lo + mu) * el - hi_term) / (el - eu)
      }
    ),
    sim = function(dpars, aterms, n) stats::rexp(n, 1 / dpars[["mu"]])
  )
}

#' Weibull family, dpars `mu` and `shape`. As in brms, `mu` is the mean
#' and the scale is `mu / gamma(1 + 1 / shape)`. It supplies a CDF and a
#' truncated mean.
#'
#' @noRd
fam_weibull <- function(link = "log", link_shape = "log") {
  lk_shape <- dpar_link(link_shape, "shape", "weibull", dpar_links_positive)
  frmtmb_family(
    "weibull",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "log",
    dpars = c("mu", "shape"),
    links = list(mu = mu_link(link, "weibull"), shape = lk_shape),
    lpdf = function(y, dpars, aterms) {
      # brms parameterization: mu is the mean, scale = mu/gamma(1+1/k)
      sc <- dpars[["mu"]] / exp(lgamma(1 + 1 / dpars[["shape"]]))
      RTMB::dweibull(y, shape = dpars[["shape"]], scale = sc, log = TRUE)
    },
    # (q / sc)^shape is 0 at q <= 0, read at q = 1 and set to F = 0, so
    # that a negative q is not a NaN and q = 0 not a NaN gradient in the
    # shape (positive_pair())
    cdf_log = function(q, dpars, aterms) {
      k <- dpars[["shape"]]
      weibull_cdf_log(q, log(dpars[["mu"]]) - lgamma(1 + 1 / k), k)
    },
    valid_y = positive_y("weibull"),
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      shape = function(y, aterms) 1.2
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) {
        g1 <- exp(lgamma(1 + 1 / dpars[["shape"]]))
        g2 <- exp(lgamma(1 + 2 / dpars[["shape"]]))
        dpars[["mu"]]^2 * (g2 / g1^2 - 1)
      },
      # int_lb^ub y f(y) dy = scale * gamma(1 + 1/k) * (P(1 + 1/k, zu) -
      # P(1 + 1/k, zl)) with z = (y/scale)^k; scale * gamma(1 + 1/k) = mu
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        k <- dpars[["shape"]]
        sc <- dpars[["mu"]] / exp(lgamma(1 + 1 / k))
        zl <- (pmax(lb, 0) / sc)^k
        zu <- (ub / sc)^k
        dpars[["mu"]] * (stats::pgamma(zu, 1 + 1 / k) -
                      stats::pgamma(zl, 1 + 1 / k)) /
          (exp(-zl) - exp(-zu))
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rweibull(n, shape = dpars[["shape"]],
                      scale = dpars[["mu"]] / gamma(1 + 1 / dpars[["shape"]]))
    }
  )
}

#' Shifted lognormal for response times, dpars `mu`, `sigma` (both on
#' the log scale) and `ndt`, the non-decision time the distribution
#' starts at.
#'
#' @noRd
fam_shifted_lognormal <- function(link = "identity", link_sigma = "log",
                                  link_ndt = "log") {
  lk_sigma <- dpar_link(
    link_sigma, "sigma", "shifted_lognormal", dpar_links_positive)
  lk_ndt <- dpar_link(link_ndt, "ndt", "shifted_lognormal", dpar_links_positive)
  frmtmb_family(
    "shifted_lognormal",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "sigma", "ndt"),
    links = list(mu = mu_link(link, "shifted_lognormal"),
                 sigma = lk_sigma, ndt = lk_ndt),
    lpdf = function(y, dpars, aterms) {
      # y <= ndt gives NaN, which the optimizer treats as a rejected
      # step; the ndt init keeps the start feasible
      RTMB::dnorm(log(y - dpars[["ndt"]]), dpars[["mu"]], dpars[["sigma"]],
                                                      log = TRUE) -
        log(y - dpars[["ndt"]])
    },
    cdf_log = function(q, dpars, aterms) {
      shifted_lognormal_cdf_log(q, dpars[["mu"]], dpars[["sigma"]],
                                dpars[["ndt"]])
    },
    valid_y = positive_y("shifted_lognormal"),
    init_dpars = list(
      mu = function(y, aterms) mean(log(y - min(y) / 2)),
      sigma = function(y, aterms) stats::sd(log(y - min(y) / 2)),
      ndt = function(y, aterms) min(y) / 2
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) {
        dpars[["ndt"]] + exp(dpars[["mu"]] + dpars[["sigma"]]^2 / 2)
      }
    ),
    sim = function(dpars, aterms, n) {
      dpars[["ndt"]] + stats::rlnorm(n, dpars[["mu"]], dpars[["sigma"]])
    }
  )
}

#' Hurdle gamma for a non-negative response, dpars `mu`, `shape` and
#' `hu`. `hu` is the probability of an exact zero and the positive part
#' is a mean-parameterized gamma.
#'
#' @noRd
fam_hurdle_gamma <- function(link = "log", link_shape = "log",
                             link_hu = "logit") {
  lk_shape <- dpar_link(
    link_shape, "shape", "hurdle_gamma", dpar_links_positive)
  lk_hu <- dpar_link(link_hu, "hu", "hurdle_gamma", dpar_links_unit)
  frmtmb_family(
    "hurdle_gamma",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "shape", "hu"),
    links = list(mu = mu_link(link, "hurdle_gamma"),
                 shape = lk_shape, hu = lk_hu),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      yp <- y + i0   # dodge dgamma(0) = -Inf; the term carries weight 0
      g <- dpar_log_complement(dpars, "hu", lk_hu)
      i0 * g$l +
        (1 - i0) * (g$l1m +
                      RTMB::dgamma(yp, shape = dpars[["shape"]],
                                   scale = dpars[["mu"]] / dpars[["shape"]],
                                   log = TRUE))
    },
    cdf_log = function(q, dpars, aterms) {
      hurdle_gamma_cdf_pair(q, dpars, aterms, lk_hu)
    },
    valid_y = function(y, aterms) {
      if (any(y < 0)) {
        frm_stop("hurdle_gamma: response must be non-negative", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) if (any(y > 0)) mean(y[y > 0]) else 1,
      shape = function(y, aterms) 1,
      hu = function(y, aterms) min(max(mean(y == 0), 0.05), 0.95)
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) (1 - dpars[["hu"]]) * dpars[["mu"]]
    ),
    sim = function(dpars, aterms, n) {
      stats::rbinom(n, 1, 1 - dpars[["hu"]]) *
        stats::rgamma(n, shape = dpars[["shape"]],
                      scale = dpars[["mu"]] / dpars[["shape"]])
    }
  )
}

#' Hurdle lognormal for a non-negative response, dpars `mu`, `sigma`
#' (both on the log scale) and `hu`, the probability of an exact zero.
#'
#' @noRd
fam_hurdle_lognormal <- function(link = "identity", link_sigma = "log",
                                 link_hu = "logit") {
  lk_sigma <- dpar_link(
    link_sigma, "sigma", "hurdle_lognormal", dpar_links_positive)
  lk_hu <- dpar_link(link_hu, "hu", "hurdle_lognormal", dpar_links_unit)
  frmtmb_family(
    "hurdle_lognormal",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "sigma", "hu"),
    links = list(mu = mu_link(link, "hurdle_lognormal"),
                 sigma = lk_sigma, hu = lk_hu),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      yp <- y + i0
      g <- dpar_log_complement(dpars, "hu", lk_hu)
      i0 * g$l +
        (1 - i0) * (g$l1m +
                      RTMB::dnorm(log(yp), dpars[["mu"]], dpars[["sigma"]],
                                  log = TRUE) - log(yp))
    },
    cdf_log = function(q, dpars, aterms) {
      hurdle_lognormal_cdf_pair(q, dpars, aterms, lk_hu)
    },
    valid_y = function(y, aterms) {
      if (any(y < 0)) {
        frm_stop("hurdle_lognormal: response must be non-negative",
                 call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) {
        if (any(y > 0)) mean(log(y[y > 0])) else 0
      },
      sigma = function(y, aterms) {
        if (sum(y > 0) > 1) stats::sd(log(y[y > 0])) else 1
      },
      hu = function(y, aterms) min(max(mean(y == 0), 0.05), 0.95)
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) {
        (1 - dpars[["hu"]]) * exp(dpars[["mu"]] + dpars[["sigma"]]^2 / 2)
      }
    ),
    sim = function(dpars, aterms, n) {
      stats::rbinom(n, 1, 1 - dpars[["hu"]]) *
        stats::rlnorm(n, dpars[["mu"]], dpars[["sigma"]])
    }
  )
}

#' Zero-inflated binomial, dpars `mu` (the success probability) and `zi`
#' (the probability of a structural zero). Trials come from the
#' `trials()` addition term.
#'
#' @noRd
fam_zi_binomial <- function(link = "logit", link_zi = "logit") {
  lk_zi <- dpar_link(link_zi, "zi", "zero_inflated_binomial", dpar_links_unit)
  lk <- mu_link(link, "zero_inflated_binomial")
  frmtmb_family(
    "zero_inflated_binomial",
    accepts_aterms = c("weights", "trials", "cens", "trunc"),
    dpars = c("mu", "zi"),
    links = list(mu = lk, zi = lk_zi),
    lpdf = function(y, dpars, aterms) {
      size <- aterm_trials(aterms, "zero_inflated_binomial")
      i0 <- as.numeric(y == 0)
      g <- dpar_log_complement(dpars, "zi", lk_zi)
      lo <- robust_logit(dpars, lk)
      if (is.null(lo)) {
        lp0 <- size * log(1 - dpars[["mu"]])
        base <- RTMB::dbinom(y, size, dpars[["mu"]], log = TRUE)
      } else {
        # log P(0) = size * log(1 - mu), both terms off the log-odds
        lp0 <- size * log1m_inv_logit(lo)
        base <- RTMB::dbinom_robust(y, size, lo, log = TRUE)
      }
      i0 * RTMB::logspace_add(g$l, g$l1m + lp0) + (1 - i0) * (g$l1m + base)
    },
    cdf_log = function(q, dpars, aterms) {
      zi_binomial_cdf_pair(q, dpars, aterms, lk, lk_zi)
    },
    valid_y = function(y, aterms) {
      size <- aterm_trials(aterms, "zero_inflated_binomial")
      if (any(y < 0) || any(y > size) || any(y != round(y))) {
        frm_stop("zero_inflated_binomial: response must be integer counts ",
                 "in [0, trials]", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) {
        size <- aterm_trials(aterms, "zero_inflated_binomial")
        min(max(mean(y / size), 0.05), 0.95)
      },
      zi = function(y, aterms) min(max(mean(y == 0) / 2, 0.05), 0.9)
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) {
        (1 - dpars[["zi"]]) * dpars[["mu"]] *
          aterm_trials(aterms, "zero_inflated_binomial")
      }
    ),
    sim = function(dpars, aterms, n) {
      size <- aterm_trials(aterms, "zero_inflated_binomial")
      stats::rbinom(n, 1, 1 - dpars[["zi"]]) *
        stats::rbinom(n, size, dpars[["mu"]])
    }
  )
}

#' Zero-inflated beta for a response in `[0, 1)`, dpars `mu`, `phi` and
#' `zi`, the probability of an exact zero.
#'
#' @noRd
fam_zi_beta <- function(link = "logit", link_phi = "log", link_zi = "logit") {
  lk_phi <- dpar_link(
    link_phi, "phi", "zero_inflated_beta", dpar_links_positive)
  lk_zi <- dpar_link(link_zi, "zi", "zero_inflated_beta", dpar_links_unit)
  lk <- mu_link(link, "zero_inflated_beta")
  frmtmb_family(
    "zero_inflated_beta",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "phi", "zi"),
    links = list(mu = lk, phi = lk_phi, zi = lk_zi),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      ya <- y + i0 * 0.5   # dodge dbeta(0) = -Inf; term carries weight 0
      g <- dpar_log_complement(dpars, "zi", lk_zi)
      mp <- dpar_complement(dpars, "mu", lk)
      i0 * g$l +
        (1 - i0) * (g$l1m +
                      RTMB::dbeta(ya, mp$p * dpars[["phi"]],
                                  mp$q * dpars[["phi"]], log = TRUE))
    },
    cdf_log = function(q, dpars, aterms) {
      zi_beta_cdf_pair(q, dpars, aterms, lk, lk_zi)
    },
    valid_y = function(y, aterms) {
      if (any(y < 0) || any(y >= 1)) {
        frm_stop("zero_inflated_beta: response must be in [0, 1)",
                 call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) {
        if (any(y > 0)) min(max(mean(y[y > 0]), 0.05), 0.95) else 0.5
      },
      phi = function(y, aterms) 5,
      zi = function(y, aterms) min(max(mean(y == 0), 0.05), 0.9)
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) (1 - dpars[["zi"]]) * dpars[["mu"]]
    ),
    sim = function(dpars, aterms, n) {
      stats::rbinom(n, 1, 1 - dpars[["zi"]]) *
        stats::rbeta(n, dpars[["mu"]] * dpars[["phi"]],
          (1 - dpars[["mu"]]) * dpars[["phi"]])
    }
  )
}

#' Zero-one-inflated beta for a response in `[0, 1]`, dpars `mu`, `phi`,
#' `zoi` and `coi`. `zoi` is the probability of an exact 0 or 1, and
#' `coi` is the probability that such a value is 1.
#'
#' @noRd
fam_zoi_beta <- function(link = "logit", link_phi = "log",
                         link_zoi = "logit", link_coi = "logit") {
  nm <- "zero_one_inflated_beta"
  lk_phi <- dpar_link(link_phi, "phi", nm, dpar_links_positive)
  lk_zoi <- dpar_link(link_zoi, "zoi", nm, dpar_links_unit)
  lk_coi <- dpar_link(link_coi, "coi", nm, dpar_links_unit)
  lk <- mu_link(link, nm)
  frmtmb_family(
    nm,
    accepts_aterms = "weights",
    dpars = c("mu", "phi", "zoi", "coi"),
    links = list(mu = lk, phi = lk_phi, zoi = lk_zoi, coi = lk_coi),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      i1 <- as.numeric(y == 1)
      ib <- i0 + i1
      # dodge dbeta() at 0 and 1, where it is -Inf; the term carries
      # weight 0 on those rows
      ya <- y + 0.5 * (i0 - i1)
      gz <- dpar_log_complement(dpars, "zoi", lk_zoi)
      gc <- dpar_log_complement(dpars, "coi", lk_coi)
      mp <- dpar_complement(dpars, "mu", lk)
      ib * gz$l + i0 * gc$l1m + i1 * gc$l +
        (1 - ib) * (gz$l1m +
                      RTMB::dbeta(ya, mp$p * dpars[["phi"]],
                                  mp$q * dpars[["phi"]], log = TRUE))
    },
    cdf_log = function(q, dpars, aterms) {
      zoib_cdf_log(q, beta_cdf_pair(q, dpars, aterms, lk),
                   dpar_log_complement(dpars, "zoi", lk_zoi),
                   dpar_log_complement(dpars, "coi", lk_coi))
    },
    valid_y = function(y, aterms) {
      if (any(y < 0) || any(y > 1)) {
        frm_stop(nm, ": response must be in [0, 1]", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) {
        yi <- y[y > 0 & y < 1]
        if (length(yi)) min(max(mean(yi), 0.05), 0.95) else 0.5
      },
      phi = function(y, aterms) 5,
      zoi = function(y, aterms) min(max(mean(y == 0 | y == 1), 0.05), 0.9),
      coi = function(y, aterms) {
        yb <- y[y == 0 | y == 1]
        if (length(yb)) min(max(mean(yb), 0.05), 0.95) else 0.5
      }
    ),
    type = "continuous",
    post = list(
      # brms's posterior_epred_zero_one_inflated_beta()
      mean_fn = function(dpars, aterms) {
        dpars[["zoi"]] * dpars[["coi"]] +
          (1 - dpars[["zoi"]]) * dpars[["mu"]]
      },
      var_fn = function(dpars, aterms) {
        zoi <- dpars[["zoi"]]
        mu <- dpars[["mu"]]
        m <- zoi * dpars[["coi"]] + (1 - zoi) * mu
        # E[Y^2]: the atom at 1 gives zoi * coi, the beta part its
        # variance mu (1 - mu) / (1 + phi) plus mu^2
        zoi * dpars[["coi"]] +
          (1 - zoi) * (mu * (1 - mu) / (1 + dpars[["phi"]]) + mu^2) - m^2
      },
      fit_check = zoi_beta_fit_check
    ),
    sim = function(dpars, aterms, n) {
      mu <- rep(dpars[["mu"]], length.out = n)
      phi <- rep(dpars[["phi"]], length.out = n)
      edge <- stats::rbinom(n, 1L, dpars[["zoi"]])
      one <- stats::rbinom(n, 1L, dpars[["coi"]])
      ifelse(edge == 1L, one, stats::rbeta(n, mu * phi, (1 - mu) * phi))
    }
  )
}

#' The zero-one-inflated beta's fit-end check: whether the data can
#' identify `coi` at all.
#'
#' `coi` is scored on the rows at exactly 0 or 1 and on nothing else.
#' With no such row its likelihood is flat, the Hessian is singular, and
#' every standard error of the fit comes back `NaN`. `frm()` itself
#' said nothing; `vcov()` and `summary()` warn later, naming `zoi` and
#' `coi` as flat but not why. With rows at one end only, `coi` runs to
#' that boundary without any warning. brms fits both through its
#' `beta(1, 1)` prior on `coi`; maximum likelihood cannot, so the fit
#' says which case it is in and what to use instead. A `coi` held at a
#' constant, `bf(coi = 0.5)`, has nothing to identify.
#'
#' @noRd
zoi_beta_fit_check <- function(fit, resp) {
  lp <- fit$frame[["linpreds"]][[linpred_key(resp, "coi")]]
  if (is.null(lp) || !is.null(lp[["constant"]])) return(invisible(NULL))
  y <- fit$frame[["y"]][[resp]]
  n0 <- sum(y == 0)
  n1 <- sum(y == 1)
  if (n0 > 0L && n1 > 0L) return(invisible(NULL))
  what <- if (n0 + n1 == 0L) {
    paste0("has no exact 0 or 1, so zoi goes to 0, coi has no data, the ",
           "Hessian is singular and no standard error of the fit is ",
           "usable. Use Beta(), or hold coi at a value with ",
           "bf(coi = 0.5)")
  } else {
    paste0("has exact ", if (n0 > 0L) "0s but no 1" else "1s but no 0",
           ", so coi goes to ", if (n0 > 0L) "0" else "1", " and its ",
           "standard error is not usable. Use zero_inflated_beta() on ",
           if (n0 > 0L) "y" else "1 - y", ", or hold coi at a value ",
           "with bf(coi = )")
  }
  pars <- if (n0 + n1 == 0L) outer_par_names(fit) else {
    se_lp_pars(fit, resp, "coi")
  }
  se_explain(fit, pars)
  # a verdict of the certificate: the warning holds these parameters
  # from the standard-error check and the flat-direction test, so as a
  # plain warning it left the fit "certified"
  cert_say("zero_one_inflated_beta: the response ",
           if (length(fit$spec$responses) > 1L) paste0(resp, " "),
           what, cert = "zoi_coi", pars = pars)
  invisible(NULL)
}

#' Extended-support beta (Kosmidis and Zeileis 2024), brms's `xbeta`,
#' dpars `mu`, `phi` and `kappa`, for a response in `[0, 1]`.
#'
#' A latent `Z ~ Beta(mu phi, (1 - mu) phi)` is stretched to
#' `(1 + 2 kappa) Z - kappa` and censored at 0 and 1, so the ends carry
#' the latent mass beyond them: `P(Y = 0) = I_q(a, b)` and
#' `P(Y = 1) = I_q(b, a)` with `q = kappa / (1 + 2 kappa)`, the second
#' because `1 - (1 + kappa) / (1 + 2 kappa)` is that same `q`. `mu` is
#' the latent mean, not the mean of `Y`; `post$mean_fn` is the mean of
#' `Y`, brms's `posterior_epred_xbeta()`.
#'
#' @noRd
fam_xbeta <- function(link = "logit", link_phi = "log", link_kappa = "log") {
  nm <- "xbeta"
  lk_phi <- dpar_link(link_phi, "phi", nm, dpar_links_positive)
  lk_kappa <- dpar_link(link_kappa, "kappa", nm, dpar_links_positive)
  lk <- mu_link(link, nm)
  frmtmb_family(
    nm,
    accepts_aterms = "weights",
    dpars = c("mu", "phi", "kappa"),
    links = list(mu = lk, phi = lk_phi, kappa = lk_kappa),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y <= 0)
      i1 <- as.numeric(y >= 1)
      ib <- i0 + i1
      phi <- dpars[["phi"]]
      kap <- dpars[["kappa"]]
      mp <- dpar_complement(dpars, "mu", lk)
      a <- mp$p * phi
      b <- mp$q * phi
      d <- 1 + 2 * kap
      # a boundary row is moved to the middle for the interior term, which
      # carries weight 0 there, so that the density is not read at an edge
      z <- (y * (1 - ib) + 0.5 * ib + kap) / d
      zc <- ((1 - y) * (1 - ib) + 0.5 * ib + kap) / d
      # The beta log density is formed here rather than by
      # RTMB::dbeta(): with z on the tape (it moves with kappa) that
      # returns a NaN gradient once the shapes pass about 1e3, and its
      # lgamma() form loses digits in proportion to phi
      # (log_dbeta_blend())
      out <- (1 - ib) * (log_dbeta_blend(z, zc, mp$p, mp$q, phi) - log(d))
      # The incomplete beta is taken on the boundary rows alone, at about
      # 15 us a row in a gradient sweep; log_ibeta_half() says why it is
      # not RTMB::pbeta().
      w0 <- which(i0 == 1)
      w1 <- which(i1 == 1)
      if (length(w0) || length(w1)) {
        # scalars broadcast to one value per row before rows are picked
        q <- kap / d + 0 * y
        a <- a + 0 * y
        b <- b + 0 * y
        if (length(w0)) out[w0] <- log_ibeta_half(q[w0], a[w0], b[w0])
        if (length(w1)) out[w1] <- log_ibeta_half(q[w1], b[w1], a[w1])
      }
      out
    },
    cdf_log = function(q, dpars, aterms) {
      xbeta_cdf_log(q, dpar_complement(dpars, "mu", lk), dpars[["phi"]],
                    dpars[["kappa"]])
    },
    valid_y = function(y, aterms) {
      if (any(y < 0) || any(y > 1)) {
        frm_stop(nm, ": response must be in [0, 1], where 0 and 1 are ",
                 "the latent mass beyond each end", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) min(max(mean(y), 0.05), 0.95),
      phi = function(y, aterms) 5,
      kappa = function(y, aterms) 0.1
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) {
        xbeta_moments(dpars[["mu"]], dpars[["phi"]], dpars[["kappa"]])$m1
      },
      var_fn = function(dpars, aterms) {
        m <- xbeta_moments(dpars[["mu"]], dpars[["phi"]], dpars[["kappa"]])
        m$m2 - m$m1^2
      },
      fit_check = xbeta_fit_check
    ),
    sim = function(dpars, aterms, n) {
      mu <- rep(dpars[["mu"]], length.out = n)
      phi <- rep(dpars[["phi"]], length.out = n)
      kap <- rep(dpars[["kappa"]], length.out = n)
      z <- stats::rbeta(n, mu * phi, (1 - mu) * phi)
      pmin(pmax((1 + 2 * kap) * z - kap, 0), 1)
    }
  )
}

#' The extended-support beta's fit-end check: is `kappa` placed?
#'
#' Without a row at exactly 0 or 1 only the interior shape places
#' `kappa`, and it can go either way. It can run to zero, where the
#' model is `Beta()` (log kappa -22.9 with a
#' standard error of 1.1e4, and `Beta()`'s log-likelihood to the digit),
#' or it can grow with `phi` along a ridge and beat `Beta()`: the
#' data drawn with kappa 1 and phi 200 reach their
#' optimum near kappa 47 and phi 2e5, 6.04 log-likelihood units above
#' `Beta()`. So the check reads where the fit
#' landed, not only the data. With no row at 0 or 1 it warns when
#' `kappa` is below 1e-6 at every row, where the ends carry no mass, or
#' when a coefficient of a log-link `kappa` has a standard error above
#' 10 (a 95% interval wider than a factor of e^39) or none at all.
#'
#' The fitted value alone missed two cases (the re-check's n3):
#' a `kappa` that stopped at 3.4e-5, still
#' on its way to 0, with a standard error of 96, and `kappa ~ x`, whose
#' largest row reached 0.024 while the smallest reached 1.3e-10, with
#' standard errors of 22 and 9.4. The standard error catches both. The
#' eight fits there whose `kappa` the interior shape really placed had
#' standard errors of 1.3 to 6.9. A rule on the SMALLEST row kappa was
#' tried and dropped: `kappa ~ x` with a real slope (log kappa = -1 + 3x,
#' x in (-4.7, 0)) runs some rows to 2e-10 while its standard errors are
#' 0.26 and 1.38, 28 log-likelihood units above `Beta()` (seeds 402 and
#' 403).
#' The standard errors cost a `sdreport()`, which the fit keeps for
#' `summary()`, and are read only when no row is at 0 or 1. brms fits
#' such data through its `gamma(0.01, 0.01)` prior on `kappa`. One end
#' in the data is enough to place `kappa`, and a `kappa` held at a
#' constant has nothing to place.
#'
#' @noRd
xbeta_fit_check <- function(fit, resp) {
  lp <- fit$frame[["linpreds"]][[linpred_key(resp, "kappa")]]
  if (is.null(lp) || !is.null(lp[["constant"]])) return(invisible(NULL))
  y <- fit$frame[["y"]][[resp]]
  if (any(y <= 0 | y >= 1)) return(invisible(NULL))
  kap <- eval_dpars(fit)[[resp]][["kappa"]]
  why <- if (max(kap) < 1e-6) {
    paste0("kappa ran to 0 (at most ", signif(max(kap), 2), "), where ",
           "the model is Beta()")
  } else {
    fam <- fit$spec$responses[[resp]]$family
    se <- if (identical(fam[["links"]][["kappa"]][["name"]], "log")) {
      xbeta_kappa_se(fit, lp)
    }
    bad <- which(!is.finite(se) | se > 10)
    if (length(bad)) {
      j <- bad[which.max(replace(se[bad], !is.finite(se[bad]), Inf))]
      paste0("the standard error of ", names(se)[j], " is ",
             if (is.finite(se[j])) signif(se[j], 2) else "not finite",
             " on the log scale")
    }
  }
  if (is.null(why)) return(invisible(NULL))
  pars <- se_lp_pars(fit, lp = lp)
  se_explain(fit, pars)
  # a record, not a plain warning: see zoi_beta_fit_check()
  cert_say("xbeta: the response ",
           if (length(fit$spec$responses) > 1L) paste0(resp, " "),
           "has no exact 0 or 1, so only the interior shape places ",
           "kappa, and this fit does not place it: ", why, ". Its ",
           "standard error is not usable. Compare with Beta(), or ",
           "hold kappa at a value with bf(kappa = )",
           cert = "xbeta_kappa", pars = pars)
  invisible(NULL)
}

#' The standard errors of `kappa`'s coefficients, on the link scale,
#' named as `confint()` names them; NULL when the fit has no
#' `cov.fixed` block for them. A negative variance comes back `NaN`.
#'
#' @noRd
xbeta_kappa_se <- function(fit, lp) {
  cp <- lp[["par"]]
  V <- tryCatch(sdr_of(fit)$cov.fixed, error = keep_missing(NULL))
  if (is.null(V) || !cp %in% rownames(V)) return(NULL)
  pos <- seq_along(fit$frame[["par_template"]][[cp]])
  if (cp == "betad") pos <- setdiff(pos, fit$frame[["betad_fixed_idx"]])
  rows <- which(rownames(V) == cp)[match(lp[["idx"]], pos)]
  rows <- rows[!is.na(rows)]
  if (!length(rows)) return(NULL)
  v <- diag(V)[rows]
  se <- sqrt(abs(v))
  se[!is.finite(v) | v < 0] <- NaN
  onm <- outer_par_names(fit)
  names(se) <- if (length(onm) == nrow(V)) {
    onm[rows]
  } else {
    paste0("kappa[", seq_along(rows), "]")
  }
  se
}

#' `log I_x(a, b)`, the log regularized incomplete beta, for `x` below
#' one half, on the tape or off it.
#'
#' `RTMB::pbeta()` is exact in its value and first two derivatives, and
#' its THIRD derivatives come back `NaN` at ordinary points: 60 of 3840
#' random points an xbeta fit visits, most where one shape is small and
#' `I` is near one. The Laplace
#' approximation needs third derivatives, so an xbeta fit with a random
#' effect and rows at 0 or 1 stopped at "NA/NaN gradient evaluation" on
#' its first try.
#'
#' Two methods, blended so that the value and its first two derivatives
#' join everywhere:
#'
#' - The continued fraction of Numerical Recipes' `betacf()`, to a fixed
#'   101 terms and evaluated from the bottom up, which is arithmetic and
#'   differentiates to any order. It converges for `x` below
#'   `m = (a + 1) / (a + b + 2)`, and its complement `1 - I_{1-x}(b, a)`
#'   above. The two are blended over `[m + sd / 2, m + 3 sd / 2]` (`sd`
#'   the beta's standard deviation), where both hold, each read at `x`
#'   clamped to that band, so the one weighted zero cannot put a `NaN`
#'   through its weight. Top down (Lentz's order) the first partial
#'   denominator vanishes at `x = (a + 1) / (a + b)`, inside the band:
#'   evaluated that way it gave `NaN` at `x = 0.041`, `a = 40`,
#'   `b = 960`. The fraction needs about `sqrt(max(a, b))` steps within
#'   a few `sd` of `m` (an Rmpfr run: over 1000 at shape
#'   1e6), so on its own it was wrong there at large shapes: 2.5e-2 in
#'   the log value at a shape sum of 1e5, and a jump in the gradient
#'   across `x = m`.
#' - `RTMB::pbeta()` within 6 `sd` of `m` once `a b / (a + b)` passes 150,
#'   the region where the fraction is short. There the probability is
#'   moderate, so `log()` of it neither underflows nor loses digits,
#'   and its third derivatives were finite at all of 20000 random points.
#'   They are all `NaN` at the mean itself,
#'   which `log_pbeta_ad()` steps around. Where it carries no weight it
#'   is read at shapes raised to 150 and `x` held within 6.5 `sd` of that
#'   mean, a point of the same region, for the same reason.
#'
#' The blends are quintic smoothsteps, in `|x - m| / sd` between 5 and 6
#' and in `log(a b / (a + b))` between `log(150)` and `log(450)`, where
#' both methods hold. Measured against `stats::pbeta(log.p = TRUE)`,
#' relative and floored at one (it is within 1e-13 of Rmpfr at the
#' worst points): on a grid of 4867 points,
#' shapes 1e-3 to 1e7 in half decades with `x` at `m`, near it and at
#' every blend edge,
#' the worst is 3.1e-14 while both shapes
#' are below 1e4, and by the larger shape 4.9e-14 to 1e5, 1.7e-13 to 1e6
#' and 3.0e-13 to 1e7. Against Rmpfr the bound at 1e7 is 7.2e-13, at
#' (1e7, 1e7) just below the tie of `log_pbeta_ad()`, where
#' `stats::pbeta()` itself is 2.9e-13 out (the final check). At 3167
#' random points the worst is 5.5e-13 and 3.3e-13
#' at `x == m` exactly; the gradient is within 6.7e-14 of
#' `RTMB::pbeta()`'s exact one where the two are compared. First to
#' third derivatives are finite at every point of both. The value moves
#' across each blend edge as its gradient predicts, to 1.6e-13.
#' A gradient
#' sweep costs 14.5 us a row, 1.04 times the plain fraction's and 9.1 times
#' `log(RTMB::pbeta())`.
#'
#' @noRd
log_ibeta_half <- function(x, a, b, N = 50L) {
  s <- a + b
  m <- (a + 1) / (s + 2)
  sd <- sqrt(a * b / (s * s * (s + 1)))
  # The fraction and its complement, blended over [m + sd / 2,
  # m + 3 sd / 2]. The band sits above m because there the fraction still
  # holds (it reads 1e-11 at worst at m + 1.5 sd) and below m + sd / 2 the
  # complement does not: it lost 2.7e-4 of the log value at m - 2 sd with
  # a = 0.3, b = 7, and 1.9e-10 at m - sd with a = 60, b = 8e5.
  # The complement's prefactor takes log(1 - y)
  # and log(y) of y = 1 - xc from xc itself, which the rounded 1 - xc
  # cost 1e-11 of at a = 0.3, b = 8e5, and its odd terms take xc too
  # (log_ibeta_cf()).
  sh <- ibeta_shape(a, b)
  wd <- ad_smooth01((m + 1.5 * sd - x) / sd)
  xd <- ad_min(x, m + 1.5 * sd)
  ld <- log_ibeta_cf(xd, a, b, N, log_ibeta_pre(xd, sh))
  xc <- ad_max(x, m + 0.5 * sd)
  # the prefactor of I_{1 - xc}(b, a) is the one of I_xc(a, b)
  lc <- log_ibeta_cf(1 - xc, b, a, N, log_ibeta_pre(xc, sh), xc = xc)
  # I_{1-x}(b, a) is at most one half on its own side of the band; past
  # it the weight is zero and the cap only keeps log1p() finite. The cap
  # side has to come out exactly: cap - pos(cap - lc) is cap there, where
  # the other spelling rounded to 0 and gave log(0)
  cap <- log1p(-2^-53)
  lc <- cap - ad_pos(cap - lc)
  lcf <- wd * ld + (1 - wd) * log1p(-exp(lc))
  # within 6 sd of the mean at large shapes, RTMB::pbeta()
  k <- abs(x - m) / sd
  # a b / (a + b) lies between min(a, b) / 2 and min(a, b) and, unlike
  # min(), is smooth where a = b
  ws <- ad_smooth01((log(a * b / s) - log(150)) / (log(450) - log(150)))
  wp <- ws * ad_smooth01(6 - k)
  a2 <- ad_max(a, 150)
  b2 <- ad_max(b, 150)
  s2 <- a2 + b2
  m2 <- a2 / s2
  sd2 <- sqrt(a2 * b2 / (s2 * s2 * (s2 + 1)))
  x2 <- ad_max(ad_min(x, m2 + 6.5 * sd2), m2 - 6.5 * sd2)
  (1 - wp) * lcf + wp * log_pbeta_ad(x2, a2, b2)
}

#' `log(RTMB::pbeta(x, a, b))` with finite derivatives at the mean.
#'
#' `RTMB::pbeta()`'s gradient, Hessian and third derivatives are all
#' `NaN` at `x == a / (a + b)` to within an ulp, and finite from a
#' relative distance of 1e-15 (the re-check's n1).
#' Below the mean this uses `I_x(a, b) = I_x(a + 1, b) +
#' x^a (1 - x)^b / (a B(a, b))`, whose `pbeta()` has ITS tie at
#' `(a + 1) / (a + b + 1)`, above the mean by `b / ((a + b) (a + b + 1))`.
#' The two forms are blended over the middle half of the gap between the
#' two ties, each read at `x` clamped out of its own tie, so the one
#' weighted zero never reaches a `NaN`. Both are exact, so the blend
#' costs nothing in the value.
#'
#' It does cost the higher derivatives inside the blend: the weight's
#' k-th derivative scales as `gap^-k`, with the gap about `1 / (a + b)`,
#' and multiplies the rounding difference of the two forms. The third
#' derivatives there are off by up to 0.12 relative at (1e6, 3e6) and
#' 7.7e-5 at (3e4, 7e4), the second by up to 1.3e-6, where plain
#' `log(RTMB::pbeta())` is good to 3e-9 (the final check). The blend cannot
#' leave the gap between the
#' two ties, so widening it within the gap gains at most a factor of 4.
#' The band is about `1 / sqrt(a)` sd wide, few rows land in it, and
#' values and first derivatives are unaffected.
#'
#' @noRd
log_pbeta_ad <- function(x, a, b) {
  s <- a + b
  t1 <- a / s
  gap <- b / (s * (s + 1))
  lo <- t1 + 0.25 * gap
  w <- ad_smooth01((x - lo) / (0.5 * gap))
  xa <- ad_max(x, lo)
  xb <- ad_min(x, lo + 0.5 * gap)
  la <- log(RTMB::pbeta(xa, a, b))
  lb <- log(RTMB::pbeta(xb, a + 1, b) +
              exp(log_ibeta_pre(xb, ibeta_shape(a, b, large = TRUE)) -
                    log(a)))
  w * la + (1 - w) * lb
}

#' Tape-safe `max(u, 0)`, `min(x, m)` and `max(x, m)`. The last two
#' return `x` bit for bit on its own side, because `(x - m) + (m - x)` is
#' exactly zero; the symmetric `0.5 (x + m - |m - x|)` rounds `x + m`
#' and cost `x` eleven digits at `x = 6.5e-6` against `m = 0.69`.
#'
#' @noRd
ad_pos <- function(u) 0.5 * (u + abs(u))

#' Tape-safe `min(x, m)`, which is `x` bit for bit when `x <= m`.
#'
#' On `m`'s side it is `x - (x - m)`, which keeps the rounding of
#' `x - m`: within half an ulp of `x`, and 0 once `|x|` passes about
#' `2^53 |m|`. A caller whose `x` can lie that far beyond `m` uses
#' `ad_min_far()`.
#'
#' @noRd
ad_min <- function(x, m) x - ad_pos(x - m)

#' Tape-safe `max(x, m)`, which is `x` bit for bit when `x >= m`; on
#' `m`'s side as `ad_min()`'s, so a far `x` uses `ad_max_far()`.
#'
#' @noRd
ad_max <- function(x, m) x + ad_pos(m - x)

#' `ad_min()` that is also `m` bit for bit when `x > m`, however far `x`
#' is. The two exact sides are blended by `i`, which is exactly 0 on
#' `x`'s side and exactly 1 on `m`'s side once `|x - m|` is above 9e-85
#' (`0 / q` and `p / p` are exact), and each side enters as an exact
#' value times 1 plus a finite value times 0. At a tie `x = m` the
#' quotient `i` has gradient `1 / floor` and second derivative
#' `-2 / floor^2`, 1e100 and -2e200 with the floor 1e-100, and the
#' helper multiplies them by `m - (x - p)`, which is 0 there: its own
#' gradient and Hessian at a tie are 0.
#' With a floor of 1e-300 the second derivative overflows, and
#' `0 * Inf` made 3 entries of the GEV's tape Hessian `NaN` at
#' `xi x = 1`. It costs twice the operations of `ad_min()`, which made a
#' censored Gamma fit with a random intercept 1.5 times as slow when
#' every caller used it, so
#' only a caller whose `x` is unbounded beyond `m` reads it: the GEV's
#' clamp of `xi x` to 1, which lost the clamp past `xi x = 1e16`, so that
#' the log density at `xi = -0.9`, `x = -1e19` read `+1e19` where the
#' exact value is `-1.15e21`.
#'
#' @noRd
ad_min_far <- function(x, m) {
  d <- x - m
  a <- abs(d)
  p <- 0.5 * (d + a)
  i <- p / (a + 1e-100)
  (x - p) * (1 - i) + m * i
}

#' `ad_max()` that is also `m` bit for bit when `x < m`, however far `x`
#' is, by the blend of `ad_min_far()`.
#'
#' @noRd
ad_max_far <- function(x, m) {
  d <- m - x
  a <- abs(d)
  p <- 0.5 * (d + a)
  i <- p / (a + 1e-100)
  (x + p) * (1 - i) + m * i
}

#' 0 below 0, 1 above 1, and the quintic smoothstep `10 t^3 - 15 t^4 +
#' 6 t^5` between, whose first and second derivatives vanish at both
#' ends: a blend weight whose use keeps a value and its first two
#' derivatives continuous.
#'
#' @noRd
ad_smooth01 <- function(t) {
  t <- ad_max(ad_min(t, 1), 0)
  t * t * t * (10 - 15 * t + 6 * t * t)
}

#' `log B(a, b)` for the tape, formed as `lgamma(a) - (lgamma(a + b) -
#' lgamma(b))` with the difference from `lgamma_shift_diff()` based at
#' the LARGER shape, so a small shape beside a large one does not cancel
#' two large `lgamma()` values. `RTMB::lbeta()` did, and cost the
#' gradient of `log_ibeta_half()` seven digits at `a = 0.01`, `b = 5e6`.
#'
#' The two orderings are blended over `|b - a| < 0.1 (a + b)`, where both
#' are as good, rather than switched through `min()` and `max()`: RTMB's
#' `abs()` has derivative one at zero, so at `a == b` exactly both of
#' those followed `b` alone and the derivative in `a` came out 0.
#'
#' @noRd
lbeta_ad <- function(a, b) {
  w <- ad_smooth01((b - a) / (0.2 * (a + b)) + 0.5)
  w * (lgamma(a) - lgamma_shift_diff(b, a)) +
    (1 - w) * (lgamma(b) - lgamma_shift_diff(a, b))
}

#' The log of the beta density with shapes `p phi` and `q phi` (`q` the
#' complement of `p`) at `z`, with `zc` the complement of `z` formed on
#' its own, for the tape: the written-out form below `phi = 100`, the
#' deviance form (`log_dbeta_dev()`) above `phi = 10^2.5`, and a blend
#' in `log(phi)` between, as `lbeta_ad()` blends its two orderings.
#'
#' The written-out form `(a - 1) log z + (b - 1) log zc - log B(a, b)`
#' cancels terms of about `phi log 2` to leave one of about `log phi`, so
#' it loses digits in proportion to `phi`. Below the band the density is
#' the written-out form bit for bit, so a fit there is unchanged.
#' Against 256 bits, the largest error over `p` from 1e-12 to
#' `1 - 1e-12` and `z` from 1e-300 to `1 - 1e-9`, relative to
#' `max(1, |log density|)`, at every half decade of `phi`: 4.8e-15 from
#' `phi = 1e-8` to 10 and 8.2e-15 to 100; 3.4e-14 inside the band,
#' never above the worse of the two forms; 1.2e-14 above it to
#' `phi = 1e8` (6.7e-16 at 1e8), where the written-out form alone was
#' 1.5e-12 at `phi = 1e4` and 1.5e-8 at 1e8. The deviance form alone is
#' within 1.7e-14 at every `phi` measured. The band sits where both forms
#' are within 1e-13.
#'
#' @noRd
log_dbeta_blend <- function(z, zc, p, q, phi) {
  w <- ad_smooth01((log(phi) - log(100)) / (0.5 * log(10)))
  a <- p * phi
  b <- q * phi
  w * log_dbeta_dev(z, zc, p, q, phi) +
    (1 - w) * ((a - 1) * log(z) + (b - 1) * log(zc) - lbeta_ad(a, b))
}

#' The log of the beta density in the deviance form R's `dbeta()` takes
#' (Loader's saddle point), with the arguments of `log_dbeta_blend()`:
#' `-phi (z f(p / z) + zc f(q / zc)) - log(z zc) + log(p q phi / (2 pi))
#' / 2 - m(p phi) - m(q phi) + m(phi)`, with `f(r) = r log r + (1 - r)`
#' and `m()` Binet's remainder (`lgamma_binet_any()`). Each term of `f()`
#' is about `r - 1` and their sum is about `(r - 1)^2 / 2`, so `1 - r` is
#' added last: `r log r + 1` first loses the sum to the rounding of 1.
#'
#' @noRd
log_dbeta_dev <- function(z, zc, p, q, phi) {
  r1 <- p / z
  r2 <- q / zc
  -phi * (z * (r1 * log(r1) + (1 - r1)) + zc * (r2 * log(r2) + (1 - r2))) -
    log(z) - log(zc) + 0.5 * (log(p) + log(q) + log(phi) - log(2 * pi)) -
    lgamma_binet_any(p * phi) - lgamma_binet_any(q * phi) +
    lgamma_binet_any(phi)
}

#' Binet's remainder `lgamma(x) - (x - 1/2) log x + x - log(2 pi) / 2`
#' at any `x > 0`, for the tape.
#'
#' From `x = 1` up it is `lgamma_binet()` at `x + 12`, carried down by
#' the recurrence in the form that cancels nothing large, as in
#' `lgamma_shift_diff()`; below `x = 0.1` it is the definition itself,
#' whose terms are then small; between, a blend in `log(x)`. The
#' recurrence alone is weak at a small `x` (4.3e-14 at 1e-10), and below
#' about 1.2e-307 `12 / x` overflows to NaN; held at 1e-300 instead, it
#' moved the beta log density by up to 1.1 where a shape is below that.
#' So each branch reads its argument held inside its own range, and the
#' branch the blend weighs by 0 stays finite. Against 256 bits the
#' error is 0 at `x = 1e-300`, 1.4e-14 at 1e-100 (of a value of 114),
#' 1.8e-15 at 1e-10 and at most 2.1e-15 from 1e-3 to 1e15.
#'
#' @noRd
lgamma_binet_any <- function(x) {
  w <- ad_smooth01(log(x / 0.1) / log(10))
  xl <- ad_max(x, 0.1)
  m <- 12L
  acc <- 0
  for (j in seq_len(m - 1L)) acc <- acc + log1p(j / xl)
  big <- lgamma_binet(xl + m) + (xl + m - 0.5) * log1p(m / xl) - m - acc
  # ad_min() returns 0 past 2^53, where lgamma(0) is Inf
  xs <- ad_min_far(x, 1)
  small <- lgamma(xs) - (xs - 0.5) * log(xs) + xs - 0.5 * log(2 * pi)
  w * big + (1 - w) * small
}

#' `log I_x(a, b)` from the continued fraction alone, valid for
#' `x < (a + 1) / (a + b + 2)`. See `log_ibeta_half()`. `lpre` is
#' `log_ibeta_pre(x, ibeta_shape(a, b))`. `xc`, when given, is `1 - x` held more
#' exactly than `x` holds it, and the odd terms are then formed from it.
#'
#' Each odd level is `1 + e_odd(k) / t`, where `e_odd(k)` is near -1
#' once `a` is large, so `1 + e_odd(k)` cancels. From `x` that loses
#' about `a` ulps; from `xc` it is
#' `((a + k) (2k + 1 - b + (a + b + k) xc) + k (k + 1)) /
#' ((a + 2k) (a + 2k + 1))`, whose large terms are gone. It matters for
#' the complement at `1 - xc` with a large first shape and a small
#' `xc`: 1.1e-11 of the log value at `a = 1`, `b = 1e7` one `sd` above
#' the mean, formed from `x`.
#'
#' @noRd
log_ibeta_cf <- function(x, a, b, N, lpre, xc = NULL) {
  qab <- a + b
  qap <- a + 1
  qam <- a - 1
  # Numerical Recipes' betacf() fraction, 1 / (1 + e1 / (1 + e2 / ...)),
  # to 2 N + 1 terms, evaluated from the bottom up. Lentz's top-down
  # evaluation of the same approximant forms 1 / (1 + e1) on the way,
  # which is infinite at x = (a + 1) / (a + b); bottom up only the
  # approximant's own poles are left. Each odd level 1 + e_odd / t is
  # formed as (p_odd + r) / t with p_odd = 1 + e_odd and r = t - 1,
  # both small where they cancel
  p_odd <- if (is.null(xc)) {
    function(k) 1 - (a + k) * (qab + k) * x / ((a + 2 * k) * (qap + 2 * k))
  } else {
    function(k) {
      ((a + k) * (2 * k + 1 - b + (qab + k) * xc) + k * (k + 1)) /
        ((a + 2 * k) * (qap + 2 * k))
    }
  }
  e_even <- function(k) k * (b - k) * x / ((qam + 2 * k) * (a + 2 * k))
  t <- p_odd(N)
  for (k in rev(seq_len(N))) {
    r <- e_even(k) / t
    t <- (p_odd(k - 1) + r) / (1 + r)
  }
  lpre - log(a) - log(abs(t))
}

#' `log(x^a (1 - x)^b / B(a, b))`, the prefactor of the continued
#' fraction, which is symmetric in `(x, a)` and `(1 - x, b)`. `sh` is
#' `ibeta_shape(a, b)`. `lx` and `l1mx` are `log(x)` and `log(1 - x)`,
#' for a caller that holds `1 - x` more exactly than `x`.
#'
#' Written as `a log x + b log(1 - x) - log B(a, b)` its three terms are
#' each about `a + b` in size and cancel down to a few units near the
#' mean, so at shapes of 1e7 the rounding left 6.5e-10 of the log
#' incomplete beta (the re-check's n2). Once
#' both shapes pass 12, where `lgamma_binet()` is exact, it is formed
#' around the mean `mu = a / (a + b)` instead:
#' `a log(x / mu) + b log((1 - x) / (1 - mu)) + C(a, b)`, with
#' `C = log(a b / (2 pi (a + b))) / 2 + mu(a + b) - mu(a) - mu(b)` from
#' Stirling's formula (`mu()` Binet's remainder), exact, and the two
#' logs from `log1p()` of the relative distance to the mean. An error in
#' the rounded `mu` drops out to first order, because the sum is
#' stationary in `mu` there. The two forms are blended in
#' `a b / (a + b)` over 15 to 30, where both hold; the old one is
#' accurate while a shape is small, because `b log(1 - x)` is then about
#' `a`. `log1p()` of a relative distance near -1 loses what `x` held, so
#' from a relative distance of 1/4 to 1/2 each log is blended into a
#' difference of logs, which is by then far from cancelling.
#'
#' @noRd
log_ibeta_pre <- function(x, sh, lx = log(x), l1mx = log1p(-x)) {
  a <- sh$a
  b <- sh$b
  d <- x - sh$mua
  u <- d / sh$mua
  v <- -d / sh$mub
  wu <- ad_smooth01(4 * abs(u) - 1)
  wv <- ad_smooth01(4 * abs(v) - 1)
  # the argument is held off -1 where its weight is zero, so log1p()
  # stays finite there
  lu <- (1 - wu) * log1p(ad_max(u, -0.75)) + wu * (lx - log(sh$mua))
  lv <- (1 - wv) * log1p(ad_max(v, -0.75)) + wv * (l1mx - log(sh$mub))
  near <- a * lu + b * lv + sh$cst
  if (is.null(sh$lb)) return(near)
  (1 - sh$w) * (a * lx + b * l1mx - sh$lb) + sh$w * near
}

#' The parts of `log_ibeta_pre()` that depend on the shapes alone,
#' formed once for the several points one `log_ibeta_half()` reads.
#' `large = TRUE` promises `a b / (a + b)` of 30 or more, where the
#' form around the mean has all the weight, and skips the other.
#'
#' @noRd
ibeta_shape <- function(a, b, large = FALSE) {
  s <- a + b
  a2 <- ad_max(a, 12)
  b2 <- ad_max(b, 12)
  s2 <- a2 + b2
  list(a = a, b = b, mua = a / s, mub = b / s,
       cst = 0.5 * log(a2 * b2 / (2 * pi * s2)) + lgamma_binet(s2) -
         lgamma_binet(a2) - lgamma_binet(b2),
       lb = if (!large) lbeta_ad(a, b),
       w = if (!large) {
         ad_smooth01((log(a * b / s) - log(15)) / (log(30) - log(15)))
       })
}

#' The first two moments of an extended-support beta response, off the
#' tape.
#'
#' `m1` is brms's `posterior_epred_xbeta()` term for term. With
#' `Y = min(max(d Z - kappa, 0), 1)`, `d = 1 + 2 kappa`,
#' `E[Y] = P(Z > q1) + d E[Z; q0 < Z < q1] - kappa P(q0 < Z < q1)`, and
#' `E[Z^k; .]` is a beta moment times the incomplete beta with the first
#' shape raised by `k`.
#'
#' @noRd
xbeta_moments <- function(mu, phi, kappa) {
  a <- mu * phi
  b <- (1 - mu) * phi
  d <- 1 + 2 * kappa
  q0 <- kappa / d
  q1 <- (1 + kappa) / d
  # P(q0 < Z < q1) and the truncated first and second moments of Z
  p <- stats::pbeta(q1, a, b) - stats::pbeta(q0, a, b)
  e1 <- mu * (stats::pbeta(q1, a + 1, b) - stats::pbeta(q0, a + 1, b))
  e2 <- mu * (a + 1) / (phi + 1) *
    (stats::pbeta(q1, a + 2, b) - stats::pbeta(q0, a + 2, b))
  # P(Z > q1) = I_q0(b, a), without the subtraction from one
  top <- stats::pbeta(q0, b, a)
  list(m1 = top + d * e1 - kappa * p,
       m2 = top + d^2 * e2 - 2 * d * kappa * e1 + kappa^2 * p)
}

#' asym_laplace()'s admissible region for the start check
#' (`frmtmb_family(admissible =)`): every row's scale at least
#' `ald_scale_floor` times the median scale. A scale model can run the
#' sigma of a row whose residual is 0 toward 0, where the likelihood rises
#' without bound: a degenerate limit, not a maximum. The floor is a guard
#' against that limit, not a measured threshold.
#'
#' @noRd
ald_admissible <- function(y, dpars, aterms) {
  s <- as.numeric(dpars[["sigma"]])
  if (!length(s)) return(TRUE)
  all(is.finite(s)) && min(s) >= ald_scale_floor * stats::median(s)
}

#' @noRd
ald_scale_floor <- 1e-8

#' Asymmetric Laplace family, dpars `mu`, `sigma` and `quantile`. At a
#' fixed `quantile` the maximum-likelihood fit gives the quantile
#' regression point estimates.
#'
#' @noRd
fam_asym_laplace <- function(link = "identity", link_sigma = "log",
                             link_quantile = "logit") {
  lk_sigma <- dpar_link(
    link_sigma, "sigma", "asym_laplace", dpar_links_positive)
  lk_quantile <- dpar_link(
    link_quantile, "quantile", "asym_laplace", dpar_links_unit)
  frmtmb_family(
    "asym_laplace",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "no_mode",
    admissible = ald_admissible,
    dpars = c("mu", "sigma", "quantile"),
    links = list(mu = mu_link(link, "asym_laplace"),
                 sigma = lk_sigma, quantile = lk_quantile),
    lpdf = function(y, dpars, aterms) {
      # rho_p(u) = 0.5 * (|u| + (2p - 1) u); ML at fixed quantile p
      # reproduces quantile-regression point estimates
      p <- dpars[["quantile"]]
      u <- (y - dpars[["mu"]]) / dpars[["sigma"]]
      # log(p) + log(1 - p) is the normalizer; an extreme quantile makes
      # one of them -Inf through the logit round trip
      gq <- dpar_log_complement(dpars, "quantile", lk_quantile)
      gq$l + gq$l1m - log(dpars[["sigma"]]) -
        0.5 * (abs(u) + (2 * p - 1) * u)
    },
    cdf_log = function(q, dpars, aterms) {
      asym_laplace_cdf_pair(q, dpars, aterms, lk_quantile)
    },
    init_dpars = list(
      mu = function(y, aterms) stats::median(y),
      sigma = function(y, aterms) stats::sd(y) / 2,
      quantile = function(y, aterms) 0.5
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) {
        dpars[["mu"]] + dpars[["sigma"]] * (1 - 2 * dpars[["quantile"]]) /
          (dpars[["quantile"]] * (1 - dpars[["quantile"]]))
      }
    ),
    sim = function(dpars, aterms, n) {
      p <- dpars[["quantile"]]
      dpars[["mu"]] + dpars[["sigma"]] *
        (stats::rexp(n) / p - stats::rexp(n) / (1 - p))
    }
  )
}

#' Zero-inflated asymmetric Laplace (brms spelling): a point mass at
#' zero mixed with the continuous ALD, so the mixture density is
#' well-defined without the +i0 dodge the discrete zi families need.
#'
#' @noRd
fam_zi_asym_laplace <- function(link = "identity", link_sigma = "log",
                                link_quantile = "logit", link_zi = "logit") {
  lk_sigma <- dpar_link(
    link_sigma, "sigma", "zero_inflated_asym_laplace", dpar_links_positive)
  lk_quantile <- dpar_link(
    link_quantile, "quantile", "zero_inflated_asym_laplace", dpar_links_unit)
  lk_zi <- dpar_link(
    link_zi, "zi", "zero_inflated_asym_laplace", dpar_links_unit)
  frmtmb_family(
    "zero_inflated_asym_laplace",
    accepts_aterms = c("weights", "cens", "trunc"),
    dpars = c("mu", "sigma", "quantile", "zi"),
    links = list(mu = mu_link(link, "zero_inflated_asym_laplace"),
                 sigma = lk_sigma, quantile = lk_quantile,
                 zi = lk_zi),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      p <- dpars[["quantile"]]
      u <- (y - dpars[["mu"]]) / dpars[["sigma"]]
      gq <- dpar_log_complement(dpars, "quantile", lk_quantile)
      ald <- gq$l + gq$l1m - log(dpars[["sigma"]]) -
        0.5 * (abs(u) + (2 * p - 1) * u)
      g <- dpar_log_complement(dpars, "zi", lk_zi)
      i0 * g$l + (1 - i0) * (g$l1m + ald)
    },
    cdf_log = function(q, dpars, aterms) {
      zi_asym_laplace_cdf_pair(q, dpars, aterms, lk_quantile, lk_zi)
    },
    init_dpars = list(
      mu = function(y, aterms) stats::median(y[y != 0]),
      sigma = function(y, aterms) {
        s <- stats::sd(y[y != 0]) / 2
        if (is.finite(s) && s > 0) s else 1
      },
      quantile = function(y, aterms) 0.5,
      zi = function(y, aterms) min(max(mean(y == 0), 0.05), 0.9)
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) {
        (1 - dpars[["zi"]]) *
          (dpars[["mu"]] + dpars[["sigma"]] * (1 - 2 * dpars[["quantile"]]) /
             (dpars[["quantile"]] * (1 - dpars[["quantile"]])))
      }
    ),
    sim = function(dpars, aterms, n) {
      p <- dpars[["quantile"]]
      stats::rbinom(n, 1, 1 - dpars[["zi"]]) *
        (dpars[["mu"]] + dpars[["sigma"]] *
           (stats::rexp(n) / p - stats::rexp(n) / (1 - p)))
    }
  )
}

#' Huber's rho at tuning constant `k`, branch-free:
#' `rho(u) = (u^2 - max(|u| - k, 0)^2) / 2`. Inside the kink the second
#' term is zero and this is the gaussian `u^2 / 2`; outside it the
#' quadratics cancel and leave `k|u| - k^2/2`, the Laplace tail. `max(x,
#' 0)` is written `(x + |x|) / 2`, so nothing branches on a parameter
#' value - the switch between the two regimes has to happen ON the tape,
#' once per observation per gradient evaluation, and an `if` there would
#' bake one regime into the tape for good.
#'
#' @noRd
huber_rho <- function(u, k) {
  a <- abs(u)
  e <- a - k
  0.5 * (a * a - 0.25 * (e + abs(e))^2)
}

#' The normalizing constant of `exp(-rho_k(u))`:
#' `sqrt(2 pi) (2 Phi(k) - 1) + (2 / k) exp(-k^2 / 2)`, the gaussian
#' piece over `[-k, k]` plus the two exponential tails. Written through
#' `dnorm(k)` because `exp(-k^2 / 2) = sqrt(2 pi) phi(k)`; the tests
#' check it against a numeric integral at 1e-10.
#'
#' @noRd
huber_norm <- function(k) {
  sqrt(2 * pi) * (2 * stats::pnorm(k) - 1 + 2 * stats::dnorm(k) / k)
}

#' `E[U^2]` under the standard (sigma = 1) Huber density, for the
#' pearson-residual variance. Both integrals are closed form: the
#' truncated gaussian second moment plus the two exponential tails'.
#'
#' @noRd
huber_var_u <- function(k) {
  ph <- stats::dnorm(k)
  c0 <- 2 * stats::pnorm(k) - 1
  (c0 + 2 * ph * (2 / k + 2 / k^3)) / (c0 + 2 * ph / k)
}

#' Draws from the standard Huber density by inverting its CDF. This runs
#' off the tape, so the three pieces (exponential lower tail, gaussian
#' middle, exponential upper tail) branch freely.
#'
#' @noRd
rhuber_u <- function(n, k) {
  z <- huber_norm(k)
  p0 <- exp(-k^2 / 2) / (k * z)            # F(-k), and 1 - F(k)
  p <- stats::runif(n)
  u <- numeric(n)
  lo <- p < p0
  hi <- p > 1 - p0
  mid <- !lo & !hi
  u[lo] <- (log(p[lo] * k * z) - k^2 / 2) / k
  u[hi] <- (k^2 / 2 - log((1 - p[hi]) * k * z)) / k
  u[mid] <- stats::qnorm(stats::pnorm(-k) +
                           (p[mid] - p0) * z / sqrt(2 * pi))
  u
}

#' Huber's least-favorable density, dpars `mu` and `sigma`. `k` is a
#' fixed tuning constant of the FAMILY, not a dpar: it says where the
#' analyst draws the line between "residual" and "outlier", which is a
#' choice, not a quantity the data identifies. `MASS::rlm()` treats it
#' the same way. Estimating it would let the likelihood buy fit by
#' widening the gaussian core, which is the opposite of what the family
#' is for.
#'
#' @noRd
fam_huber <- function(link = "identity", k = 1.345, link_sigma = "log") {
  lk_sigma <- dpar_link(link_sigma, "sigma", "huber", dpar_links_positive)
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k <= 0) {
    frm_stop("huber(k =): the tuning constant must be one finite positive ",
             "number; 1.345 (the default, and MASS::rlm()'s) gives 95% ",
             "efficiency against a gaussian", call. = FALSE)
  }
  lognorm <- log(huber_norm(k))
  varu <- huber_var_u(k)
  frmtmb_family(
    "huber",
    accepts_aterms = "weights",
    dpars = c("mu", "sigma"),
    links = list(mu = mu_link(link, "huber"), sigma = lk_sigma),
    lpdf = function(y, dpars, aterms) {
      s <- resid_sd(dpars[["sigma"]], aterms)
      -log(s) - lognorm - huber_rho((y - dpars[["mu"]]) / s, k)
    },
    init_dpars = list(
      mu = function(y, aterms) stats::median(y),
      sigma = function(y, aterms) {
        s <- stats::mad(y)
        if (is.finite(s) && s > 0) s else max(stats::sd(y), 1e-3)
      }
    ),
    type = "continuous",
    post = list(
      # symmetric about mu, so the mean is mu
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) {
        resid_sd(dpars[["sigma"]], aterms)^2 * varu
      },
      # 2 (ll at mu = y - ll at mu), the scale held fixed: 2 sigma^2
      # rho_k(u), which collapses to the gaussian (y - mu)^2 as k grows
      dev_fn = function(y, dpars, aterms) {
        s <- resid_sd(dpars[["sigma"]], aterms)
        2 * s^2 * huber_rho((y - dpars[["mu"]]) / s, k)
      }
    ),
    sim = function(dpars, aterms, n) {
      dpars[["mu"]] + resid_sd(dpars[["sigma"]], aterms) * rhuber_u(n, k)
    }
  )
}

# --- RTMBdist-backed families ---

#' Beta-binomial family in the mean-precision parameterization, dpars
#' `mu` and `phi`. Trials come from the `trials()` addition term.
#'
#' @noRd
fam_beta_binomial <- function(link = "logit", link_phi = "log") {
  lk_phi <- dpar_link(link_phi, "phi", "beta_binomial", dpar_links_positive)
  lk <- mu_link(link, "beta_binomial")
  frmtmb_family(
    "beta_binomial",
    accepts_aterms = c("weights", "trials", "cens", "trunc"),
    dpars = c("mu", "phi"),
    links = list(mu = lk, phi = lk_phi),
    lpdf = function(y, dpars, aterms) {
      size <- aterm_trials(aterms, "beta_binomial")
      # the shapes off the log-odds, so a second shape does not round to 0
      mp <- dpar_complement(dpars, "mu", lk)
      beta_binomial_lpmf(y, size, mp$p * dpars[["phi"]], mp$q * dpars[["phi"]],
                         dpars[["phi"]])
    },
    cdf_log = function(q, dpars, aterms) {
      beta_binomial_cdf_pair(q, dpars, aterms, lk, "beta_binomial")
    },
    valid_y = function(y, aterms) {
      size <- aterm_trials(aterms, "beta_binomial")
      if (any(y < 0) || any(y > size) || any(y != round(y))) {
        frm_stop("beta_binomial: response must be integer counts in ",
                 "[0, trials]", call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) {
        p <- mean(y / aterm_trials(aterms, "beta_binomial"))
        min(max(p, 0.02), 0.98)
      },
      phi = function(y, aterms) 5
    ),
    type = "discrete",
    post = list(
      mean_fn = function(dpars, aterms) {
        dpars[["mu"]] * aterm_trials(aterms, "beta_binomial")
      },
      # without it pearson residuals were refused for want of a variance
      var_fn = function(dpars, aterms) {
        beta_binomial_var(dpars[["mu"]], dpars[["phi"]],
                          aterm_trials(aterms, "beta_binomial"))
      }
    ),
    sim = function(dpars, aterms, n) {
      RTMBdist::rbetabinom(n, aterm_trials(aterms, "beta_binomial"),
                           dpars[["mu"]] * dpars[["phi"]],
                           (1 - dpars[["mu"]]) * dpars[["phi"]])
    }
  )
}

#' The variance of a beta-binomial count with mean `size * mu` and
#' precision `phi`, off the tape.
#'
#' @noRd
beta_binomial_var <- function(mu, phi, size) {
  size * mu * (1 - mu) * (phi + size) / (phi + 1)
}

#' Zero-inflated beta-binomial, dpars `mu`, `phi` and `zi`, as brms
#' 2.23.0 defines it: `P(Y = 0) = zi + (1 - zi) BB(0)` and
#' `P(Y = y) = (1 - zi) BB(y)` above zero, where `BB` is
#' `fam_beta_binomial()`'s density with trials from `trials()`.
#'
#' @noRd
fam_zi_beta_binomial <- function(link = "logit", link_phi = "log",
                                 link_zi = "logit") {
  nm <- "zero_inflated_beta_binomial"
  lk_phi <- dpar_link(link_phi, "phi", nm, dpar_links_positive)
  lk_zi <- dpar_link(link_zi, "zi", nm, dpar_links_unit)
  lk <- mu_link(link, nm)
  frmtmb_family(
    nm,
    accepts_aterms = c("weights", "trials", "cens", "trunc"),
    dpars = c("mu", "phi", "zi"),
    links = list(mu = lk, phi = lk_phi, zi = lk_zi),
    lpdf = function(y, dpars, aterms) {
      size <- aterm_trials(aterms, nm)
      i0 <- as.numeric(y == 0)
      g <- dpar_log_complement(dpars, "zi", lk_zi)
      # the shapes off the log-odds, for the reason fam_beta_binomial()
      # gives; at y = 0 `base` is the beta-binomial's own P(0)
      mp <- dpar_complement(dpars, "mu", lk)
      base <- beta_binomial_lpmf(y, size, mp$p * dpars[["phi"]],
                                 mp$q * dpars[["phi"]], dpars[["phi"]])
      i0 * RTMB::logspace_add(g$l, g$l1m + base) + (1 - i0) * (g$l1m + base)
    },
    cdf_log = function(q, dpars, aterms) {
      zi_beta_binomial_cdf_pair(q, dpars, aterms, lk, lk_zi)
    },
    valid_y = function(y, aterms) {
      size <- aterm_trials(aterms, nm)
      if (any(y < 0) || any(y > size) || any(y != round(y))) {
        frm_stop(nm, ": response must be integer counts in [0, trials]",
                 call. = FALSE)
      }
    },
    init_dpars = list(
      mu = function(y, aterms) {
        p <- mean(y / aterm_trials(aterms, nm))
        min(max(p, 0.02), 0.98)
      },
      phi = function(y, aterms) 5,
      zi = function(y, aterms) min(max(mean(y == 0) / 2, 0.05), 0.9)
    ),
    type = "discrete",
    post = list(
      # brms's posterior_epred_zero_inflated_beta_binomial()
      mean_fn = function(dpars, aterms) {
        (1 - dpars[["zi"]]) * dpars[["mu"]] * aterm_trials(aterms, nm)
      },
      var_fn = function(dpars, aterms) {
        size <- aterm_trials(aterms, nm)
        mu <- dpars[["mu"]]
        q <- 1 - dpars[["zi"]]
        # E[Y^2] = (1 - zi) (Var BB + E[BB]^2)
        q * (beta_binomial_var(mu, dpars[["phi"]], size) + (size * mu)^2) -
          (q * size * mu)^2
      }
    ),
    sim = function(dpars, aterms, n) {
      size <- aterm_trials(aterms, nm)
      (1 - stats::rbinom(n, 1L, dpars[["zi"]])) *
        RTMBdist::rbetabinom(n, size, dpars[["mu"]] * dpars[["phi"]],
                             (1 - dpars[["mu"]]) * dpars[["phi"]])
    }
  )
}

#' The skew normal's log density in the mean parameterization, as
#' RTMBdist's `dskewnorm2()` computes it, with `log Phi(alpha * z)` read
#' by pnorm_log_tape().
#'
#' A simulated (`simref`) or `osa` response goes to `dskewnorm2()`,
#' which handles those classes.
#'
#' @noRd
skew_normal_lpdf <- function(y, mu, sigma, alpha) {
  if (inherits(y, "simref") || inherits(y, "osa")) {
    return(RTMBdist::dskewnorm2(y, mu, sigma, alpha, log = TRUE))
  }
  if (!inherits(sigma, "advector") && any(sigma <= 0, na.rm = TRUE)) {
    frm_stop("skew_normal: sigma must be strictly positive", call. = FALSE)
  }
  # an infinite response has density 0, as dskewnorm2() gives it; its
  # alpha * z is not finite, where pnorm_log_tape() is NaN
  inf_y <- !inherits(y, "advector") && any(is.infinite(y))
  if (inf_y) {
    off <- ifelse(is.infinite(y), -Inf, 0)
    y <- ifelse(is.infinite(y), 0, y)
  }
  # dskewnorm2()'s operations in its order, so that the value is the
  # same to the last bit
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - (2 * delta^2) / pi)
  xi <- mu - omega * delta * sqrt(2 / pi)
  z <- (y - xi) / omega
  ld <- RTMB::dnorm(z, log = TRUE) +
    (log(2) - log(omega) + pnorm_log_tape(alpha * z))
  if (inf_y) ld + off else ld
}

#' `log(pnorm(w))` on the tape, with a derivative that stays right in
#' the tails.
#'
#' RTMB's derivative of `pnorm(log.p = TRUE)` degrades below about -1e3
#' and is wrong far out: 1.0 in place of 1e9 at -1e9, NaN near -4.46e9
#' (an upstream RTMB issue). A quadrature rule's far nodes put a
#' run-off skew normal's `alpha * z` there at a weight of 0, and 0 times
#' NaN made the whole gradient NaN, so the stationary escape's restarts
#' raised. So below `-cap` the log
#' is read at `-cap` and continues with the tail's leading terms in
#' `m = min(w, -cap)`, `(cap^2 - m^2) / 2 - log((m + 1 / m) / (-cap - 1 /
#' cap))`: the one log is `log(-m) + 1 / m^2` to `1 / (2 m^4)`, which
#' leaves `2 / w^4` of the value (2e-12 at -1000; the `1 / w^2` term alone
#' is 1e-6 per row there). Above `cap` the log is -0 to the last bit, so
#' it is read at `w` less its excess `h` over `cap`, plus `log1p(h)`:
#' `w - h` cancels from about 4.5e18 on and gave log(0.5) at 1e200,
#' and `log1p(h)` is 43 or more there, 0
#' with a finite derivative at `h = 0`. The value is -Inf below about
#' -1e154, where `m^2` overflows. A non-finite `w` is NaN;
#' skew_normal_lpdf() reads an infinite response itself.
#'
#' At or above `-cap` and at or below `cap` the value, the first and the
#' second derivative are those of `pnorm(log.p = TRUE)` to the last bit.
#' That needs each shift, `w + cap` and
#' `w - cap`, to be ONE node of the tape: written twice, the two halves
#' of its adjoint reach `w` around the density's own, and 44 percent of
#' the derivatives moved by an ulp. Every term
#' added outside is exactly 0 where `d` and `h` are, and they are 0
#' inside with a zero derivative; `m + 1 / m` rounds there as the
#' constant does, so the log is of exactly 1.
#'
#' Each node is paid at every node of a quadrature rule for every row: an
#' earlier form of 41 tape nodes made a skew-normal quadrature fit with no
#' run-off 2.0 s against RTMB's pnorm's 0.8 s; this one is 32.
#'
#' @noRd
pnorm_log_tape <- function(w, cap = 1000) {
  t <- w + cap
  # min(w + cap, 0): 0 down to -cap, exactly, with a zero derivative
  d <- 0.5 * (t - abs(t))
  s <- w - cap
  # max(w - cap, 0), the same way above
  h <- 0.5 * (s + abs(s))
  e <- w - d - h + log1p(h)
  m <- d - cap
  RTMB::pnorm(e, log.p = TRUE) +
    (0.5 * (cap * cap - m * m) - log((m + 1 / m) / (-cap - 1 / cap)))
}

#' Skew-normal family in the mean parameterization, dpars `mu` (the
#' mean), `sigma` and `alpha` (the skewness). The `alpha` start avoids
#' zero, which is a stationary point of the likelihood, and the family
#' declares that point so a fit that lands on it is sent out from both
#' sides.
#'
#' @noRd
fam_skew_normal <- function(link = "identity", link_sigma = "log",
                            link_alpha = "identity") {
  lk_sigma <- dpar_link(link_sigma, "sigma", "skew_normal", dpar_links_positive)
  lk_alpha <- dpar_link(link_alpha, "alpha", "skew_normal", dpar_links_signed)
  frmtmb_family(
    "skew_normal",
    accepts_aterms = c("weights", "cens", "trunc", "mi", "se"),
    se_dpar = "sigma",
    dpars = c("mu", "sigma", "alpha"),
    links = list(mu = mu_link(link, "skew_normal"),
                 sigma = lk_sigma, alpha = lk_alpha),
    lpdf = function(y, dpars, aterms) {
      skew_normal_lpdf(y, dpars[["mu"]], resid_sd(dpars[["sigma"]], aterms),
                       dpars[["alpha"]])
    },
    cdf_log = function(q, dpars, aterms) {
      skew_normal_cdf_log(q, dpars[["mu"]], resid_sd(dpars[["sigma"]], aterms),
                          dpars[["alpha"]])
    },
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      # sigma here is the CONDITIONAL standard deviation, so the
      # marginal sd(y) overstates it by whatever the mu predictor
      # explains: 2.0x on the measured design. With
      # no mu covariate `resid` IS the response, so this is bitwise the
      # number sd(y) gave before.
      sigma = function(y, aterms, resid) stats::sd(resid),
      # The third argument asks make_start() for the response with its
      # mu predictor taken out. alpha describes the RESIDUAL skew, and
      # a covariate can give the raw response the opposite sign: the
      # start then lands on the wrong side of alpha = 0 and the
      # optimizer stops there, as measured.
      alpha = function(y, aterms, resid) {
        s <- stats::sd(resid)
        m3 <- if (is.finite(s) && s > 0) {
          mean((resid - mean(resid))^3) / s^3
        } else 0
        # a zero third moment would start AT the stationary point, which
        # is the one value from which no optimizer can leave
        if (!is.finite(m3) || m3 == 0) m3 <- 1
        2 * sign(m3) + 0.5 * m3
      }
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      # alpha = 0 is a stationary point of the skew-normal likelihood at
      # EVERY sample, and its information is singular there, so the
      # gradient and the curvature both vanish and no convergence test
      # can see it. An optimizer that stops there has to be sent out
      # from both sides to find out whether it is the maximum.
      stationary = list(alpha = list(at = 0, tol = 0.05, from = c(2, -2)))
    ),
    sim = function(dpars, aterms, n) {
      RTMBdist::rskewnorm2(n, dpars[["mu"]], resid_sd(dpars[["sigma"]], aterms),
                           dpars[["alpha"]])
    }
  )
}

#' Inverse gaussian family, dpars `mu` (the mean) and `shape`. It
#' supplies a CDF and a truncated mean.
#'
#' @noRd
fam_inverse_gaussian <- function(link = "1/mu^2", link_shape = "log") {
  lk_shape <- dpar_link(
    link_shape, "shape", "inverse.gaussian", dpar_links_positive)
  frmtmb_family(
    "inverse.gaussian",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "log",
    dpars = c("mu", "shape"),
    links = list(mu = mu_link(link, "inverse.gaussian"), shape = lk_shape),
    lpdf = function(y, dpars, aterms) {
      RTMBdist::dinvgauss(y, mean = dpars[["mu"]], shape = dpars[["shape"]],
                          log = TRUE)
    },
    cdf_log = function(q, dpars, aterms) {
      inverse_gaussian_cdf_edges(q, dpars[["mu"]], dpars[["shape"]])
    },
    valid_y = positive_y("inverse.gaussian"),
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      shape = function(y, aterms) mean(y)^3 / max(stats::var(y), 1e-8)
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) dpars[["mu"]]^3 / dpars[["shape"]],
      # 1 / shape is the dispersion and divides out
      dev_fn = function(y, dpars, aterms) {
        (y - dpars[["mu"]])^2 / (y * dpars[["mu"]]^2)
      },
      # Partial moment (Jorgensen): E[Y 1{Y <= x}] =
      # mu (Phi(z1) - e^{2 lambda / mu} Phi(-z2)), with the CDF the same
      # pair added instead of subtracted; the exponential factor
      # overflows on its own, so it rides in log space
      trunc_mean_fn = function(dpars, aterms, lb, ub) {
        mu <- dpars[["mu"]]
        lam <- dpars[["shape"]]
        part <- function(x) {
          r <- sqrt(lam / x)
          mu * (stats::pnorm(r * (x / mu - 1)) -
                  exp(2 * lam / mu +
                        stats::pnorm(-r * (x / mu + 1), log.p = TRUE)))
        }
        cdf <- function(x) {
          r <- sqrt(lam / x)
          stats::pnorm(r * (x / mu - 1)) +
            exp(2 * lam / mu +
                  stats::pnorm(-r * (x / mu + 1), log.p = TRUE))
        }
        lo <- pmax(lb, 0)
        pl <- ifelse(lo > 0, part(lo), 0)
        fl <- ifelse(lo > 0, cdf(lo), 0)
        pu <- ifelse(is.finite(ub), part(ub), mu)
        fu <- ifelse(is.finite(ub), cdf(ub), 1)
        (pu - pl) / (fu - fl)
      }
    ),
    sim = function(dpars, aterms, n) {
      RTMBdist::rinvgauss(n, mean = dpars[["mu"]], shape = dpars[["shape"]])
    }
  )
}

#' Ex-gaussian family, dpars `mu`, `sigma` and `beta`.
#' brms parameterization: `mu` is the DISTRIBUTION mean, `beta` the
#' scale of the exponential component (gaussian component sits at
#' `mu - beta`).
#'
#' @noRd
fam_exgaussian <- function(link = "identity", link_sigma = "log",
                           link_beta = "log") {
  lk_sigma <- dpar_link(link_sigma, "sigma", "exgaussian", dpar_links_positive)
  lk_beta <- dpar_link(link_beta, "beta", "exgaussian", dpar_links_positive)
  frmtmb_family(
    "exgaussian",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    dpars = c("mu", "sigma", "beta"),
    links = list(mu = mu_link(link, "exgaussian"),
                 sigma = lk_sigma, beta = lk_beta),
    lpdf = function(y, dpars, aterms) {
      # not RTMBdist::dexgauss(), which approximates from sigma / beta of
      # about 20 on and is 0.16 wrong in the log density there
      b <- dpars[["beta"]]
      s <- dpars[["sigma"]]
      exgauss_lx((y - dpars[["mu"]] + b) / s, s / b) - log(b)
    },
    cdf_log = function(q, dpars, aterms) {
      exgaussian_cdf_log(q, dpars[["mu"]], dpars[["sigma"]],
                         dpars[["beta"]])
    },
    init_dpars = list(
      mu = function(y, aterms) mean(y),
      sigma = function(y, aterms) stats::sd(y) / 2,
      beta = function(y, aterms) stats::sd(y) / 2
    ),
    type = "continuous",
    post = list(
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      var_fn = function(dpars, aterms) dpars[["sigma"]]^2 + dpars[["beta"]]^2
    ),
    sim = function(dpars, aterms, n) {
      RTMBdist::rexgauss(n, dpars[["mu"]] - dpars[["beta"]], dpars[["sigma"]],
                         1 / dpars[["beta"]])
    }
  )
}

# Exact 1{y == k} for k = 1..K built from arithmetic alone. RTMB
# advectors carry no comparison operators, and oneStepPredict re-tapes
# the objective with the response promoted to a parameter, which is what
# breaks the indexing forms below. At integer y this Lagrange basis is
# exact in floating point - off the diagonal one factor is exactly 0, on
# it every factor is exactly 1 - so the taped path and the data path
# agree bit for bit.
#' During oneStepPredict RTMB hands the response to the lpdf as an "osa"
#' object: the taped value in `@x` and the per-row data-term indicator
#' in `@keep`. RTMB's own densities apply the indicator through
#' dGenericOSA, so a hand-written lpdf has to do it itself or every
#' observation stays switched on and the one-step sequence collapses.
#' This returns the pair, or `NULL` when the response is plain data.
#'
#' @noRd
osa_unwrap <- function(y) {
  if (!methods::is(y, "osa")) return(NULL)
  keep <- y@keep
  if (ncol(keep) != 1L) {
    frm_stop("osa_method = \"cdf\" is not supported for this family",
             call. = FALSE)
  }
  list(y = y@x, keep = keep[, 1])
}

#' The `1{y == k}` indicators for `k = 1..K`, one vector per category,
#' from the arithmetic Lagrange basis described above. It works with the
#' response on the AD tape, where comparison operators are not available.
#'
#' @noRd
ord_cat_sel <- function(y, K) {
  lapply(seq_len(K), function(k) {
    s <- 1
    for (j in seq_len(K)) {
      if (j != k) s <- s * ((y - j) / (k - j))
    }
    s
  })
}

#' `1{j < y}` for `j = 1..K-1`, from the same basis.
#'
#' @noRd
ord_cat_below <- function(sel, K) {
  lapply(seq_len(K - 1L), function(j) {
    b <- sel[[j + 1L]]
    if (j + 1L < K) for (k in (j + 2L):K) b <- b + sel[[k]]
    b
  })
}

#' Cumulative ordinal: response in `1..K` (or an ordered factor). The
#' linear predictor has no intercept; K-1 ordered thresholds take its
#' place, parameterized as (tau_1, log increments) in `extra_pars` under
#' `threshold = "flexible"`. The distribution function is read at
#' `disc * (tau_k - eta)`, with `disc` held at one unless the formula
#' models it, as in brms.
#'
#' @noRd
fam_cumulative <- function(link = "logit", link_disc = "log",
                           threshold = "flexible") {
  threshold <- ord_threshold_arg(threshold, "cumulative")
  # brms allows softit here and not for the sequential pair
  lk <- ord_link(link, "cumulative")
  lk_disc <- dpar_link(link_disc, "disc", "cumulative", dpar_links_positive)
  make_lpdf <- function(tmap) {
    force(tmap)
    function(y, dpars, aterms, extra) {
      tau <- tmap(extra$tau_raw)
      eta <- dpars[["mu"]]
      disc <- dpars[["disc"]] %||% 1
      K1 <- length(tau)
      cs <- dpars[[".cs"]]
      ov <- osa_unwrap(y)
      if (!is.null(ov)) {
        return(ord_cumulative_osa(ov, eta, tau, lk, disc, cs, K1))
      }
      # `.gap_floor` is set by an ordinal mixture for its components
      ord_cumulative_logpmf(y, eta, tau, lk, disc, cs = cs,
                            gap_floor = isTRUE(dpars[[".gap_floor"]]))
    }
  }
  fam <- frmtmb_family(
    "cumulative",
    accepts_aterms = c("weights", "thres"),
    family_finalize = thres_finalizer("cumulative", ordered = TRUE,
                                      link = lk),
    dpars = c("mu", "disc"),
    links = list(mu = "identity", disc = lk_disc),
    lpdf = make_lpdf(ord_tau_from_raw_ad),
    valid_y = ord_valid_y("cumulative"),
    type = "ordinal",
    extra_pars = function(y, aterms) {
      ord_tau_init(y, ordered = TRUE, link = lk)
    },
    sim = ord_sim("cumulative", link = lk,
                  tmap = function(raw) ord_tau_from_raw(raw, TRUE)),
    post = list(ord_thresholds = ord_threshold_map(TRUE),
                ord_thresholds_raw = ord_threshold_raw_map(TRUE),
                fit_check = ord_fit_check),
    drop_intercept = TRUE
  )
  ord_family_tail(fam, lk, threshold, make_lpdf,
                  function(tmap) ord_sim("cumulative", link = lk,
                                         tmap = tmap))
}

#' The fields every ordinal constructor sets after `frmtmb_family()`:
#' `disc` held at one unless the formula models it, the threshold
#' structure, and the two factories that `thres_finalizer()` calls to
#' rebuild the density and the simulator once the threshold count is
#' known. A structure other than `"flexible"` needs that count, and the
#' count is a fact of the response.
#'
#' `disc` held at one is also a HIDDEN default: brms shows it nowhere
#' unless the formula models it (no Links entry, no coefficient), so
#' the output a fit prints leaves it out (`lp_hidden_fixed()`) while
#' the objective keeps the mapped coefficient.
#'
#' Two more factories, `(lay, ordered)`, build the grouped density and
#' simulator of `thres(gr = )`. The four common families share
#' `thres_lpdf()` and `thres_sim()`; `hurdle_cumulative()` passes its
#' own, because the grouped density must keep the hurdle.
#'
#' @noRd
ord_family_tail <- function(fam, lk, threshold, make_lpdf, make_sim,
                            make_glpdf = NULL, make_gsim = NULL) {
  fam[["fixed_dpars"]] <- list(disc = 1)
  fam[["hidden_fixed_dpars"]] <- "disc"
  fam[["threshold"]] <- threshold
  fam[["ord_lpdf_make"]] <- make_lpdf
  fam[["ord_sim_make"]] <- make_sim
  nm <- fam[["family"]]
  fam[["ord_glpdf_make"]] <- make_glpdf %||% function(lay, ordered) {
    thres_lpdf(nm, lay, ordered, lk)
  }
  fam[["ord_gsim_make"]] <- make_gsim %||% function(lay, ordered) {
    thres_sim(nm, lay, ordered, lk)
  }
  ord_tag_link(fam, lk)
}

#' The code of an ordinal family's first category: 1, or 0 for a family
#' with brms's `extra_cat` special, whose response has a category 0
#' below the ordinal ones (`hurdle_cumulative()`). An ordinal fit's
#' category probabilities, simulated codes and category means read their
#' codes from here rather than from `seq_len(K)`.
#'
#' @noRd
ord_code0 <- function(fam) if (isTRUE(fam[["extra_cat"]])) 0L else 1L

#' The ordinal families whose thresholds are held ordered, as
#' `(tau_1, log increments)`: brms declares them `ordered` for these two
#' (`brms:::has_ordered_thres()`). Both take `cs()`, as brms fits it,
#' with brms's warning: the offsets can make a row's thresholds cross,
#' and a difference of its probabilities negative.
#'
#' @noRd
ord_ordered_families <- c("cumulative", "hurdle_cumulative")

#' The ordinal family whose thresholds a `cs()` term in the formula of
#' `dpar` would move: the family itself for its `mu`, component `k` of
#' an ordinal mixture for `mu<k>`, and `NULL` for any other dpar, whose
#' predictor reaches no threshold.
#'
#' @noRd
cs_target_family <- function(fam, dpar) {
  mx <- fam[["mix"]][["ord"]]
  if (is.null(mx)) return(if (identical(dpar, "mu")) fam)
  k <- match(dpar, paste0("mu", seq_len(mx$K)))
  if (is.na(k)) NULL else mx$comps[[k]]
}

#' The cumulative log-probability of categories `y` in `1..K`, with the
#' distribution function read at `disc * (tau - eta)`: the data path of
#' the densities of `fam_cumulative()` and `fam_hurdle_cumulative()`.
#'
#' `cs`, the `n x (K - 1)` matrix of `cs()` offsets, moves each row's
#' thresholds to `tau_k - cs_ik`, as brms reads `Intercept -
#' transpose(mucs[n])`. `gap_floor` holds an interior category's
#' probability away from an exact zero (`ord_log_interior()`), which an
#' ordinal mixture asks for.
#'
#' Each category is formed on its own rows, `ord_cum_cat_lp()` on
#' `which(y == k)`; the row sets are data, so the loop over categories
#' is resolved at tape time. A masked form, which evaluates every
#' category's term on every row and multiplies the others by 0, carries
#' every term that is not finite into the rows outside it: `0 * -Inf`
#' is NaN on doubles, and RTMB's `logspace_sub()` passes a NaN
#' derivative through the folded mask into the gradient. Such terms are
#' real: a `cs()` pair that crosses, two thresholds that round to one
#' double at |eta| = 1e16, and a cloglog log probability of 1 - F that
#' is not a double (cumulative("cloglog") at y = 1 and eta = -1000
#' read NaN where its log probability is 0).
#'
#' @noRd
ord_cumulative_logpmf <- function(y, eta, tau, lk, disc = 1, cs = NULL,
                                  gap_floor = FALSE) {
  "[<-" <- RTMB::ADoverload("[<-")
  n <- length(y)
  if (length(eta) < n) eta <- eta + numeric(n)
  if (length(disc) < n) disc <- disc + numeric(n)
  pc <- ord_cum_pieces(lk)
  K1 <- length(tau)
  out <- 0 * eta
  for (k in seq_len(K1 + 1L)) {
    rows <- which(y == k)
    if (!length(rows)) next
    out[rows] <- ord_cum_cat_lp(k, rows, eta, tau, cs, pc, disc, K1,
                                gap_floor)
  }
  out
}

#' The three pieces a cumulative category is made of, for the link
#' `lk`: `lF(x)` and `l1mF(x)`, the log of F and of 1 - F at one
#' threshold, for the first and the last category, and
#' `mid(xa, xb, g, gap_floor, crossable)`, an interior category's log
#' probability from its upper and lower arguments and their gap
#' `g = xa - xb`, formed from the thresholds themselves.
#'
#' A link with `ord_log_gap` (cauchit) reads a category through it and
#' its tails through `ord_lF` and `ord_l1mF`; every other link through
#' its log odds `ord_q()` (`ord_log_interior()`), which never reads `g`,
#' so `g` is not formed on the tape for it.
#'
#' `gap_floor` holds a category of an ordinal mixture away from an
#' exact zero. `crossable` (the `cs()` case) makes a touch undefined
#' instead (`ord_touch_nan()`); see `ord_cum_cat_lp()`.
#'
#' @noRd
ord_cum_pieces <- function(lk) {
  gf <- lk[["ord_log_gap"]]
  if (!is.null(gf)) {
    return(list(lF = lk[["ord_lF"]], l1mF = lk[["ord_l1mF"]],
                mid = function(xa, xb, g, gap_floor, crossable) {
                  if (gap_floor && !crossable && !ord_gap_exact(g)) {
                    g <- ord_gap_lo + 0.5 * ((g - ord_gap_lo) +
                                               abs(g - ord_gap_lo))
                  }
                  v <- gf(xa, xb, g)
                  if (gap_floor && crossable) v + ord_touch_nan(g) else v
                }))
  }
  q <- ord_q(lk)
  list(lF = function(x) log_inv_logit(q(x)),
       l1mF = function(x) log1m_inv_logit(q(x)),
       mid = function(xa, xb, g, gap_floor, crossable) {
         a <- q(xa)
         b <- q(xb)
         if (!crossable) return(ord_log_interior(a, b, gap_floor))
         v <- RTMB::logspace_sub(-b, -a) + log_inv_logit(a) +
           log_inv_logit(b)
         if (gap_floor) v + ord_touch_nan(a - b) else v
       })
}

#' The log-odds form an ordinal family reads its thresholds through: the
#' link's `ord_logit_eta` where it has one, otherwise its `logit_eta`.
#' Every link `ord_link()` admits has one of the two.
#'
#' cauchit, cloglog and probit carry a form for the ordinal families
#' only, so the binomial-type densities, whose `robust_logit()` reads
#' `logit_eta`, do not pay for it on every row. cauchit's plain round
#' trip holds eight digits to |eta| = 3.2e9 for one probability; an
#' ordinal category, a difference of two, is lost from 1e8. cloglog's
#' upper clamp makes a certain category's derivative 0 rather than
#' NaN, and probit's reads the tail's log term past 1000 (the cost per
#' row was measured). cauchit's
#' cumulative categories and sequential hazards do not go through the
#' log odds at all (`ord_cum_pieces()`, `ord_log_cdf_pair()`).
#'
#' @noRd
ord_q <- function(lk) lk[["ord_logit_eta"]] %||% lk[["logit_eta"]]

#' The one-step density of a cumulative model, the response on the tape
#' (`ov`, from `osa_unwrap()`).
#'
#' The category cannot be selected by indexing, because `y` is on the
#' tape, so each category's term is multiplied by its indicator from
#' `ord_cat_sel()`, 1 on its own rows and exactly 0 on the others. A
#' term that is not finite then poisons the rows that do not take it:
#' a `cs()` pair that crosses gave `log` of a negative number, NaN, and
#' `0 * NaN` is NaN, so every row and every residual was lost (300 of
#' 300 rows of a fit with two crossed rows). Each category's term is therefore
#' the
#' signed probability on a scale shifted to the observed category:
#'
#' `P_k = s_k exp(L_k)`, with `L_k` the log of `|P_k|` and `s_k` its
#' sign, and the density `m + log(sum_k sel_k s_k exp(min(L_k - m, 0)))`
#' with `m = sum_k sel_k L_k`, the observed category's `L`. Every term
#' is finite, so a 0 indicator gives 0; the observed category's term is
#' `s_k`, so its log is `L_k` when the category is a probability, NaN
#' when its thresholds cross and `-Inf` when they touch, as the data
#' path gives. An interior `L_k` reads `|1 - e^(qb - qa)|`, with
#' `1e-300` added so that a touching pair it is not observed in stays
#' finite.
#'
#' A link with `ord_log_gap` (cauchit) takes its tails and its interior
#' categories from the same pieces as the data path
#' (`ord_cum_pieces()`), the gap's sign as `s_k` and `1e-300` added to
#' `|g|` for the touch. Through the log odds its category was 4.3e-9
#' off (relative) at |eta| = 1e8, where the data path is exact.
#'
#' @noRd
ord_cumulative_osa <- function(ov, eta, tau, lk, disc, cs, K1) {
  n <- length(ov$y)
  if (length(eta) < n) eta <- eta + numeric(n)
  if (length(disc) < n) disc <- disc + numeric(n)
  K <- K1 + 1L
  sel <- ord_cat_sel(ov$y, K)
  th <- function(j) if (is.null(cs)) tau[j] else tau[j] - cs[, j]
  L <- vector("list", K)
  s <- vector("list", K)
  gf <- lk[["ord_log_gap"]]
  if (!is.null(gf)) {
    xk <- lapply(seq_len(K1), function(j) disc * (th(j) - eta))
    L[[1L]] <- lk$ord_lF(xk[[1L]])
    s[[1L]] <- 1
    L[[K]] <- lk$ord_l1mF(xk[[K1]])
    s[[K]] <- 1
    if (K1 >= 2L) {
      for (k in 2:K1) {
        g <- disc * (th(k) - th(k - 1L))
        L[[k]] <- gf(xk[[k]], xk[[k - 1L]], abs(g) + 1e-300)
        s[[k]] <- sign(g)
      }
    }
    return(ord_osa_combine(L, s, sel, K, ov$keep))
  }
  q <- ord_q(lk)
  qk <- lapply(seq_len(K1), function(j) q(disc * (th(j) - eta)))
  L[[1L]] <- log_inv_logit(qk[[1L]])
  s[[1L]] <- 1
  L[[K]] <- log1m_inv_logit(qk[[K1]])
  s[[K]] <- 1
  if (K1 >= 2L) {
    for (k in 2:K1) {
      d <- qk[[k - 1L]] - qk[[k]]
      L[[k]] <- log_inv_logit(qk[[k]]) + log1m_inv_logit(qk[[k - 1L]]) +
        log(abs(expm1(d)) + 1e-300)
      s[[k]] <- -sign(d)
    }
  }
  ord_osa_combine(L, s, sel, K, ov$keep)
}

#' `ord_cumulative_osa()`'s density from each category's log magnitude
#' `L`, sign `s` and indicator `sel`.
#'
#' @noRd
ord_osa_combine <- function(L, s, sel, K, keep) {
  m <- 0
  for (k in seq_len(K)) m <- m + sel[[k]] * L[[k]]
  tot <- 0
  for (k in seq_len(K)) {
    r <- L[[k]] - m
    tot <- tot + sel[[k]] * s[[k]] * exp(r - 0.5 * (r + abs(r)))
  }
  (m + log(tot)) * keep
}

#' `log P(Y = k)` of a cumulative model on the rows `rows`, from the
#' pieces `pc` of its link (`ord_cum_pieces()`), with the `cs()` offsets
#' `cs` (or `NULL`) taken off each row's thresholds. Below, `q` is the
#' log-odds form the pieces of every link but the cauchit read.
#'
#' `log(F(a) - F(b))` is formed entirely in log space. `q` is the log
#' odds of F, so F is the logistic of it exactly, and for a logistic
#' F(a) - F(b) = (e^-qb - e^-qa) / ((1 + e^-qa)(1 + e^-qb)). The
#' difference of two saturated CDFs loses every digit from |eta| = 20
#' and is exactly 0 by 40; this form has no such point. For the logit q
#' is the identity and the two arguments of logspace_sub differ by
#' disc (tau_k - tau_{k-1}), which does not move with eta; for the
#' others the gap does move with eta, so the conditioning is merely good
#' rather than fixed.
#'
#' Without `cs()` an interior category takes `ord_log_interior()`, with
#' its floor when `gap_floor`. With `cs()` the pair can cross, and a
#' category whose two thresholds cross has a negative "probability", as
#' in brms (its `log_inv_logit_diff()` is then undefined).
#'
#' A crossing stays undefined in an ordinal mixture too, which sets
#' `gap_floor`: the floor of `ord_log_interior()` there would let a
#' component cross its thresholds on the rows another component
#' carries, and a crossed row's other categories then read
#' probabilities summing past one. Measured, that raised the
#' log-likelihood of `mixture(cumulative(), sratio())` with `cs(z)` by
#' up to 115 units on degenerate components.
#' What a mixture needs instead is the TOUCH made undefined as well: at
#' thresholds that are the same double the component's log-probability
#' is `-Inf`, the mixture's value stays finite through the other
#' component, and its gradient is NaN. nlminb's line search, backing
#' off the undefined crossed side, converges onto that boundary and
#' then asks for the gradient there ("NA/NaN gradient evaluation", 1 of
#' 20 data sets once `nlminb_best_par()` was in).
#' `ord_touch_nan()` makes the touch NaN, which the optimizer
#' maps to `+Inf` like the crossing.
#'
#' @noRd
ord_cum_cat_lp <- function(k, rows, eta, tau, cs, pc, disc, K1, gap_floor) {
  e <- eta[rows]
  dk <- disc[rows]
  th <- function(j) if (is.null(cs)) tau[j] else tau[j] - cs[rows, j]
  if (k == 1L) return(pc$lF(dk * (th(1L) - e)))
  if (k == K1 + 1L) return(pc$l1mF(dk * (th(K1) - e)))
  # the gap is a promise: only a link that reads it forms it
  pc$mid(dk * (th(k) - e), dk * (th(k - 1L) - e),
         dk * (th(k) - th(k - 1L)), gap_floor, !is.null(cs))
}

#' `log(F(a) - F(b))` for an interior category, `a` and `b` its two
#' thresholds read on the log-odds scale of the link (`a >= b`).
#'
#' With `gap_floor`, the gap `a - b` is held at `ord_gap_lo` or above.
#' In an ordinal mixture one component can stop using a category, and
#' its threshold increment then runs to 0 until the two thresholds are
#' the same double: `log(0)` with an infinite derivative, which reaches
#' the mixture's gradient as NaN through a component weight of 0 and
#' stops the optimizer ("NA/NaN gradient evaluation"; measured at
#' seed 20261011, with the thresholds 25.76 and
#' 25.76 + exp(-32.85)). It binds only where the two thresholds are the
#' same double: on 100000 random pairs (gaps 1e-12 to 50) its value is
#' the unfloored value bit for bit. Its gradient is not: the rewritten
#' expression tapes other operations, and 8675 of the 200000 partial
#' derivatives differ (median 5.6e-16 relative, up to 4e-3 where `b`
#' is near -40). The floor is off outside a
#' mixture so that a plain fit keeps its gradient, and so its
#' optimizer path, bit for bit.
#'
#' Only for `a >= b`: the minimum form loses `cap` to rounding once
#' `b - a` is positive and returns `log(0)`, so a crossed `cs()` pair
#' must not reach it (`ord_cum_cat_lp()` keeps them apart).
#'
#' @noRd
ord_log_interior <- function(a, b, gap_floor = FALSE) {
  # a reader that asks for the exact value (row_lpdf(exact = TRUE)) gets
  # -Inf at tied thresholds, on doubles only: the tape keeps the floor
  if (!gap_floor || ord_gap_exact(a, b)) {
    return(RTMB::logspace_sub(-b, -a) + log_inv_logit(a) + log_inv_logit(b))
  }
  z <- b - a
  cap <- -ord_gap_lo
  z <- 0.5 * (z + cap - abs(cap - z))
  -b + RTMB::logspace_sub(0 * z, z) + log_inv_logit(a) + log_inv_logit(b)
}

#' The floor of `ord_log_interior()`. Where it
#' binds, the floored value has a zero derivative, but the log's own
#' derivatives at the floor still enter the products of the tape, and
#' the `k`-th is about `lo^-k`. At 1e-300 the second is infinite, so
#' the Hessian (the exact one without random effects) and the Laplace
#' gradient, which takes third derivatives, were NaN wherever two
#' thresholds of a component were the same double: 7 of 320 fits with
#' random effects stopped with "NA/NaN gradient evaluation".
#' At 1e-60 the fourth is 6e240. The
#' floor holds the gap's factor of the category's probability, so it
#' binds only at a tie, as before.
#'
#' @noRd
ord_gap_lo <- 1e-60

#' Zero, with a zero derivative, where `g > 0`; NaN where `g = 0`; and
#' `-Inf` where `g < 0`, which only ever meets a log-density that is
#' already NaN there.
#'
#' Added to a log-density, it makes the point where a category's gap
#' has closed undefined, as the points past it already are, so the
#' optimizer maps both to `+Inf` and never asks for a gradient there.
#' Spelled as a difference of two logs of the same value because the
#' tape folds `0 * x` and `x - x` to a constant and loses the NaN, and
#' with `abs()` in the second log so that plain numeric evaluation
#' warns about nothing.
#'
#' @noRd
ord_touch_nan <- function(g) {
  # an exact reader reads the closed gap as what it is, a probability of
  # 0 (-Inf), and a crossing as the log of a negative number (NaN)
  if (ord_gap_exact(g)) return(0 * g)
  log(g + abs(g)) - log(2 * abs(g))
}

#' Whether the gap floor of an ordinal mixture's interior category is
#' left off for an exact reader: on plain doubles when
#' `row_lpdf(exact = TRUE)` asks (`exact_support()`), so `log_lik()` of
#' draws reads `-Inf` at tied thresholds where the floor gave about
#' -690.8 (`log(1e-300)`, the floor through 0.85.0; `log(ord_gap_lo)`
#' now). The objective and every other evaluation keep the floor.
#'
#' @noRd
ord_gap_exact <- function(...) {
  exact_support() &&
    !any(vapply(list(...), function(v) inherits(v, "advector"), NA))
}

#' Hurdle cumulative (brms 2.23.0 `hurdle_cumulative`), dpars `mu`, `hu`
#' and `disc`. The response is `0..K`: `P(Y = 0) = hu`, and
#' `P(Y = k) = (1 - hu) P_cum(k)` for `k` in `1..K`, where `P_cum` is
#' `fam_cumulative()`'s model with the distribution function read at
#' `disc * (tau_k - eta)`. `disc` is held at one unless the formula
#' models it, as in brms. An ordered-factor response takes its first
#' level as the category 0.
#'
#' @noRd
fam_hurdle_cumulative <- function(link = "logit", link_hu = "logit",
                                  link_disc = "log", threshold = "flexible") {
  threshold <- ord_threshold_arg(threshold, "hurdle_cumulative")
  nm <- "hurdle_cumulative"
  lk <- ord_link(link, nm)
  lk_hu <- dpar_link(link_hu, "hu", nm, dpar_links_unit)
  lk_disc <- dpar_link(link_disc, "disc", nm, dpar_links_positive)
  Fcdf <- lk$linkinv
  make_lpdf <- function(tmap) {
    force(tmap)
    function(y, dpars, aterms, extra) {
      tau <- tmap(extra$tau_raw)
      g <- dpar_log_complement(dpars, "hu", lk_hu)
      # a zero row reads category 1 in the ordinal term, and then the
      # hurdle alone
      base <- ord_cumulative_logpmf(pmax(y, 1), dpars[["mu"]], tau, lk,
                                    dpars[["disc"]] %||% 1,
                                    cs = dpars[[".cs"]],
                                    gap_floor = isTRUE(dpars[[".gap_floor"]]))
      hurdle_cum_combine(y, g, base)
    }
  }
  make_sim <- function(tmap) {
    force(tmap)
    function(dpars, aterms, n, extra) {
      tau <- tmap(extra$tau_raw)
      P <- hurdle_cum_probs(rep(dpars[["mu"]], length.out = n),
                            rep(dpars[["disc"]] %||% 1, length.out = n),
                            tau, Fcdf, cs = dpars[[".cs"]])
      hurdle_cum_draw(P, dpars, n)
    }
  }
  # thres(gr = ): each row reads its own group's slice, through the
  # grouped cumulative density, with the hurdle kept outside it, as
  # brms's hurdle_cumulative_*_merged_lpmf keeps it
  make_glpdf <- function(lay, ordered) {
    base_g <- thres_lpdf("cumulative", lay, ordered, lk)
    function(y, dpars, aterms, extra) {
      g <- dpar_log_complement(dpars, "hu", lk_hu)
      base <- base_g(pmax(y, 1), dpars, aterms, extra)
      hurdle_cum_combine(y, g, base)
    }
  }
  make_gsim <- function(lay, ordered) {
    function(dpars, aterms, n, extra) {
      P <- thres_cat_probs("cumulative", rep(dpars[["mu"]], length.out = n),
                           extra$tau_raw, thres_row_groups(aterms, n), lay,
                           ordered, lk,
                           rep(dpars[["disc"]] %||% 1, length.out = n))
      hurdle_cum_draw(P, dpars, n)
    }
  }
  fam <- frmtmb_family(
    nm,
    accepts_aterms = c("weights", "thres"),
    family_finalize = hurdle_thres_finalizer(lk),
    dpars = c("mu", "hu", "disc"),
    links = list(mu = "identity", hu = lk_hu, disc = lk_disc),
    lpdf = make_lpdf(ord_tau_from_raw_ad),
    valid_y = function(y, aterms) {
      if (any(y < 0) || any(y != round(y))) {
        frm_stop("Family '", nm, "' requires either non-negative ",
                 "integers or ordered factors as responses: 0 for the ",
                 "hurdle and 1..K for the ordinal categories",
                 call. = FALSE)
      }
      if (max(y) < 2) {
        frm_stop("Could not extract the number of thresholds. Family '",
                 nm, "' needs at least 2 ordinal categories above the ",
                 "hurdle, and the response reaches ", max(y),
                 call. = FALSE)
      }
    },
    init_dpars = list(
      hu = function(y, aterms) min(max(mean(y == 0), 0.05), 0.95)
    ),
    type = "ordinal",
    extra_pars = function(y, aterms) {
      ord_tau_init(y[y > 0], ordered = TRUE, link = lk, K = max(y))
    },
    sim = make_sim(function(raw) ord_tau_from_raw(raw, TRUE)),
    post = list(ord_thresholds = ord_threshold_map(TRUE),
                ord_thresholds_raw = ord_threshold_raw_map(TRUE),
                fit_check = ord_fit_check),
    drop_intercept = TRUE
  )
  fam[["extra_cat"]] <- TRUE
  ord_family_tail(fam, lk, threshold, make_lpdf, make_sim,
                  make_glpdf = make_glpdf, make_gsim = make_gsim)
}

#' One draw per row from a hurdle cumulative model: the ordinal
#' category from `P`, the `n x K` probabilities of categories `1..K`,
#' and then the hurdle, which sends a row to 0 with probability `hu`.
#'
#' A row whose `cs()` offsets cross two thresholds has a negative
#' probability in `P`, which is no distribution to draw from, so its
#' draw is `NA`, as its density is `NaN`.
#'
#' @noRd
hurdle_cum_draw <- function(P, dpars, n) {
  K <- ncol(P)
  cp <- t(apply(P, 1L, cumsum))
  if (n == 1L) cp <- matrix(cp, 1L, K)
  cat_ <- pmin(1L + rowSums(cp < stats::runif(n)), K)
  hu <- rep(dpars[["hu"]], length.out = n)
  out <- ifelse(stats::runif(n) < hu, 0L, cat_)
  # only under cs(), as in ord_sim(): ordered thresholds a few ulp apart
  # can give -1e-16 through pnorm()'s rounding
  if (!is.null(dpars[[".cs"]])) out[rowSums(!(P >= 0)) > 0] <- NA_integer_
  out
}

#' A hurdle cumulative row's log-probability: `log hu` on a zero row,
#' and `log(1 - hu)` plus the ordinal term `base` on the others. `g`
#' is `dpar_log_complement()` of `hu`.
#'
#' `base` is formed on every row, a zero row reading category 1, and a
#' zero row's value is then replaced rather than masked: the masked
#' form `i0 * log(hu) + (1 - i0) * (log(1 - hu) + base)` was NaN on
#' doubles wherever a zero row's category-1 term was not finite
#' (0 * -Inf), as at eta = 1e16.
#'
#' @noRd
hurdle_cum_combine <- function(y, g, base) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- g$l1m + base
  z <- which(y == 0)
  if (length(z)) out[z] <- (g$l + numeric(length(out)))[z]
  out
}

#' `ord_tau_from_raw()` for an ordered threshold vector, written so that
#' it tapes: the same map `fam_cumulative()`'s density forms inline.
#'
#' @noRd
ord_tau_from_raw_ad <- function(raw) {
  "[<-" <- RTMB::ADoverload("[<-")
  K1 <- length(raw)
  tau <- rep(raw[1], K1)
  if (K1 > 1) for (k in 2:K1) tau[k] <- tau[k - 1] + exp(raw[k])
  tau
}

#' The `n x K` probabilities of the ordinal categories `1..K` of a
#' cumulative model with discrimination `disc`, in plain doubles, the
#' `cs()` offsets `cs` taken off each row's thresholds.
#'
#' @noRd
hurdle_cum_probs <- function(eta, disc, tau, Fcdf, cs = NULL) {
  n <- length(eta)
  M <- matrix(tau, n, length(tau), byrow = TRUE) - eta
  if (!is.null(cs)) M <- M - cs
  M <- disc * M
  Fm <- cbind(0, Fcdf(M), 1)
  Fm[, -1L, drop = FALSE] - Fm[, -ncol(Fm), drop = FALSE]
}

#' `hurdle_cumulative()`'s `family_finalize()` slot: `thres(x = )`,
#' `thres(gr = )` and the threshold structure are resolved by the
#' ordinal families' own finalizer on the rows above the hurdle.
#'
#' A hurdle zero is not an ordinal category, so the counts, the
#' checks and the start values see the rows above it alone, each with
#' its own `thres(gr = )` code. The grouped density the finalizer then
#' builds is the family's own (`ord_glpdf_make`), which keeps the
#' hurdle: `thres_lpdf()` alone has none, and the refusal this
#' replaces existed because accepting `gr = ` would have fitted the
#' model without it.
#'
#' @noRd
hurdle_thres_finalizer <- function(lk) {
  inner <- thres_finalizer("cumulative", ordered = TRUE, link = lk)
  function(fam, y, aterms) {
    if (is.null(aterms[["thres"]]) && is.null(aterms[["thres_gr"]]) &&
          identical(fam[["threshold"]] %||% "flexible", "flexible")) {
      return(fam)
    }
    out <- inner(fam, y[y > 0], hurdle_above_aterms(aterms, y))
    # the ordinal finalizer's start values count the categories over
    # every row it is handed, and a hurdle zero is not one of them
    ep <- out[["extra_pars"]]
    out[["extra_pars"]] <- function(y, aterms) {
      ep(y[y > 0], hurdle_above_aterms(aterms, y))
    }
    out
  }
}

#' The `thres()` values of the rows above a hurdle: a per-row count or
#' group code is subset to the rows with `y > 0`, the group code
#' keeping the levels it carries as an attribute.
#'
#' @noRd
hurdle_above_aterms <- function(aterms, y) {
  pos <- y > 0
  for (nm in c("thres", "thres_gr")) {
    v <- aterms[[nm]]
    if (length(v) == length(y) && length(y) > 1L) {
      aterms[[nm]] <- structure(v[pos],
                                thres_levels = attr(v, "thres_levels"))
    }
  }
  aterms
}

#' An ordinal family's fit-end check: the ordinal finalizer's
#' unplaced-threshold check when `thres(x = )` asked for one, and an
#' intercept in `disc` that nothing identifies.
#'
#' `disc * (tau - eta)` is unchanged when `disc` is divided by a
#' constant and the thresholds and `mu`'s coefficients multiplied by it,
#' so the likelihood cannot place an intercept in `disc`: a fit of
#' `disc ~ 1 + z` finished silently with standard errors of 12 to 67.
#' brms accepts the same formula without a
#' word and identifies it by its default `normal(0, 1)` prior on the
#' intercept, which frmtmb fits too when
#' that prior is set, so this warns rather than refuses, and is silent
#' when a prior holds the intercept. A prior on the thresholds or on
#' `mu`'s coefficients pins the scale through that prior, and then it
#' says so rather than that no standard error is usable. The same
#' holds for every ordinal family, because each reads its distribution
#' function at `disc` times a difference of thresholds and `mu`.
#'
#' `k` names component `k` of an ordinal mixture, whose `disc<k>`,
#' `mu<k>` and threshold block are checked the same way.
#'
#' A `disc` body has no design to read an intercept from, so this is silent on
#' one. Its constant term, `d0` in `d0 + d1 * z`, has the same flat direction,
#' and the standard errors report that.
#'
#' @noRd
ord_fit_check <- function(fit, resp, k = NULL) {
  fam <- fit$spec$responses[[resp]]$family
  if (is.null(k) && length(fam[["thres"]][["unident"]])) {
    thres_fit_check(fit, resp)
  }
  sfx <- if (is.null(k)) "" else as.character(k)
  lp <- fit$frame[["linpreds"]][[linpred_key(resp, paste0("disc", sfx))]]
  if (is.null(lp) || !is.null(lp[["constant"]]) || is.null(lp[["X"]])) {
    return(invisible(NULL))
  }
  mx <- fam[["mix"]][["ord"]]
  if (!is.null(k) && isTRUE(mx$shared)) {
    # thresholds shared with a component whose disc is held fixed are on
    # that component's scale, which places this disc's intercept too
    held_by <- vapply(setdiff(seq_len(mx$K), k), function(j) {
      lpj <- fit$frame[["linpreds"]][[linpred_key(resp, paste0("disc", j))]]
      !is.null(lpj[["constant"]])
    }, NA)
    if (any(held_by)) return(invisible(NULL))
  }
  j <- which(colnames(lp[["X"]]) == "(Intercept)")
  # a design without an intercept column can still span one: the cell
  # means of `disc ~ 0 + h` add up to it, and then a common shift of
  # those coefficients is the same scale the likelihood cannot place
  if (!length(j)) {
    X <- as.matrix(lp[["X"]][, seq_len(lp[["n_param_cols"]] %||%
                                          ncol(lp[["X"]])), drop = FALSE])
    if (!ncol(X)) return(invisible(NULL))
    one <- rep(1, nrow(X))
    res <- qr.resid(qr(X), one)
    if (sqrt(sum(res^2)) > sqrt(.Machine$double.eps) * sqrt(nrow(X))) {
      return(invisible(NULL))
    }
    j <- seq_len(ncol(X))
    spans <- TRUE
  } else {
    spans <- FALSE
  }
  ent <- if (!is.null(fit$prior)) {
    resolve_prior_input(list(frame = fit$frame, spec = fit$spec),
                        fit$prior)$entries
  }
  held <- any(vapply(ent, function(e) {
    identical(e$comp, lp[["par"]]) && any(lp[["idx"]][j] %in% e$idx)
  }, NA))
  if (held) return(invisible(NULL))
  # a prior on the thresholds or on mu's coefficients pins the common
  # scale, and with it the intercept, if only through that prior: the
  # re-check's fit with a prior on class Intercept alone had standard
  # errors of at most 1.71
  lpm <- fit$frame[["linpreds"]][[linpred_key(resp, paste0("mu", sfx))]]
  tau_nm <- extra_tpl_name(fit$frame, resp,
                           if (is.null(k)) "tau_raw" else mx$tau_names[k])
  pinned <- any(vapply(ent, function(e) {
    identical(e$comp, tau_nm) ||
      (!is.null(lpm) && identical(e$comp, lpm[["par"]]) &&
         any(lpm[["idx"]] %in% e$idx))
  }, NA))
  dnm <- paste0("disc", sfx)
  om <- outer_par_map(fit)
  pars <- c(se_lp_pars(fit, lp = lp, cols = j), if (!pinned) {
    c(om$names[om$comp == tau_nm], se_lp_pars(fit, lp = lpm))
  })
  se_explain(fit, pars)
  # a record, not a plain warning: see zoi_beta_fit_check()
  cert_say(fam[["family"]], ": ", dnm, " has an intercept",
           if (spans) {
             paste0(" (its columns, ",
                    paste(colnames(lp[["X"]])[j], collapse = ", "),
                    ", add up to one)")
           },
           ", which the ",
           "likelihood cannot tell apart from the scale of the ",
           "thresholds, so ",
           if (pinned) {
             paste0("only the priors on the thresholds or on the ",
                    "coefficients of mu", sfx, " place it. ")
           } else {
             paste0("it, the thresholds and the coefficients of mu",
                    sfx, " have no usable standard error. ")
           },
           if (spans) {
             paste0("Leave out one of those columns, or hold them with ",
                    "a prior on class = \"b\", dpar = \"", dnm, "\"")
           } else {
             paste0("Write ", dnm, " ~ 0 + ..., or hold the intercept ",
                    "with a prior, as brms does with its default ",
                    "set_prior(\"normal(0, 1)\", class = \"Intercept\", ",
                    "dpar = \"", dnm, "\")")
           }, cert = "ord_disc_intercept", pars = pars)
  invisible(NULL)
}

#' Shared scaffolding for the sequential ordinal families: an
#' n x (K-1) matrix of `(tau_j - eta_i)` or `(eta_i - tau_j)`, and
#' data-only indicator matrices selecting the observed category
#' (branch-free).
#'
#' @noRd
ord_indicators <- function(y, K1) {
  n <- length(y)
  jj <- rep(seq_len(K1), each = n)
  yy <- rep(y, K1)
  list(
    sel = matrix(as.numeric(yy == jj), n, K1),   # j == y (y <= K-1)
    below = matrix(as.numeric(jj < yy), n, K1)   # j < y
  )
}

#' The n x (K-1) matrix of `tau_j - eta_i` the ordinal lpdfs work over.
#' It broadcasts by matrix multiplication because `rep()` would strip the
#' advector class.
#'
#' @noRd
ord_eta_mat <- function(eta, tau, n, K1) {
  # broadcast via matmul: rep() strips the advector class
  TM <- RTMB::matrix(1, n, 1) %*% RTMB::matrix(tau, 1, K1)
  TM - eta   # column-wise recycling: row i is tau_j - eta_i
}

#' Sequential (sratio/cratio) log-density with the response on the tape.
#' Column-at-a-time so nothing indexes an advector and nothing needs the
#' n x (K-1) matrices, which the data path builds for speed.
#'
#' `lg` is the family's log-space pair (`ord_log_cdf_pair()`, read the
#' family's way round): the plain `log(1 - F)` it replaced was `-Inf` at
#' |eta| = 40 on the logit and 20 on the probit.
#' Each term is a log hazard of stopping or
#' going on, finite for a finite log odds, so the 0 indicators of the
#' other rows meet finite numbers.
#'
#' @noRd
ord_seq_lpdf_ad <- function(y, eta, tau, K1, cs, lg, disc = 1) {
  sel <- ord_cat_sel(y, K1 + 1L)
  below <- ord_cat_below(sel, K1 + 1L)
  out <- 0
  for (j in seq_len(K1)) {
    Mj <- tau[j] - eta
    if (!is.null(cs)) Mj <- Mj - cs[, j]
    Mj <- disc * Mj
    out <- out + sel[[j]] * lg$lF(Mj) + below[[j]] * lg$l1mF(Mj)
  }
  out
}

#' Make the response validator the ordinal families share: the response
#' must be integers `1..K`, and at least two categories must be
#' observed.
#'
#' @noRd
ord_valid_y <- function(name) {
  force(name)
  # brms's sentence opens each refusal, so a message matched on in a
  # ported script reads the same
  function(y, aterms) {
    if (any(y < 1) || any(y != round(y))) {
      frm_stop("Family '", name, "' requires either positive integers or ",
               "ordered factors as responses: integer codes 1..K",
               call. = FALSE)
    }
    if (length(unique(y)) < 2) {
      frm_stop("Family '", name, "' needs at least 2 observed response ",
               "categories", call. = FALSE)
    }
  }
}

#' Starting values for the K-1 ordinal thresholds, from the observed
#' cumulative category frequencies. With `ordered = TRUE` they come back
#' in the (first threshold, log increments) parameterization. `K` is
#' larger than `max(y)` when `thres(x = )` names categories nobody chose.
#'
#' @noRd
ord_tau_init <- function(y, ordered = TRUE, link = "logit", K = max(y)) {
  p <- cumsum(tabulate(y, K) / length(y))[-K]
  p <- pmin(pmax(p, 0.01), 0.99)
  # the thresholds live on the link's own scale, so the observed
  # cumulative proportions are mapped through that link and not always
  # through qlogis: a probit threshold is about 0.6 of a logit one, and
  # starting a cloglog fit on logit thresholds starts it skewed
  tau0 <- get_link(link)$linkfun(p)
  if (!ordered) return(list(tau_raw = tau0))
  incr <- pmax(diff(tau0), 0.05)
  list(tau_raw = c(tau0[1], log(incr)))
}

# --- ordinal simulators ----------------------------------------------
# The lpdfs are taped, so they answer "how likely is this category"; a
# simulator needs the whole category distribution instead. These build
# it in plain doubles, one branch per family, matching each lpdf term
# for term.

#' The map from the internal threshold vector to the thresholds
#' themselves, as a family declares it in `post$ord_thresholds`.
#'
#' `cumulative()` estimates `(tau_1, log increments)` so that its
#' thresholds cannot cross, and the other three ordinal families
#' estimate the thresholds directly, as brms declares them. `variables()`
#' and `hypothesis()` report the THRESHOLDS, brms's `b_Intercept[k]`, so
#' they need the map; asking the family for it keeps an ordinal family
#' shipped by another package working, which a list of four names here
#' would not.
#'
#' @noRd
ord_threshold_map <- function(ordered) {
  function(raw) ord_tau_from_raw(raw, ordered)
}

#' The inverse of `ord_threshold_map()`, from the thresholds back to the
#' internal vector, as a family declares it in `post$ord_thresholds_raw`.
#'
#' frmtmb.sample stores a draw's thresholds under brms's names and on
#' brms's scale, `b_Intercept[k]`, and hands the internal vector back to
#' the model at every draw. A family that declares only the forward map
#' keeps its internal names in the draws, because a draws column must
#' not carry a name that its values do not have.
#'
#' @noRd
ord_threshold_raw_map <- function(ordered) {
  function(tau) ord_raw_from_tau(tau, ordered)
}

#' The inverse of `ord_tau_from_raw()`.
#'
#' @noRd
ord_raw_from_tau <- function(tau, ordered) {
  if (!ordered || length(tau) < 2L) return(tau)
  c(tau[1L], log(diff(tau)))
}

#' cumulative stores ordered thresholds as (tau_1, log increments);
#' sratio, cratio and acat store them raw. This returns the thresholds
#' themselves.
#'
#' @noRd
ord_tau_from_raw <- function(raw, ordered) {
  if (!ordered || length(raw) < 2L) return(raw)
  c(raw[1L], raw[1L] + cumsum(exp(raw[-1L])))
}

#' Resolve an ordinal family's `link` against the distribution
#' functions its thresholds can be read through.
#'
#' An ordinal `link` is not a link on a mean: it names the cumulative
#' distribution function applied to `tau_j - eta`, so only a link whose
#' INVERSE maps onto the unit interval can serve. The set is brms's own,
#' from `brms_mu_links`: brms allows softit for cumulative and refuses it
#' for the sequential pair, and that difference is kept rather than
#' tidied away, because the point of the roster is that a brms model
#' ports.
#'
#' @noRd
ord_link <- function(link, family, choices = brms_mu_links[[family]]) {
  if (!is.character(link) || length(link) != 1L || is.na(link) ||
      !link %in% choices) {
    head <- if (is.character(link) && length(link) == 1L && !is.na(link)) {
      paste0("'", link, "' is not a supported link for family '", family,
             "'. ")
    } else {
      paste0(family, "(link =) takes a single link name, not ",
             arg_desc(link), ". ")
    }
    frm_stop(head, "Supported links are: ", link_set_text(choices),
             ". An ordinal link names the distribution function the ",
             "thresholds are read through, so it has to map onto (0, 1). ",
             "See ?`frmtmb-links`", call. = FALSE)
  }
  get_link(link)
}

#' Check an ordinal constructor's `threshold` argument, brms's
#' `"flexible"`, `"equidistant"` or `"sum_to_zero"`, and return it. The
#' structure itself is built by `thres_finalizer()`, because every
#' structure but `"flexible"` needs the threshold count, which is a fact
#' of the response.
#'
#' @noRd
ord_threshold_arg <- function(threshold, family) {
  choices <- c("flexible", "equidistant", "sum_to_zero")
  if (!is.character(threshold) || length(threshold) != 1L ||
      is.na(threshold) || !threshold %in% choices) {
    frm_stop(family, "(threshold =) takes one of ",
             paste0("'", choices, "'", collapse = ", "), ", not ",
             arg_desc(threshold), call. = FALSE)
  }
  threshold
}

#' The CDF an ordinal family reads its thresholds through: the inverse
#' of its link. One function serves the taped density and the plain
#' numeric simulators alike, because every inverse link in the registry
#' is written over arithmetic that RTMB overloads and that base R
#' evaluates unchanged on doubles.
#'
#' @noRd
ord_cdf <- function(link) get_link(link)$linkinv

#' Resolve `acat()`'s link against brms's roster for the family: the
#' logit, which reads the categories in brms's log-linear form, and
#' every other unit-interval link, which reads them in brms's second
#' form (`acat_general_E()`).
#'
#' @noRd
acat_link <- function(link) {
  ord_link(link, "acat")
}

#' The unnormalized log category probabilities of brms's `acat` off the
#' logit, `brms:::inv_link_acat()`: category `k` of `K` is
#' `prod_{j < k} F(x_j) * prod_{j >= k} (1 - F(x_j))`, with
#' `x_j = disc * (eta + cs_j - tau_j)`. Dividing every category by the
#' common `prod_j (1 - F(x_j))` leaves `E_k = sum_{j < k} q(x_j)`, with
#' `q = log F - log(1 - F)` the link's log odds: brms's log-linear form
#' with `x_j` read through `q`, which is the same model exactly. The
#' common factor in log form is a sum of `log(1 - F)`, which is `-Inf`
#' once one of them is (cloglog's, -exp(eta), past eta = 709.8), and
#' every category was then `-Inf + Inf` = NaN where the top category's
#' log-probability is 0.
#'
#' `xs` is the list of the `K - 1` columns `x_j`, `live` (optional) the
#' list of data masks that switch a threshold position off for a row
#' whose own vector is shorter (grouped thresholds). It tapes and works
#' on plain doubles alike.
#'
#' @noRd
acat_general_E <- function(xs, lk, live = NULL) {
  q <- ord_q(lk)
  K1 <- length(xs)
  E <- vector("list", K1 + 1L)
  E[[1L]] <- 0 * xs[[1L]]
  for (k in 2:(K1 + 1L)) {
    qk <- q(xs[[k - 1L]])
    if (!is.null(live)) qk <- qk * live[[k - 1L]]
    E[[k]] <- E[[k - 1L]] + qk
  }
  E
}

#' `log P(Y = k)` of `acat()` off the logit, from the log-odds
#' `qs[[j]] = q(x_j)` of its thresholds (`acat_general_E()`): minus the
#' log of the sum over the categories `m` of `exp(E_m - E_k)`.
#'
#' Each difference `E_m - E_k` is the partial sum of the `q(x_j)`
#' between `k` and `m`, formed directly rather than as a difference of
#' two running sums, and the log-sum starts from the category's own
#' term, 0. So a log-odds past the double range (cloglog's is about
#' 1.8e308 there) makes another category's term `-Inf`, a weight of 0,
#' and never makes the sum `Inf - Inf`. `top` (optional) is each row's
#' own number of categories under grouped thresholds; a category above
#' it is left out of the sum.
#'
#' @noRd
acat_general_lp <- function(qs, k, top = NULL) {
  K1 <- length(qs)
  den <- 0 * qs[[1L]]
  d <- den
  if (k <= K1) {
    for (m in (k + 1L):(K1 + 1L)) {
      d <- d + qs[[m - 1L]]
      if (is.null(top)) {
        den <- RTMB::logspace_add(den, d)
      } else {
        on <- as.numeric(m <= top)
        den <- on * RTMB::logspace_add(den, d) + (1 - on) * den
      }
    }
  }
  d <- 0 * qs[[1L]]
  if (k >= 2L) {
    for (m in (k - 1L):1L) {
      d <- d - qs[[m]]
      den <- RTMB::logspace_add(den, d)
    }
  }
  -den
}

#' Record the distribution function an ordinal family reads its
#' thresholds through, so `summary()` can name the scale its
#' coefficients are on.
#'
#' It cannot go in `links`. That slot is what the objective applies to
#' a linear predictor, and an ordinal `mu` genuinely has an identity
#' link: the CDF is applied to `tau_j - eta`, never to `eta` alone.
#'
#' @noRd
ord_tag_link <- function(fam, lk) {
  fam[["ord_link"]] <- lk
  fam
}

#' n x K matrix of category probabilities, one branch per ordinal
#' family, in plain doubles.
#'
#' @noRd
ord_cat_probs <- function(family, eta, tau, cs, link, disc = 1) {
  n <- length(eta)
  K1 <- length(tau)
  K <- K1 + 1L
  if (identical(family, "acat") &&
        !identical(if (is.list(link)) link$name else link, "logit")) {
    xs <- lapply(seq_len(K1), function(j) {
      v <- eta - tau[j]
      if (!is.null(cs)) v <- v + cs[, j]
      disc * v
    })
    E <- do.call(cbind, acat_general_E(xs, get_link(link)))
    ex <- exp(E - apply(E, 1L, max))
    return(ex / rowSums(ex))
  }
  if (identical(family, "acat")) {
    # P(y=r) proportional to exp((r-1) eta - cumsum(tau)[r]); the row
    # maximum comes out before exp() so a wide eta cannot overflow
    ct0 <- c(0, cumsum(tau))
    E <- outer(eta, seq_len(K) - 1) - matrix(ct0, n, K, byrow = TRUE)
    if (!is.null(cs)) {
      acc <- rep(0, n)
      for (r in seq.int(2L, K)) {
        acc <- acc + cs[, r - 1L]
        E[, r] <- E[, r] + acc
      }
    }
    # brms reads acat at disc * (eta - tau_j), so disc scales the
    # whole exponent of every category
    E <- disc * E
    ex <- exp(E - apply(E, 1L, max))
    return(ex / rowSums(ex))
  }
  Fcdf <- ord_cdf(link)
  M <- matrix(tau, n, K1, byrow = TRUE) - eta   # tau_j - eta_i
  if (!is.null(cs)) M <- M - cs
  M <- disc * M
  if (identical(family, "cumulative")) {
    # P(y=k) = F(tau_k - eta) - F(tau_{k-1} - eta), with the two
    # boundary values pinned at 0 and 1: a column-wise difference of the
    # K+1 cumulative probabilities
    Fm <- cbind(0, Fcdf(M), 1)
    return(Fm[, -1L, drop = FALSE] - Fm[, -ncol(Fm), drop = FALSE])
  }
  # sequential families: h_j is the chance of stopping at category j
  # given survival past j-1, on each family's own scale
  h <- if (identical(family, "sratio")) Fcdf(M) else 1 - Fcdf(-M)
  P <- matrix(0, n, K)
  surv <- rep(1, n)
  for (j in seq_len(K1)) {
    P[, j] <- surv * h[, j]
    surv <- surv * (1 - h[, j])
  }
  P[, K] <- surv
  P
}

#' Make the simulator for an ordinal family. It draws one category per
#' row by inverse-CDF sampling of the full category distribution, which
#' the taped log-density does not give. `tmap` maps the internal
#' threshold vector to the thresholds, in plain doubles.
#'
#' @noRd
ord_sim <- function(family, link, tmap) {
  force(tmap)
  function(dpars, aterms, n, extra) {
    tau <- tmap(extra$tau_raw)
    P <- ord_cat_probs(family, rep(dpars[["mu"]], length.out = n), tau,
                       dpars[[".cs"]], link,
                       rep(dpars[["disc"]] %||% 1, length.out = n))
    K <- ncol(P)
    # inverse-CDF sampling, one uniform per row
    cp <- t(apply(P, 1L, cumsum))
    if (n == 1L) cp <- matrix(cp, 1L, K)
    out <- pmin(1L + rowSums(cp < stats::runif(n)), K)
    # a cumulative() row whose cs() offsets cross two thresholds has a
    # negative probability, which is no distribution to draw from; its
    # density is NaN, so its draw is NA, as hurdle_cum_draw() says. Only
    # under cs(): without offsets the thresholds are ordered, and pnorm()
    # is not monotone to the last ulp near +-0.6745, so two thresholds a
    # few ulp apart there give -1e-16, which 0.67.0 drew through
    if (!is.null(dpars[[".cs"]])) {
      out[rowSums(!(P >= 0)) > 0] <- NA_integer_
    }
    out
  }
}

#' The log hazard pair an ordinal family's densities read: the link's
#' own `ord_lF` and `ord_l1mF` where it has them (cauchit, each tail
#' through atan2()), otherwise from its log odds `ord_q()`.
#'
#' `logit_eta` turns the link's own CDF into a logistic one: if `q` is
#' the log odds of `F(x)` then `F(x)` is `plogis(q(x))` exactly, so
#' `log F` and `log(1 - F)` both come out of `logspace_add()` and
#' neither saturates. For the logit `q` is the identity and this
#' reduces to the pair the sequential families already used.
#'
#' @noRd
ord_log_cdf_pair <- function(lk) {
  if (!is.null(lk[["ord_lF"]])) {
    return(list(lF = lk[["ord_lF"]], l1mF = lk[["ord_l1mF"]]))
  }
  q <- ord_q(lk)
  list(lF = function(x) log_inv_logit(q(x)),
       l1mF = function(x) log1m_inv_logit(q(x)))
}

#' The sequential families' log-density from log-space hazards. `lstop`
#' gives `log P(stop at j)` and `lgo` gives `log P(continue past j)`,
#' both as functions of the `tau_j - eta` matrix column; sratio and
#' cratio differ only in which way round they are. One column at a time
#' rather than one matrix operation, because `logspace_add()` works on
#' the flat vector and would drop the dimensions the indicator matrices
#' need.
#'
#' Each term is formed on the rows that read it and on no others. A
#' term masked by a 0 is still evaluated, and where it is not finite
#' the mask's `0 * -Inf` makes the row NaN on doubles: a log probability
#' of continuing that is not a double (cloglog's, -exp(eta), past
#' eta = 709.8) made sratio("cloglog") at y = 1 and eta = -1000 NaN
#' where its log probability is 0. Each row
#' adds the same terms in the same order as the masked sum, so a finite
#' value is the same to the bit.
#'
#' @noRd
ord_log_hazard_sum <- function(M, ind, K1, lstop, lgo) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- 0 * M[, 1L]
  for (j in seq_len(K1)) {
    s <- which(ind$sel[, j] == 1)
    if (length(s)) out[s] <- out[s] + lstop(M[s, j])
    b <- which(ind$below[, j] == 1)
    if (length(b)) out[b] <- out[b] + lgo(M[b, j])
  }
  out
}

#' Stopping ratio (brms sratio): `P(y=k) = F(tau_k - eta) *
#' prod_{j<k} (1 - F(tau_j - eta))`; unordered thresholds, like cratio.
#' Every distribution function is read at `disc` times its argument.
#'
#' Each category probability is a product of hazards, so it is positive
#' whatever order the thresholds take, and brms 2.23.0 declares sratio's
#' thresholds as a plain `vector` (`brms:::has_ordered_thres()` is FALSE
#' here). Holding them ordered put the estimate on the ordering boundary
#' wherever the unconstrained optimum has crossing thresholds, away from
#' brms's mode.
#'
#' @noRd
fam_sratio <- function(link = "logit", link_disc = "log",
                       threshold = "flexible") {
  fam_sequential("sratio", link, link_disc, threshold)
}

#' Continuation ratio (brms cratio): `P(y=k) = (1 - F(eta - tau_k)) *
#' prod_{j<k} F(eta - tau_j)`; unordered thresholds. Every distribution
#' function is read at `disc` times its argument.
#'
#' @noRd
fam_cratio <- function(link = "logit", link_disc = "log",
                       threshold = "flexible") {
  fam_sequential("cratio", link, link_disc, threshold)
}

#' The sequential pair, which differ only in which way round the
#' distribution function is read: sratio stops at `F(M)` and cratio at
#' `1 - F(-M)`, with `M = disc * (tau_j - eta - cs_j)`.
#'
#' @noRd
fam_sequential <- function(name, link, link_disc, threshold) {
  stopping <- identical(name, "sratio")
  threshold <- ord_threshold_arg(threshold, name)
  lk <- ord_link(link, name)
  lk_disc <- dpar_link(link_disc, "disc", name, dpar_links_positive)
  lgm <- ord_log_cdf_pair(lk)
  # sratio's h_j = F(M) is read at M itself. cratio reads its CDF at -M,
  # and the pair has to be read there too. The logit-only version relied
  # on 1 - F(-x) = F(x) to stay at M instead, which is true of the
  # logistic, the normal, the Cauchy and the cubic of probit_approx, and
  # false of the cloglog. Composing with the negation costs nothing and
  # holds for an asymmetric CDF.
  lg <- if (stopping) lgm else {
    list(lF = function(x) lgm$l1mF(-x), l1mF = function(x) lgm$lF(-x))
  }
  make_lpdf <- function(tmap) {
    force(tmap)
    function(y, dpars, aterms, extra) {
      tau <- tmap(extra$tau_raw)
      K1 <- length(tau)
      n <- length(y)
      disc <- dpars[["disc"]] %||% 1
      ov <- osa_unwrap(y)
      if (!is.null(ov)) {
        return(ord_seq_lpdf_ad(ov$y, dpars[["mu"]], tau, K1,
                               dpars[[".cs"]], lg, disc = disc) * ov$keep)
      }
      M <- ord_eta_mat(dpars[["mu"]], tau, n, K1)   # tau_j - eta
      if (!is.null(dpars[[".cs"]])) M <- M - dpars[[".cs"]]
      # column-wise recycling: row i is scaled by disc_i
      M <- M * disc
      ind <- ord_indicators(y, K1)
      # log F and log(1 - F) straight out of logspace_add: the naive pair
      # is -Inf on whichever side the CDF saturated, which for sratio is
      # the negative eta tail and for cratio its mirror
      ord_log_hazard_sum(M, ind, K1, lg$lF, lg$l1mF)
    }
  }
  make_sim <- function(tmap) ord_sim(name, link = lk, tmap = tmap)
  fam <- frmtmb_family(
    name,
    accepts_aterms = c("weights", "thres"),
    family_finalize = thres_finalizer(name, ordered = FALSE, link = lk),
    dpars = c("mu", "disc"),
    links = list(mu = "identity", disc = lk_disc),
    lpdf = make_lpdf(identity),
    valid_y = ord_valid_y(name),
    type = "ordinal",
    extra_pars = function(y, aterms) {
      ord_tau_init(y, ordered = FALSE, link = lk)
    },
    sim = make_sim(identity),
    post = list(ord_thresholds = ord_threshold_map(FALSE),
                ord_thresholds_raw = ord_threshold_raw_map(FALSE),
                fit_check = ord_fit_check),
    drop_intercept = TRUE
  )
  ord_family_tail(fam, lk, threshold, make_lpdf, make_sim)
}

#' Adjacent category (brms acat): under the logit link `P(y=k)`
#' proportional to `exp(disc * sum_{j<k} (eta - tau_j))`; under any other
#' link brms's second form (`acat_general_E()`). Unordered thresholds.
#'
#' @noRd
fam_acat <- function(link = "logit", link_disc = "log",
                     threshold = "flexible") {
  threshold <- ord_threshold_arg(threshold, "acat")
  lk <- acat_link(link)
  lk_disc <- dpar_link(link_disc, "disc", "acat", dpar_links_positive)
  make_lpdf <- function(tmap) {
    force(tmap)
    if (!identical(lk$name, "logit")) return(acat_general_lpdf(tmap, lk))
    function(y, dpars, aterms, extra) {
      tau <- tmap(extra$tau_raw)
      K <- length(tau) + 1L
      n <- length(y)
      eta <- dpars[["mu"]]
      disc <- dpars[["disc"]] %||% 1
      "c" <- RTMB::ADoverload("c")
      ct0 <- c(0, cumsum(tau))                 # length K
      ov <- osa_unwrap(y)
      if (!is.null(ov)) {
        sel <- ord_cat_sel(ov$y, K)
        acc <- 0 * eta
        num <- 0
        den <- NULL
        for (r in seq_len(K)) {
          Er <- (r - 1) * eta - ct0[r]
          if (!is.null(dpars[[".cs"]]) && r >= 2L) {
            acc <- acc + dpars[[".cs"]][, r - 1L]
            Er <- Er + acc
          }
          Er <- disc * Er
          num <- num + sel[[r]] * Er
          # logsumexp fold: the top category's exponent is (K-1) * eta,
          # so a plain sum of exp() overflows at eta = 709 / (K - 1)
          den <- if (is.null(den)) Er else RTMB::logspace_add(den, Er)
        }
        return((num - den) * ov$keep)
      }
      # E[i, r] = (r-1) * eta_i - cumsum tau, r = 1..K; broadcast by
      # matmul (rep() strips the advector class)
      Rm <- matrix(rep(seq_len(K) - 1L, each = n), n, K)
      E <- Rm * eta -
        RTMB::matrix(1, n, 1) %*% RTMB::matrix(ct0, 1, K)
      if (!is.null(dpars[[".cs"]])) {
        "[<-" <- RTMB::ADoverload("[<-")
        CS <- dpars[[".cs"]]
        acc <- 0 * eta
        for (r in seq.int(2L, K)) {
          acc <- acc + CS[, r - 1L]
          E[, r] <- E[, r] + acc
        }
      }
      # brms: cumulative_sum(disc * (mu - thres)), so disc scales every
      # category's exponent; column-wise recycling scales row i by disc_i
      E <- E * disc
      jj <- rep(seq_len(K), each = n)
      S <- matrix(as.numeric(rep(y, K) == jj), n, K)
      ones <- rep(1, K)   # rowSums strips the advector class
      den <- E[, 1L]
      for (r in seq_len(K)[-1L]) den <- RTMB::logspace_add(den, E[, r])
      as.vector((E * S) %*% ones) - den
    }
  }
  make_sim <- function(tmap) ord_sim("acat", link = lk, tmap = tmap)
  fam <- frmtmb_family(
    "acat",
    accepts_aterms = c("weights", "thres"),
    family_finalize = thres_finalizer("acat", ordered = FALSE, link = lk),
    dpars = c("mu", "disc"),
    links = list(mu = "identity", disc = lk_disc),
    lpdf = make_lpdf(identity),
    valid_y = ord_valid_y("acat"),
    type = "ordinal",
    extra_pars = function(y, aterms) ord_tau_init(y, ordered = FALSE),
    sim = make_sim(identity),
    post = list(ord_thresholds = ord_threshold_map(FALSE),
                ord_thresholds_raw = ord_threshold_raw_map(FALSE),
                fit_check = ord_fit_check),
    drop_intercept = TRUE
  )
  ord_family_tail(fam, lk, threshold, make_lpdf, make_sim)
}

#' The log-density of `acat()` off the logit. With the link's log-odds
#' form, which every acat link has, each category is
#' `acat_general_lp()`: on its own rows on the data path, and picked by
#' indicators on the one-step path. Without it, from
#' `acat_general_E()`, the category picked by indicators rather than by
#' indexing, and the normalizer a log-space fold over the categories.
#'
#' @noRd
acat_general_lpdf <- function(tmap, lk) {
  force(tmap)
  q <- ord_q(lk)
  function(y, dpars, aterms, extra) {
    tau <- tmap(extra$tau_raw)
    K1 <- length(tau)
    eta <- dpars[["mu"]]
    disc <- dpars[["disc"]] %||% 1
    cs <- dpars[[".cs"]]
    xs <- lapply(seq_len(K1), function(j) {
      v <- eta - tau[j]
      if (!is.null(cs)) v <- v + cs[, j]
      disc * v
    })
    ov <- osa_unwrap(y)
    n <- length(if (is.null(ov)) y else ov$y)
    qs <- lapply(xs, function(x) q(x + numeric(n)))
    if (!is.null(ov)) {
      sel <- ord_cat_sel(ov$y, K1 + 1L)
      out <- 0
      for (k in seq_len(K1 + 1L)) {
        out <- out + sel[[k]] * acat_general_lp(qs, k)
      }
      return(out * ov$keep)
    }
    "[<-" <- RTMB::ADoverload("[<-")
    out <- 0 * qs[[1L]]
    for (k in seq_len(K1 + 1L)) {
      rows <- which(y == k)
      if (!length(rows)) next
      out[rows] <- acat_general_lp(lapply(qs, function(v) v[rows]), k)
    }
    out
  }
}

#' Where a mixture component's mean starts. A component whose mean
#' lives on (0, 1) takes its start from the proportion y / trials, not
#' from y: the quantile of a count lies outside the logit's range, so
#' every component fell back to the link origin and
#' mixture(beta_binomial, beta_binomial) sat at two identical
#' components with no warning (the Bayesian Cognitive Modeling port
#' found it on the malingering data, logLik -64.26 against -58.71 from
#' a separated start). The quantile is clamped the way the component
#' families clamp their own start, because eight of twenty-two
#' respondents scoring 45 of 45 put the two-thirds quantile at exactly
#' 1, where the logit is infinite.
#'
#' @noRd
mixture_mu_bounded <- function(comp) {
  lk <- comp$links[["mu"]]
  nm <- if (is.list(lk)) lk[["name"]] else lk
  isTRUE(nm %in% c("logit", "probit", "probit_approx", "cauchit",
                   "cloglog", "softit"))
}

#' Refuse the component sets brms refuses, in brms's order and words.
#'
#' A mixture density is a weighted sum of component densities, and that
#' sum is a density only when every component is one with respect to the
#' same measure. A real-support density and an integer-support mass
#' function are not, so `mixture(lognormal, exgaussian, poisson())`
#' returned a family whose likelihood added a probability to a density.
#' A continuous hurdle and a
#' zero-inflated beta each put an atom at zero beside a density, which is
#' the same defect inside one component, and a categorical or
#' multinomial response is not a number the other components could
#' share. The barred families are `brms_no_mixture`, generated from
#' `brms:::no_mixture()` rather than listed here by hand.
#'
#' The type of a frmtmb family is its support: `continuous` is brms's
#' `real`, and `discrete`, `ordinal` and `categorical` are all `int`.
#'
#' @noRd
mixture_check_components <- function(comps) {
  types <- vapply(comps, function(cp) cp[["type"]] %||% "continuous", "")
  fams <- vapply(comps, function(cp) cp[["family"]], "")
  listed <- paste0(fams, " (", types, ")", collapse = ", ")
  if (any(types == "continuous") && any(types != "continuous")) {
    frm_stop("Cannot mix families with real and integer support. The ",
             "components are ", listed, ", and a weighted sum of a density ",
             "and a probability mass is not a likelihood", call. = FALSE)
  }
  ord <- types == "ordinal"
  if (any(ord) && !all(ord)) {
    frm_stop("Cannot mix ordinal and non-ordinal families. The components ",
             "are ", listed, call. = FALSE)
  }
  barred <- types == "categorical" | fams %in% brms_no_mixture
  if (any(barred)) {
    frm_stop("Some of the families are not allowed in mixture models: ",
             paste(unique(fams[barred]), collapse = ", "), ". A categorical, ",
             "multinomial or simplex response is not a value the other ",
             "components can share, and a continuous hurdle or a ",
             "zero-inflated or zero-one-inflated beta puts a probability ",
             "mass at zero ",
             "(or one) beside a density",
             call. = FALSE)
  }
  invisible(NULL)
}

mixture_mu_start <- function(y, aterms, p, bounded) {
  if (!bounded) return(stats::quantile(y, p, names = FALSE))
  size <- aterms[["trials"]] %||% 1
  q <- stats::quantile(y / size, p, names = FALSE)
  min(max(q, 0.02), 0.98)
}

#' Finite mixture families
#'
#' `mixture(fam1, fam2, ...)` builds a K-component mixture: each
#' component keeps its own distributional parameters, suffixed by the
#' component index (`mu1`, `sigma1`, `mu2`, ...), and the mixing
#' proportions come from `theta1 ... theta{K-1}` (multinomial logit
#' against the last component, each with its own linear predictor, so
#' mixing weights may depend on covariates). The main model formula
#' applies to every component mean; override per component with
#' `bf(y ~ x, mu2 ~ 1)`.
#'
#' A formula for a mixing weight follows brms's rule. Write one for all
#' of `theta1 ... thetaK` but one, and the one left out is the reference
#' component, whose linear predictor is 0: `bf(y ~ 1, theta2 ~ x)` on
#' two components makes component 1 the reference, so `theta2`'s
#' coefficients are the log odds of component 2 against component 1.
#' A formula for fewer of them is refused, as brms refuses it.
#'
#' A mixing weight's RESPONSE scale is the softmax over the component
#' predictors, so `frm_linpred(type = "response", dpar = "theta1")` is a
#' probability while `type = "link"` stays the predictor the density
#' works on. Under `se.fit = TRUE` that probability's standard error is
#' the delta method through every theta predictor, `d p_k / d theta_j =
#' p_k (delta_kj - p_j)`, with their joint covariance.
#'
#' The likelihood is a parameter-branch-free logsumexp, so Laplace
#' machinery is untouched; the usual finite-mixture ML caveats apply
#' instead: the likelihood is invariant to component relabeling, so the
#' component means are initialized on spread-out response quantiles,
#' and multimodality is real (compare starts, or order the intercepts
#' with bounds: `set_prior("", class = "Intercept", dpar = ..., lb = )`
#' per component).
#'
#' @section Ordinal components:
#' The components can be ordinal, as in brms: [cumulative()],
#' [sratio()], [cratio()] and [acat()] in any combination, each with its
#' own link and threshold structure, or [hurdle_cumulative()] for every
#' component. Component `k` has the latent predictor `mu<k>` and the
#' discrimination `disc<k>` (held at 1 unless its formula models it;
#' `hu<k>` too for the hurdle family). The category probabilities of
#' the mixture are the `theta`-weighted sum of the components'
#' category probabilities, and `fitted()`, `predict()` and `simulate()`
#' use that sum.
#'
#' `order` sets the thresholds, as in brms. `"none"`, the default,
#' gives each component its own thresholds, reported as
#' `b_mu1_Intercept[k]`, `b_mu2_Intercept[k]`, and addressed by
#' `set_prior(class = "Intercept", dpar = "mu1")`. `"mu"` (or `TRUE`)
#' gives all components one threshold vector, brms's
#' `fixed_Intercept`: it is ordered if one component is
#' `cumulative()` or `hurdle_cumulative()`, a sum-to-zero component
#' centers it, and `set_prior(class = "Intercept")` with no `dpar`
#' addresses it. `"mu"` cannot be combined with
#' `threshold = "equidistant"`, as in brms. `thres(x = )`,
#' `thres(gr = )` and `cs()` work as for one ordinal family, per
#' component; a `cumulative()` or `hurdle_cumulative()` component with
#' `cs()` warns once, as brms warns.
#'
#' The likelihood does not change when two components change places, so
#' the labels follow the start values. A component has no `mu`
#' intercept to start apart, so component `k` starts with its
#' thresholds shifted by `-F^-1(k / (K + 1))` on its link's scale, which
#' gives component 1 the lowest latent location; under `order = "mu"`
#' the slopes of `mu<k>` start apart instead. `groups = ` is not
#' available with ordinal components. Three designs have a flat
#' direction in the likelihood, and the fit warns about each while the
#' parameters no prior holds outnumber what the data identify (a
#' threshold prior holds none of the hurdle's `hu<k>` or mixing
#' weights): hurdle components whose
#' `hu<k>` and mixing weights have no predictors; a mixture with no
#' predictor in any distributional parameter, where every row has one
#' category distribution; and `order = "mu"` with no
#' predictor in any `mu<k>`, when the components are the same family
#' with the same link and the same held `disc`, so that they are one
#' distribution.
#'
#' Maximum likelihood for an ordinal mixture often has its supremum at
#' a degenerate boundary, where a component turns into a step function
#' of its predictors: its slopes and threshold distances run off, and
#' their standard errors mean nothing. In 160 fits of a two-component
#' mixture to simulated data with two well-separated classes (300 or
#' 500 rows), 22 ended there, and in 16 of the 22 the degenerate point
#' had a higher log-likelihood than the best non-degenerate optimum
#' found from other starts, so the best start by the likelihood alone
#' does not move such a fit off it. `frmtmb_control(starts = 10)` fits
#' from 10 jittered starts as well and keeps the best converged point
#' without a step function; no fit runs them by default. A mixture whose
#' components are of different families (`mixture(cumulative(),
#' sratio())`) is also refitted once with the components' parameters
#' swapped between the families, and keeps that fit when it is higher
#' and passes the degenerate test (message class `frmtmb_cert_moved`);
#' see `starts` in [frmtmb_control()]. The fit warns when a component ends
#' at such a point: when doubling all its latent distances (or, with
#' `cs()`, one threshold's)
#' costs the log-likelihood less than 0.1, or when no row lies within a
#' latent distance of 50 of one of its thresholds. Strong predictors
#' alone do not set it off: none of 167 sound fits with slopes up to 15
#' warned, under the logit, probit, cloglog and cauchit. Compare
#' more starts (`frmtmb_control(starts = )`), the more so with three or
#' more components, and hold the components with priors on `class =
#' "Intercept"` and `class = "b"` with `dpar = "mu<k>"`, as a brms fit
#' does; or use fewer components. An ordinal mixture holds each
#' interior category's probability above 0 (at about 1e-60 times the
#' latent density at its thresholds), so that a component which stops
#' using a category does not stop the optimizer with an undefined
#' gradient, or a fit with random effects with an undefined Laplace
#' gradient. This floor binds only where two thresholds of a component
#' are the same double, and the fit warns when it ends there.
#'
#' With `groups = ~g` the mixture moves to the group level (latent
#' classes): every observation of a group shares one class draw, and
#' the marginal likelihood sums the class assignment per group.
#' Continuous random effects, smooths, and gp() terms are allowed in
#' the component formulas - the class sum happens conditional on the
#' latent effects, so one Laplace approximation integrates them
#' (growth-mixture models). Random effects written in a component
#' formula are class-specific by construction; the Laplace
#' approximation of the class-mixture integrand is not exact even for
#' gaussian responses (a fraction of a log-likelihood unit in typical
#' well-separated problems). `quadrature = TRUE` makes the integral
#' numerically exact when the per-group integrand is univariate (one
#' scalar random intercept, in one class); with class-specific
#' intercepts in several classes the coordinates couple and quadrature
#' remains approximate - use `frmtmb.sample::check_laplace()` to judge.
#' Mixing-weight predictors are evaluated at each group's first row
#' (use group-constant covariates). [mixture_probs()] returns the
#' posterior class probabilities per group (or per observation for
#' ordinary mixtures), conditional on the random-effect modes.
#'
#' A mixture of multivariate normal components over a matrix response,
#' with one class per row (model-based clustering in the manner of
#' mclust), is `mixture_mvn()` in the extension package frmtmb.latent:
#' run `library(frmtmb.latent)` first.
#'
#' @section Mixing weights without a reference component:
#' By default, a formula for the mixing weights is written for all of
#' `theta1` ... `thetaK` except one. The component without a formula is
#' the reference: its linear predictor is 0. With `refcat = NA`, as in
#' brms 2.24.0, you write a formula for every `theta<k>`, and no
#' component is the reference. The weight of component `k` is then
#' `exp(theta<k>) / sum(exp(theta<j>))`.
#'
#' This model has a flat direction. If you add the same value to every
#' `theta<k>`, the weights do not change, and the likelihood does not
#' change. Thus the data do not identify the coefficients that all
#' `theta<k>` formulas share: with `theta1 ~ x` and `theta2 ~ x`, the
#' two intercepts can move up together, and so can the two slopes of
#' `x`. The fit stops at one point on this flat direction. The
#' standard-error check names the flat parameters and gives a warning.
#' The log-likelihood, the mixing weights and the fitted values are
#' identified, so you can use them. The theta coefficients are not
#' identified, so do not interpret them. Their standard errors are
#' `NaN`. A predicted weight (`fitted(dpar = "theta<k>")`) has a
#' standard error, the same as in the fit with a reference component,
#' because it does not move along the flat direction. `predict()` takes
#' its draws at the estimates and gives a warning, because it draws all
#' the parameters. brms recommends informative priors on the theta
#' parameters for this model. A prior with a density on the shared
#' coefficients of
#' one or more `theta<k>` (`frm(prior = )`) removes the flat direction
#' from the fit. `frm_sample()` (frmtmb.sample) on a `refcat = NA` fit
#' samples an improper posterior unless each coefficient that the theta
#' formulas share has a proper prior in one or more `theta<k>`: brms's
#' default priors, which it uses, are proper on the theta intercepts but
#' flat on the slopes. `logLik()` counts
#' every theta coefficient in its
#' degrees of freedom, so `AIC()` and `BIC()` are larger than for the
#' same model with a reference component. If no theta has a formula,
#' `refcat = NA` has no effect, as in brms.
#'
#' @param ... Two or more component families.
#' @param groups Optional one-sided formula naming the latent-class
#'   grouping factor.
#' @param order brms's argument. `NULL`, `"none"` or `FALSE` leaves the
#'   components unordered, which is what a fit here does. `"mu"` or
#'   `TRUE`, brms's ordering of the `mu` intercepts, is refused, and any
#'   other value is refused as invalid, in brms's words. With ordinal
#'   components, `"mu"` or `TRUE` gives the components one shared
#'   threshold vector, as in brms (see "Ordinal components").
#' @param refcat brms's argument. `NULL` (the default) makes one
#'   component the reference for the mixing weights. `NA` uses no
#'   reference component, and every `theta<k>` then needs a formula (see
#'   "Mixing weights without a reference component"). Any other value is
#'   refused, in brms's words.
#' @return A `frmtmb_family`.
#' @examples
#' # two well-separated gaussian components
#' set.seed(3)
#' dd <- data.frame(y = c(rnorm(80, 0, 1), rnorm(80, 5, 1)),
#'                  x = rnorm(160))
#' fit <- frm(bf(y ~ 1) + mixture(gaussian(), gaussian()), data = dd)
#' # one mu and sigma per component, plus the mixing weight theta1
#' fixef(fit)
#' # posterior class probability per observation
#' head(mixture_probs(fit))
#'
#' # the mixing weight can take its own predictor
#' frm(bf(y ~ 1, theta1 ~ x) + mixture(gaussian(), gaussian()), data = dd)
#'
#' # ordinal components, each with its own thresholds
#' set.seed(5)
#' do <- data.frame(x = rnorm(300))
#' cls <- rbinom(300, 1, 0.4)
#' lat <- ifelse(cls == 1, 1.5 * do$x + 1, -do$x - 1) + rlogis(300)
#' do$y <- findInterval(lat, c(-1.5, 0, 1.5)) + 1
#' fo <- frm(bf(y ~ x), family = mixture(cumulative(), cumulative()),
#'           data = do)
#' fixef(fo)
#' head(fitted(fo)[, "Estimate", ])
#'
#' \donttest{
#' # latent classes: every observation of a group shares one class
#' set.seed(4)
#' n_g <- 40
#' cls <- rep(c(1, 2), each = n_g / 2)
#' dg <- data.frame(g = factor(rep(seq_len(n_g), each = 5)))
#' dg$y <- rnorm(nrow(dg), c(0, 4)[cls[as.integer(dg$g)]], 1)
#' fg <- frm(bf(y ~ 1) + mixture(gaussian(), gaussian(), groups = ~g),
#'           data = dg)
#' head(mixture_probs(fg))   # one row per group, not per observation
#' }
#' @export
mixture <- function(..., groups = NULL, order = NULL, refcat = NULL) {
  named <- ...names()
  named <- named[!is.na(named) & nzchar(named)]
  if (length(named)) {
    # a name in the dots is an argument meant for mixture() itself, and
    # read as a component it came back as "not a supported family"
    frm_stop("mixture() has no argument ", paste0("`", named, "`",
                                                    collapse = ", "),
             ". It takes the component families, unnamed, `groups`, ",
             "`order` and `refcat`. brms's `nmix` is not supported: ",
             "repeat a component to use it twice", call. = FALSE)
  }
  # brms's rule and words: a mixture has no named reference to choose
  if (!is.null(refcat) && !(length(refcat) == 1L && is.na(refcat))) {
    frm_stop("For mixture models, 'refcat' can only be NULL or NA.",
             call. = FALSE)
  }
  refcat_na <- !is.null(refcat)
  comps <- lapply(list(...), as_frmtmb_family)
  K <- length(comps)
  if (K < 2L) {
    frm_stop("Expecting at least 2 mixture components. mixture() needs two ",
             "or more component families", call. = FALSE)
  }
  mixture_check_components(comps)
  ordinal <- all(vapply(comps, function(cp) {
    identical(cp[["type"]], "ordinal")
  }, NA))
  order <- mixture_check_order(order, ordinal)
  if (ordinal) return(mixture_ordinal(comps, groups, order, refcat_na))
  for (cp in comps) {
    if (!is.null(cp$extra_pars) || isTRUE(cp$drop_intercept)) {
      frm_stop("mixture() does not support component family '", cp$family,
               "'", call. = FALSE)
    }
    if (!"mu" %in% cp$dpars) {
      frm_stop("mixture() components need a 'mu' parameter", call. = FALSE)
    }
  }
  mixture_build(comps, groups, ref = K, refcat_na = refcat_na)
}

#' brms's `mixture(order = )`, validated as brms validates it, and
#' returned as `"none"` or `"mu"`.
#'
#' brms orders the components by their `mu` intercepts under
#' `order = "mu"` (or `TRUE`), which identifies them for a sampler, and
#' leaves them alone under `"none"` (or `FALSE`). A fit here never
#' constrains them, so `"none"` is what it does and is accepted. `"mu"`
#' is refused rather than ignored: the caller asked for an ordering the
#' fit would not deliver. Any other value is refused in brms's words.
#'
#' Ordinal components are the exception, as in brms. Their `mu` has no
#' intercept to order, and brms reads `order = "mu"` there as one
#' threshold vector that every component shares (`fix_intercepts()`),
#' which a fit can deliver. brms's default for them is `"none"`.
#'
#' @noRd
mixture_check_order <- function(order, ordinal = FALSE) {
  if (is.null(order)) return("none")
  if (length(order) != 1L) {
    frm_stop("Argument 'order' must be of length 1.", call. = FALSE)
  }
  if (is.character(order)) {
    if (!order %in% c("none", "mu")) {
      frm_stop("Argument 'order' is invalid. Valid options are: none, mu",
               call. = FALSE)
    }
  } else if (!is.logical(order) || is.na(order)) {
    frm_stop("Argument 'order' is invalid. Valid options are: none, mu, ",
             "or TRUE and FALSE for them", call. = FALSE)
  } else {
    order <- if (order) "mu" else "none"
  }
  if (identical(order, "mu") && !ordinal) {
    frm_stop("mixture(order = \"mu\") is not supported: this package does ",
             "not constrain the order of the components' mu intercepts. ",
             "The likelihood is the same under any labeling, so a fit ",
             "needs no ordering; to fix one, bound the intercepts with ",
             "set_prior(\"\", class = \"Intercept\", dpar = \"mu2\", lb = ) ",
             "and so on per component. order = \"none\" is accepted",
             call. = FALSE)
  }
  order
}

#' The mixture family a formula's written thetas call for.
#'
#' brms predicts the mixing weights only when a formula is written for
#' all of them but one, and the one left unwritten is the reference
#' whose linear predictor is 0 (`stan_mixture()`'s `missing_id`,
#' measured on brms 2.23.0). So
#' `theta2 ~ x` on two components makes component 1 the reference, and
#' `theta1 ~ x` on three is refused. Without a written theta the family
#' is returned unchanged, against its last component, where brms's
#' simplex `theta1 ... thetaK` is read off it (`brms_coef_table()`).
#'
#' Under `mixture(refcat = NA)` brms 2.24.0 needs a formula for every
#' theta and holds none at 0, so the family is rebuilt with no
#' reference (`ref = NA`); with no theta written, `refcat` does nothing,
#' as in brms.
#'
#' @noRd
mixture_theta_reference <- function(fam, written) {
  rebuild <- fam[["mix_rebuild"]]
  if (!is.function(rebuild)) return(fam)
  K <- fam[["mix"]][["K"]]
  th <- grep("^theta[0-9]+$", written, value = TRUE)
  if (!length(th)) return(fam)
  ids <- unique(as.integer(sub("^theta", "", th)))
  # a theta past K is not this family's, and the dpar check names it
  if (any(ids < 1L | ids > K)) return(fam)
  if (isTRUE(fam[["mix"]][["refcat_na"]])) {
    if (length(ids) != K) {
      frm_stop("When 'refcat = NA', all mixing proportions must be ",
               "predicted: a mixture of ", K, " components under ",
               "refcat = NA takes a formula for each of theta1 ... theta",
               K, ", as in brms. This formula has ",
               paste(sort(th), collapse = ", "), call. = FALSE)
    }
    if (is.na(fam[["mix"]][["ref"]])) return(fam)
    return(rebuild(NA_integer_))
  }
  if (length(ids) != K - 1L) {
    frm_stop("Can only predict all but one mixing proportion: a mixture of ",
             K, " components takes a formula for ", K - 1L, " of theta1 ",
             "... theta", K, ", and the one left out is the reference ",
             "whose linear predictor is 0, as in brms. This formula has ",
             paste(sort(th), collapse = ", "), call. = FALSE)
  }
  ref <- setdiff(seq_len(K), ids)
  if (identical(ref, fam[["mix"]][["ref"]])) return(fam)
  rebuild(ref)
}

#' A mixture family whose mixing weights are the multinomial logit
#' against component `ref`: `theta<k>` for every `k` but `ref`, and
#' `ref`'s own log ratio held at 0.
#'
#' `mixture()` builds it against the last component. A formula written
#' for every theta but one moves the reference to that one, which is
#' brms's rule (`mixture_theta_reference()`), and the family is rebuilt
#' through `mix_rebuild` with the same components.
#'
#' `ref = NA` is brms 2.24.0's `refcat = NA`: every component has a
#' `theta<k>` and none is held at 0 (`refcat_na`, which a rebuild keeps).
#'
#' @noRd
mixture_build <- function(comps, groups, ref, refcat_na = FALSE) {
  K <- length(comps)
  dpars <- character(0)
  links <- list()
  for (k in seq_len(K)) {
    for (dp in comps[[k]]$dpars) {
      nm <- paste0(dp, k)
      dpars <- c(dpars, nm)
      links[[nm]] <- comps[[k]]$links[[dp]]
    }
  }
  theta_ids <- if (is.na(ref)) seq_len(K) else setdiff(seq_len(K), ref)
  for (k in theta_ids) {
    nm <- paste0("theta", k)
    dpars <- c(dpars, nm)
    links[[nm]] <- "identity"
  }

  comp_dpars <- function(dpars_all, k) {
    stats::setNames(
      lapply(comps[[k]]$dpars, function(dp) dpars_all[[paste0(dp, k)]]),
      comps[[k]]$dpars
    )
  }
  # log mixing weights: multinomial logit against the reference
  # component, one list entry per component in component order
  log_pi <- function(dpars_all) {
    Ts <- vector("list", K)
    for (k in theta_ids) Ts[[k]] <- dpars_all[[paste0("theta", k)]]
    if (!is.na(ref)) Ts[[ref]] <- 0 * dpars_all$mu1
    lse <- Ts[[1L]]
    for (k in seq.int(2L, K)) lse <- RTMB::logspace_add(lse, Ts[[k]])
    lapply(Ts, function(t_) t_ - lse)
  }

  init <- list()
  stat <- list()
  for (k in seq_len(K)) {
    kk <- k
    init[[paste0("mu", k)]] <- local({
      k_ <- kk
      bounded <- mixture_mu_bounded(comps[[k_]])
      # a component whose mu is not a location says where its quantile
      # puts it (discrete_weibull()'s mu is P(Y >= 1))
      own <- comps[[k_]][["post"]][["mixture_mu_start"]]
      function(y, aterms) {
        if (is.function(own)) return(own(y, aterms, k_ / (K + 1)))
        mixture_mu_start(y, aterms, k_ / (K + 1), bounded)
      }
    })
    st_k <- comps[[k]][["post"]][["stationary"]]
    for (dp in setdiff(comps[[k]]$dpars, "mu")) {
      fn <- comps[[k]]$init_dpars[[dp]]
      if (!is.null(fn)) init[[paste0(dp, k)]] <- fn
      # A component's stationary point is still one of the mixture's,
      # in that component's own dpar, and the mixture renames the dpar
      # by appending the component index. Without this,
      # mixture(skew_normal(), ...) keeps the alpha = 0 stall that the
      # component declares an escape for.
      if (is.list(st_k) && is.list(st_k[[dp]])) {
        stat[[paste0(dp, k)]] <- st_k[[dp]]
      }
    }
  }

  types <- unique(vapply(comps, `[[`, "", "type"))
  # A mixture reads a per-row datum only through its components, and a
  # term reaches the density if ANY of them reads it, so the allow-list
  # is their union. One component that declares nothing (a custom
  # family) leaves the mixture undeclared too: a union with "every
  # term" is every term.
  comp_acc <- lapply(comps, accepted_aterm_names)
  comps_log <- all(vapply(comps, function(cp) !is.null(cp[["cdf_log"]]), NA))
  fam <- frmtmb_family(
    paste0("mixture(", paste(vapply(comps, `[[`, "", "family"),
                             collapse = ", "), ")"),
    # `se` is the one exception to the union. A component DOES read it
    # (through resid_sd), but reading it is only half of what se()
    # means: the other half is that the residual scale it replaces is
    # mapped out, and that step names the dpar `sigma`, which a
    # mixture's `sigma1` and `sigma2` are not. Measured before this
    # line existed: mixture(gaussian, gaussian) with se() fitted, both
    # component sigmas sat at their shared starting value 0.9794869
    # having never moved, and every standard error was NaN. Claiming
    # the term here would be claiming a capability the mixture has half
    # of, so it is refused by name instead.
    accepts_aterms = if (!any(vapply(comp_acc, is.null, NA))) {
      setdiff(unique(unlist(comp_acc, use.names = FALSE)), "se")
    },
    # the mixture of the components' tails, brms's censored mixture, on
    # the log scale where every component has its pair; the one-tail
    # slots are then derived from it (frmtmb_family())
    cdf_log = if (comps_log) {
      function(q, dpars, aterms) {
        pairs <- lapply(seq_len(K), function(k) {
          pf <- comps[[k]][["cdf_log"]]
          dk <- comp_dpars(dpars, k)
          if (length(formals(pf)) >= 4L) pf(q, dk, aterms, NULL) else
            pf(q, dk, aterms)
        })
        mixture_cdf_log(pairs, log_pi(dpars))
      }
    },
    cdf = if (!comps_log &&
                all(vapply(comps, function(cp) !is.null(fam_cdf_slot(cp)),
                           NA))) {
      function(q, dpars, aterms) {
        lp <- log_pi(dpars)
        out <- 0
        for (k in seq_len(K)) {
          out <- out + exp(lp[[k]]) *
            fam_cdf(comps[[k]], q, comp_dpars(dpars, k), aterms, NULL)
        }
        out
      }
    },
    lccdf = if (!comps_log &&
                  all(vapply(comps, function(cp) !is.null(cp$lccdf), NA))) {
      function(q, dpars, aterms) {
        lp <- log_pi(dpars)
        out <- NULL
        for (k in seq_len(K)) {
          tk <- lp[[k]] +
            fam_lccdf(comps[[k]], q, comp_dpars(dpars, k), aterms, NULL)
          out <- if (is.null(out)) tk else RTMB::logspace_add(out, tk)
        }
        out
      }
    },
    # Exclusivity is the INTERSECTION where the allow-list is the union,
    # and the asymmetry is not an oversight: a term reaches the density
    # if any component reads it, but two spellings are interchangeable
    # only if every component treats them so. One component that reads
    # both is a component the second spelling is data for.
    exclusive_aterms = mixture_exclusive_aterms(comps),
    dpars = dpars,
    links = links,
    lpdf = function(y, dpars, aterms) {
      lp <- log_pi(dpars)
      ll <- NULL
      for (k in seq_len(K)) {
        llk <- comps[[k]]$lpdf(y, comp_dpars(dpars, k), aterms) + lp[[k]]
        ll <- if (is.null(ll)) llk else RTMB::logspace_add(ll, llk)
      }
      ll
    },
    valid_y = function(y, aterms) {
      for (cp in comps) {
        if (!is.null(cp$valid_y)) cp$valid_y(y, aterms)
      }
    },
    init_dpars = init,
    type = if (length(types) == 1L) types else "continuous",
    post = c(if (length(stat)) list(stationary = stat), list(
      mean_fn = function(dpars, aterms) {
        lp <- log_pi(dpars)
        out <- 0
        for (k in seq_len(K)) {
          mk <- comps[[k]]$post$mean_fn
          if (is.null(mk)) return(NULL)
          out <- out + exp(lp[[k]]) * mk(comp_dpars(dpars, k), aterms)
        }
        out
      },
      # A mixing weight's RESPONSE scale is the softmax over the
      # component predictors, not the predictor itself. theta's link is
      # identity because that is the scale the multinomial logit inside
      # the density works on, and reporting it as "the response scale"
      # handed back a number that was not a probability and, on this
      # family, was not bounded by one either. The density is untouched:
      # every consumer that feeds dpar values to lpdf(), sim() or
      # mean_fn() reads them through dpars_natural().
      dpar_response = list(
        # a softmax over every theta: frm_linpred() takes the delta
        # method through all of them (softmax_dpar_se())
        softmax = TRUE,
        dpars = paste0("theta", theta_ids),
        value = function(dpars, dnm) {
          exp(log_pi(dpars)[[as.integer(sub("^theta", "", dnm))]])
        },
        deriv = function(dpars, dnm) {
          p <- exp(log_pi(dpars)[[as.integer(sub("^theta", "", dnm))]])
          p * (1 - p)
        }
      )
    )),
    sim = function(dpars, aterms, n) {
      lp <- log_pi(dpars)
      P <- vapply(lp, function(l) rep(exp(l), length.out = n),
                  numeric(n))
      ks <- vapply(seq_len(n), function(i) {
        sample.int(K, 1L, prob = P[i, ])
      }, integer(1))
      out <- numeric(n)
      for (k in seq_len(K)) {
        sk <- comps[[k]]$sim
        if (is.null(sk)) frm_stop("Mixture component ", k, " ('",
                                  comps[[k]]$family,
                                  "') has no simulator", call. = FALSE)
        idx <- which(ks == k)
        if (length(idx)) {
          dk <- lapply(comp_dpars(dpars, k), function(v) {
            rep(v, length.out = n)[idx]
          })
          # the class rows' own terms: the whole list gave row i of the
          # class the trials() of row i of the data
          out[idx] <- sk(dk, subset_obs(aterms, idx, n), length(idx))
        }
      }
      out
    },
    primary_dpars = paste0("mu", seq_len(K))
  )
  # a read missing value of a mixture has one mode per component, so the
  # Laplace route has no single mode to expand about, as under REML. A
  # sampler holds it on the components' chart, when they share one
  charts <- unique(vapply(comps, function(cp) {
    cp[["mi_chart"]] %||% "identity"
  }, ""))
  if (length(charts) == 1L) fam[["mi_chart"]] <- charts
  fam[["mi_no_laplace"]] <- TRUE
  # read by the frame checks brms applies through a mixture's components
  # (trials(), the bernoulli message)
  fam[["component_families"]] <- vapply(comps, `[[`, "", "family")
  # the packages whose functions the components carry, which a saved
  # fit needs in the session that reads it (require_model_packages())
  attr(fam, "frmtmb_component_packages") <-
    unique(vapply(comps, frm_family_package, ""))
  # internals for the objective's group-level branch and for
  # mixture_probs(): per-component log-densities and log mixing weights
  fam[["mix"]] <- list(
    K = K,
    comp_lpdf = function(y, dpars, aterms, k) {
      comps[[k]]$lpdf(y, comp_dpars(dpars, k), aterms)
    },
    comp_dpars = comp_dpars,
    comp_sim = function(dpars_k, aterms, n, k) {
      sk <- comps[[k]]$sim
      if (is.null(sk)) {
        frm_stop("Mixture component ", k, " ('", comps[[k]]$family,
                 "') has no simulator for class-wise draws", call. = FALSE)
      }
      sk(dpars_k, aterms, n)
    },
    log_pi = log_pi,
    ref = ref,
    refcat_na = refcat_na
  )
  if (refcat_na) fam[["refcat"]] <- NA
  # the same components against another reference, for a formula that
  # leaves a different theta unwritten (mixture_theta_reference())
  fam[["mix_rebuild"]] <- function(r) {
    mixture_build(comps, groups, r, refcat_na)
  }
  if (is.null(groups)) {
    # A rowwise mixture still refuses the two fitting options that
    # expand about a single inner mode, and that refusal is a property
    # of the family, so it travels with it rather than sitting in a
    # named gate the core has to run.
    fam[["structure"]] <- frmtmb_structure(
      latent_probs = function(fit, block) mixture_posterior(fit),
      supports = structure_supports_all(reml = FALSE, profile = FALSE),
      refusals = mixture_multimodal_refusals("a mixture() family")
    )
  } else {
    if (!inherits(groups, "formula") || length(groups) != 2L) {
      frm_stop("groups must be a one-sided formula: groups = ~g",
               call. = FALSE)
    }
    fam[["mix_groups"]] <- groups
    # A class belongs to the GROUP, so neither the likelihood nor the
    # draw is rowwise: the group's per-observation log-densities sum
    # BEFORE the logsumexp over classes, and the rowwise `sim` above
    # would give one group two classes. That is what a structure is.
    fam[["structure"]] <- mixture_structure(fam[["mix"]])
  }
  fam
}

#' The checks `mixture()` applies to a set of ordinal components, before
#' it builds the family from them.
#'
#' brms 2.23.0's rules, measured with `stancode()` and `standata()`:
#' every component is
#' ordinal; each keeps its own thresholds under `order = "none"`, the
#' default, and all share one vector under `order = "mu"`, which brms
#' refuses beside an equidistant structure; each keeps its own `disc`,
#' held at 1 unless modeled.
#'
#' @noRd
mixture_ordinal <- function(comps, groups, order, refcat_na = FALSE) {
  if (!is.null(groups)) {
    frm_stop("mixture(groups = ) does not take ordinal components: a ",
             "latent-class ordinal mixture is not implemented. brms has ",
             "no `groups` argument; without it the mixture is brms's, ",
             "one class draw per row", call. = FALSE)
  }
  hc <- vapply(comps, function(cp) isTRUE(cp[["extra_cat"]]), NA)
  if (any(hc) && !all(hc)) {
    frm_stop("Cannot mix hurdle_cumulative() with an ordinal family ",
             "that has no hurdle. The hurdle component codes its response ",
             "0..K, with 0 the hurdle, and the other codes it 1..K, so ",
             "the two do not describe one response. Use ",
             "hurdle_cumulative() for every component, or for none",
             call. = FALSE)
  }
  if (identical(order, "mu")) {
    eq <- vapply(comps, function(cp) {
      identical(cp[["threshold"]], "equidistant")
    }, NA)
    if (any(eq)) {
      frm_stop("Cannot use equidistant and fixed thresholds at the same ",
               "time. order = \"mu\" holds one threshold vector for every ",
               "component, and brms refuses it beside an equidistant ",
               "one. Use order = \"none\", which gives each component ",
               "thresholds of its own", call. = FALSE)
    }
  }
  mixture_build_ordinal(comps, ref = length(comps), order = order,
                        refcat_na = refcat_na)
}

#' An ordinal mixture family: brms's `mixture()` of `cumulative()`,
#' `sratio()`, `cratio()`, `acat()` or `hurdle_cumulative()`
#' components.
#'
#' Component `k` reads `mu<k>`, `disc<k>` (and `hu<k>`) and its
#' thresholds. Under `order = "none"` those are a vector of its own,
#' the template component `tau_raw<k>`, under its own threshold
#' structure. Under `order = "mu"` every component reads one shared
#' vector, `tau_raw`, as brms's `fixed_Intercept`: ordered when any
#' component is, and centered by each sum-to-zero component, so it is
#' held as a sum-to-zero vector only when every component is one (any
#' other component sees its location).
#'
#' The threshold count is a fact of the response, so the family is
#' rebuilt by its `family_finalize()` from the components as
#' `mixture()` received them (`y` and `aterms` given), after each
#' component's own finalizer has resolved `thres()` and its structure.
#' A refit finalizes again from the same components.
#'
#' The category probabilities are the theta-weighted sums of the
#' components', so `fitted()`, `simulate()` and the draws read them out
#' of this density one category at a time, as for any ordinal family.
#'
#' @noRd
mixture_build_ordinal <- function(comps, ref, order, y = NULL,
                                  aterms = NULL, refcat_na = FALSE) {
  K <- length(comps)
  shared <- identical(order, "mu")
  final <- !is.null(y)
  cf <- if (!final) comps else lapply(comps, function(cp) {
    fin <- cp[["family_finalize"]]
    if (is.function(fin)) fin(cp, y, aterms) else cp
  })
  dpars <- character(0)
  links <- list()
  fixed <- list()
  hidden <- character(0)
  for (k in seq_len(K)) {
    for (dp in cf[[k]][["dpars"]]) {
      nm <- paste0(dp, k)
      dpars <- c(dpars, nm)
      links[[nm]] <- cf[[k]][["links"]][[dp]]
    }
    fx <- cf[[k]][["fixed_dpars"]] %||% list()
    for (dp in names(fx)) fixed[[paste0(dp, k)]] <- fx[[dp]]
    hd <- cf[[k]][["hidden_fixed_dpars"]] %||% character(0)
    if (length(hd)) hidden <- c(hidden, paste0(hd, k))
  }
  theta_ids <- if (is.na(ref)) seq_len(K) else setdiff(seq_len(K), ref)
  for (k in theta_ids) {
    nm <- paste0("theta", k)
    dpars <- c(dpars, nm)
    links[[nm]] <- "identity"
  }
  # component k's view of the dpars: its own under their plain names,
  # with the cs() offsets and the link-scale predictors the robust
  # accessors read (`.eta_hu`) carried across
  comp_dpars <- function(dpars_all, k) {
    out <- list()
    for (dp in cf[[k]][["dpars"]]) {
      out[[dp]] <- dpars_all[[paste0(dp, k)]]
      e <- dpars_all[[paste0(".eta_", dp, k)]]
      if (!is.null(e)) out[[paste0(".eta_", dp)]] <- e
    }
    cs <- dpars_all[[paste0(".cs_mu", k)]]
    if (!is.null(cs)) out[[".cs"]] <- cs
    # a component may stop using a category (ord_log_interior())
    out[[".gap_floor"]] <- TRUE
    out
  }
  log_pi <- function(dpars_all) {
    Ts <- vector("list", K)
    for (k in theta_ids) Ts[[k]] <- dpars_all[[paste0("theta", k)]]
    if (!is.na(ref)) Ts[[ref]] <- 0 * dpars_all[["mu1"]]
    lse <- Ts[[1L]]
    for (k in seq.int(2L, K)) lse <- RTMB::logspace_add(lse, Ts[[k]])
    lapply(Ts, function(t_) t_ - lse)
  }

  code0 <- ord_code0(cf[[1L]])
  th <- if (final) cf[[1L]][["thres"]]
  nthres <- if (final) th[["nthres"]] %||% (max(y) - 1L)
  grouped <- isTRUE(th[["grouped"]])
  lay_fx <- if (final) thres_layout(nthres, "flexible")
  tau_names <- if (shared) rep("tau_raw", K) else paste0("tau_raw", seq_len(K))
  ordered_sh <- any(vapply(cf, function(cp) {
    cp[["family"]] %in% ord_ordered_families
  }, NA))
  stz <- vapply(cf, function(cp) identical(cp[["threshold"]], "sum_to_zero"),
                NA)
  type_sh <- if (all(stz)) "sum_to_zero" else "flexible"
  lay_sh <- if (final) thres_layout(nthres, type_sh)
  sh_tau <- function(raw) {
    if (!is.null(lay_sh)) return(thres_tau(raw, lay_sh, ordered_sh))
    if (ordered_sh) ord_tau_from_raw_ad(raw) else raw
  }
  # brms centers the shared vector inside each sum-to-zero component
  # (`Intercept_mu2_stz = Intercept_mu2 - mean(Intercept_mu2)`), which
  # changes nothing when the shared vector already sums to zero
  recenter <- stz & !all(stz)
  comp_fun <- lapply(cf, function(cp) {
    if (!shared) return(cp[["lpdf"]])
    if (grouped) cp[["ord_glpdf_make"]](lay_fx, FALSE) else
      cp[["ord_lpdf_make"]](identity)
  })
  comp_tau <- function(raw, k) {
    tau <- sh_tau(raw)
    if (recenter[k]) {
      tau <- thres_center_slices(tau, lay_fx %||% thres_layout(length(tau)))
    }
    tau
  }
  comp_extra <- function(extra, k) {
    raw <- extra[[tau_names[k]]]
    list(tau_raw = if (shared) comp_tau(raw, k) else raw)
  }
  lpdf <- function(y, dpars, aterms, extra) {
    if (!is.null(osa_unwrap(y))) {
      frm_stop("residuals(type = \"osa\") is not available for an ",
               "ordinal mixture: a one-step residual needs the mixture's ",
               "category distribution as one CDF, and the components ",
               "step through their own. dharma_residuals() is the ",
               "simulation-based check", call. = FALSE)
    }
    lp <- log_pi(dpars)
    ll <- NULL
    for (k in seq_len(K)) {
      llk <- comp_fun[[k]](y, comp_dpars(dpars, k), aterms,
                           comp_extra(extra, k)) + lp[[k]]
      ll <- if (is.null(ll)) llk else mixture_logspace_add(ll, llk)
    }
    ll
  }
  ncat <- function() max(nthres) + 2L - code0
  sim <- function(dpars, aterms, n, extra) {
    dp <- lapply(dpars, function(v) {
      if (is.matrix(v)) v else rep(v, length.out = n)
    })
    codes <- code0 + seq_len(ncat()) - 1L
    P <- vapply(codes, function(cd) {
      exp(as.numeric(lpdf(rep.int(cd, n), dp, aterms, extra)))
    }, numeric(n))
    if (n == 1L) P <- matrix(P, 1L)
    cp <- t(apply(P / rowSums(P), 1L, cumsum))
    if (n == 1L) cp <- matrix(cp, 1L)
    codes[pmin(1L + rowSums(cp < stats::runif(n)), length(codes))]
  }
  extra_pars <- function(y, aterms) {
    if (shared) {
      return(list(tau_raw = mixture_ord_shared_start(
        y, aterms, lay_sh %||% thres_layout(max(y) - 1L, type_sh),
        type_sh, ordered_sh, cf[[1L]][["ord_link"]], code0)))
    }
    out <- list()
    for (k in seq_len(K)) {
      r <- cf[[k]][["extra_pars"]](y, aterms)[["tau_raw"]]
      out[[tau_names[k]]] <- mixture_ord_spread(cf[[k]], r, k, K)
    }
    out
  }
  init <- list()
  for (k in seq_len(K)) {
    for (dp in setdiff(cf[[k]][["dpars"]], "mu")) {
      fn <- cf[[k]][["init_dpars"]][[dp]]
      if (!is.null(fn)) init[[paste0(dp, k)]] <- fn
    }
  }
  fam <- frmtmb_family(
    paste0("mixture(", paste(vapply(cf, `[[`, "", "family"),
                             collapse = ", "), ")"),
    accepts_aterms = unique(unlist(lapply(cf, accepted_aterm_names),
                                   use.names = FALSE)),
    exclusive_aterms = mixture_exclusive_aterms(cf),
    family_finalize = function(fam, y, aterms) {
      mixture_build_ordinal(comps, fam[["mix"]][["ref"]], order, y, aterms,
                            refcat_na)
    },
    dpars = dpars,
    links = links,
    lpdf = lpdf,
    valid_y = function(y, aterms) {
      for (cp in cf) if (!is.null(cp[["valid_y"]])) cp[["valid_y"]](y, aterms)
    },
    init_dpars = init,
    type = "ordinal",
    extra_pars = extra_pars,
    sim = sim,
    post = list(
      fit_check = mixture_ord_fit_check,
      start_degenerate = mixture_ord_start_class,
      start_swaps = mixture_ord_swap_starts,
      start_spread = if (shared) {
        function(frame, resp, tpl) {
          mixture_ord_start_spread(frame, resp, tpl, cf)
        }
      },
      dpar_response = list(
        # a softmax over every theta: frm_linpred() takes the delta
        # method through all of them (softmax_dpar_se())
        softmax = TRUE,
        dpars = paste0("theta", theta_ids),
        value = function(dpars, dnm) {
          exp(log_pi(dpars)[[as.integer(sub("^theta", "", dnm))]])
        },
        deriv = function(dpars, dnm) {
          p <- exp(log_pi(dpars)[[as.integer(sub("^theta", "", dnm))]])
          p * (1 - p)
        }
      )
    ),
    primary_dpars = paste0("mu", seq_len(K)),
    drop_intercept = TRUE
  )
  fam[["fixed_dpars"]] <- fixed
  fam[["hidden_fixed_dpars"]] <- hidden
  if (code0 == 0L) fam[["extra_cat"]] <- TRUE
  fam[["component_families"]] <- vapply(cf, `[[`, "", "family")
  # the packages whose functions the components carry, which a saved
  # fit needs in the session that reads it (require_model_packages())
  attr(fam, "frmtmb_component_packages") <-
    unique(vapply(cf, frm_family_package, ""))
  if (final) {
    fam[["thres"]] <- list(grouped = grouped, nthres = nthres,
                           levels = th[["levels"]] %||% "",
                           groups = th[["groups"]] %||% "",
                           # the same categories go unobserved in every
                           # component, so the first's positions serve
                           # the vector they share under order = "mu"
                           unident = th[["unident"]] %||% integer(0))
  }
  # what a post-fit path needs to read component k's thresholds off its
  # block: the family it reads them through (`view`), whose maps take
  # the block's internal vector, and the block's template name
  views <- lapply(seq_len(K), function(k) {
    v <- cf[[k]]
    if (!shared) return(v)
    v[["post"]][["ord_thresholds"]] <- function(raw) {
      as.numeric(comp_tau(raw, k))
    }
    v[["post"]][["ord_thresholds_raw"]] <- if (!recenter[k]) {
      function(tau) {
        if (is.null(lay_sh)) ord_raw_from_tau(tau, ordered_sh) else
          thres_raw_from_tau(tau, lay_sh, ordered_sh)
      }
    }
    if (final) v[["thres"]] <- c(fam[["thres"]], list(type = type_sh))
    v[["threshold"]] <- type_sh
    v
  })
  fam[["mix"]] <- list(
    K = K,
    comp_lpdf = function(y, dpars, aterms, k, extra) {
      comp_fun[[k]](y, comp_dpars(dpars, k), aterms, comp_extra(extra, k))
    },
    comp_dpars = comp_dpars,
    log_pi = log_pi,
    ref = ref,
    refcat_na = refcat_na,
    ord = list(K = K, shared = shared, order = order,
               tau_names = tau_names, comps = cf, views = views,
               ordered_sh = ordered_sh, type_sh = type_sh, final = final)
  )
  if (refcat_na) fam[["refcat"]] <- NA
  fam[["mix_rebuild"]] <- function(r) {
    mixture_build_ordinal(comps, r, order, refcat_na = refcat_na)
  }
  fam[["structure"]] <- frmtmb_structure(
    latent_probs = function(fit, block) mixture_posterior(fit),
    supports = structure_supports_all(reml = FALSE, profile = FALSE),
    refusals = mixture_multimodal_refusals("a mixture() family")
  )
  fam
}

#' `RTMB::logspace_add()`, with two `-Inf` giving `-Inf` on plain
#' doubles. A grouped ordinal density is `-Inf` at a category past a
#' row's own count in every component, and the post-fit paths ask it
#' about every category; the taped objective never does.
#'
#' @noRd
mixture_logspace_add <- function(a, b) {
  if (inherits(a, "advector") || inherits(b, "advector")) {
    return(RTMB::logspace_add(a, b))
  }
  m <- pmax(a, b)
  out <- m + log1p(exp(-abs(a - b)))
  out[is.infinite(m) & m < 0] <- -Inf
  out
}

#' Start values of one component's own thresholds in an ordinal
#' mixture, moved apart from the other components'.
#'
#' Equal starts are a stationary point of the mixture likelihood: every
#' component gets the same gradient, so the optimizer cannot tell them
#' apart. A continuous mixture separates its starts through the `mu`
#' intercepts (`mixture_mu_start()`); an ordinal `mu` has no intercept,
#' so component `k` shifts its thresholds by `-F^-1(k / (K + 1))` on its
#' link's scale, which orders the components' latent locations as the
#' continuous mixture orders its means. A sum-to-zero vector cannot
#' shift, and is scaled instead.
#'
#' @noRd
mixture_ord_spread <- function(cp, raw, k, K) {
  map <- cp[["post"]][["ord_thresholds"]] %||% identity
  inv <- cp[["post"]][["ord_thresholds_raw"]] %||% identity
  ck <- -cp[["ord_link"]]$linkfun(k / (K + 1))
  tau <- map(raw)
  tau <- if (identical(cp[["threshold"]], "sum_to_zero")) {
    tau * exp(ck / 2)
  } else {
    tau + ck
  }
  inv(tau)
}

#' Start values of the `mu<k>` coefficients of an `order = "mu"` ordinal
#' mixture, which shares its thresholds: the one place left where the
#' components can start apart.
#'
#' With shared thresholds and no intercept, equal coefficient starts
#' make the components identical, a stationary point that the optimizer
#' does not leave: measured at seed 20261005,
#' both slopes stopped at 0.2552104 with `theta1` at 0.5 and no usable
#' standard error. Component `k` therefore starts each coefficient at
#' `-F^-1(k / (K + 1))` divided by its column's standard deviation and
#' by the square root of the column count, the latent shift
#' `mixture_ord_spread()` gives thresholds, spread over the design. A
#' column with no spread is left at 0, and so is any predictor that is
#' not a plain design (a constant, an equated or a nonlinear one).
#'
#' @noRd
mixture_ord_start_spread <- function(frame, resp, tpl, comps) {
  K <- length(comps)
  for (k in seq_len(K)) {
    lp <- frame[["linpreds"]][[linpred_key(resp, paste0("mu", k))]]
    if (is.null(lp) || !is.null(lp[["constant"]]) ||
          !is.null(lp[["equate"]]) || !is.null(lp[["nl_body"]])) next
    X <- lp[["X"]]
    p <- lp[["n_param_cols"]] %||% ncol(X)
    if (!p || !length(lp[["idx"]])) next
    p <- min(p, length(lp[["idx"]]))
    cm <- Matrix::colMeans(X[, seq_len(p), drop = FALSE])
    sdv <- sqrt(pmax(Matrix::colMeans(X[, seq_len(p), drop = FALSE]^2) -
                       cm^2, 0))
    ck <- -comps[[k]][["ord_link"]]$linkfun(k / (K + 1))
    b <- ifelse(sdv > 0, ck / (sdv * sqrt(p)), 0)
    tpl[[lp[["par"]]]][lp[["idx"]][seq_len(p)]] <- as.numeric(b)
  }
  tpl
}

#' Start values of the threshold vector every component of an
#' `order = "mu"` ordinal mixture shares, from the category frequencies
#' of the rows above a hurdle (all rows without one), one slice per
#' level of `thres(gr = )`.
#'
#' @noRd
mixture_ord_shared_start <- function(y, aterms, lay, type, ordered, link,
                                     code0) {
  gi <- aterms[["thres_gr"]]
  keep <- if (code0 == 0L) y > 0 else rep(TRUE, length(y))
  yy <- y[keep]
  g_row <- if (is.null(gi)) rep(1L, length(yy)) else as.integer(gi)[keep]
  unlist(lapply(seq_len(lay$G), function(g) {
    thres_start(yy[g_row == g], lay$nthres[g], type, ordered, link)
  }))
}

#' An ordinal mixture's fit-end checks, component by component: the
#' unplaced `disc<k>` intercept of `ord_fit_check()` and the thresholds
#' `thres(x = )` asked for above the highest observed category.
#'
#' @noRd
mixture_ord_fit_check <- function(fit, resp) {
  fam <- fit$spec$responses[[resp]]$family
  mx <- fam[["mix"]][["ord"]]
  for (k in seq_len(mx$K)) {
    ord_fit_check(fit, resp, k = k)
    if (mx$shared && k > 1L) next
    v <- mx$views[[k]]
    if (length(v[["thres"]][["unident"]])) {
      thres_fit_check(fit, resp, fam = v,
                      comp = extra_tpl_name(fit$frame, resp,
                                            mx$tau_names[k]))
    }
  }
  mixture_ord_ident_check(fit, resp, fam, mx)
  mixture_ord_degenerate_check(fit, resp)
  invisible(NULL)
}

#' Warn about the ordinal mixtures whose likelihood has a flat
#' direction by construction. brms fits them and lets its priors place
#' the direction; a maximum likelihood fit reports standard errors that
#' mean nothing there.
#'
#' - No predictor in any dpar: the rows of a threshold group share one
#'   category distribution, whose `ncat - 1` free proportions (one per
#'   threshold, and the hurdle's zero) are all the likelihood sees,
#'   through more parameters than that (any mixture of two components
#'   has more).
#' - Hurdle components whose `hu<k>` and mixing weights are all single
#'   numbers: the data see `P(Y = 0) = sum_k theta_k hu_k` and the
#'   weight `theta_k (1 - hu_k)` of each component's ordinal part, `K`
#'   numbers for `2K - 1` parameters. Measured at seed 20261005:
#'   `hu1` and `hu2` came back with standard errors of
#'   18.2 and 10.4 on the logit scale, and no warning.
#' - `order = "mu"` with no predictor in any `mu<k>`, and components of
#'   one family, link and structure with the same held `disc`: they
#'   share their thresholds and their latent location, so they are one
#'   distribution and `theta` is not in the likelihood.
#'
#' The first two count the parameters no prior holds against what the
#' data identify (`mixture_ord_prior_held()`): an hu<k> or theta<k>
#' prior holds the hurdle direction, and any prior holds its own
#' parameters in the no-predictor case.
#'
#' @noRd
mixture_ord_ident_check <- function(fit, resp, fam, mx) {
  lp_of <- function(dp) fit$frame[["linpreds"]][[linpred_key(resp, dp)]]
  # a predictor that is one number for every row: a constant, or an
  # intercept alone with no group-level or category-specific term
  one_number <- function(lp, icpt = TRUE) {
    if (is.null(lp) || !is.null(lp[["constant"]])) return(TRUE)
    if (!is.null(lp[["nl_body"]]) || !is.null(lp[["Z"]]) ||
          length(lp[["cs"]] %||% list())) {
      return(FALSE)
    }
    cn <- colnames(lp[["X"]])
    if (icpt) identical(cn, "(Intercept)") else !length(cn)
  }
  K <- mx$K
  mus <- paste0("mu", seq_len(K))
  thetas <- paste0("theta", setdiff(seq_len(K), fam[["mix"]][["ref"]]))
  hu <- paste0("hu", seq_len(K))
  # A prior places a flat direction only where it holds a parameter
  # that direction moves, and one prior places one direction: the
  # warnings count the parameters no prior holds against what the data
  # identify. Silencing both on any prior at all let a prior on
  # one component's thresholds hid a hurdle mixture whose hu and theta
  # standard errors were 59.5 to 296 or NaN, 10 of 10 fits
  held <- mixture_ord_prior_held(fit)
  no_mu <- all(vapply(mus, function(d) one_number(lp_of(d), FALSE), NA))
  others <- setdiff(names(fit$spec$responses[[resp]]$dpars), mus)
  if (no_mu && all(vapply(others, function(d) one_number(lp_of(d)), NA))) {
    # with no predictor anywhere, the rows of a threshold group share
    # one category distribution, whose free proportions are all the
    # data identify: one per threshold, and one for a hurdle's zero.
    # The zero is one number for every group, not one per group: hu
    # and theta are shared, so P(Y = 0) is too (7 counted against a
    # Hessian rank of 6, with two groups)
    nth <- fam[["thres"]][["nthres"]] %||% (ordinal_ncat(fit, resp) - 1L)
    n_id <- sum(nth) + isTRUE(fam[["extra_cat"]])
    np <- length(fit$opt$par)
    n_held <- mixture_ord_n_held(fit, held)
    if (np - n_held > n_id) {
      se_explain(fit, outer_par_names(fit))
      # each of the three is a record, not a plain warning: see
      # zoi_beta_fit_check()
      cert_say(fam[["family"]], ": no distributional parameter has a ",
               "predictor, so every row has the same category ",
               "distribution", if (length(nth) > 1L) " in its group",
               ", and the likelihood sees its ", n_id,
               " free proportions through ", np, " parameters",
               if (n_held) paste0(", ", n_held, " of them held by a ",
                                  "prior"),
               ". The components are not identified; give them ",
               "predictors, or priors", cert = "ord_mix_unidentified",
               pars = outer_par_names(fit))
    }
    return(invisible(NULL))
  }
  # the parameters among them, a held value not being one, and those
  # a prior holds: only an hu<k> or theta<k> prior places this
  # direction, a threshold prior does not
  free_d <- Filter(function(d) is.null(lp_of(d)[["constant"]]),
                   c(hu, thetas))
  n_free <- length(free_d)
  n_hold <- sum(vapply(free_d, function(d) {
    lp <- lp_of(d)
    any(paste(lp[["par"]], lp[["idx"]]) %in% held)
  }, NA))
  if (isTRUE(fam[["extra_cat"]]) &&
        all(vapply(hu, function(d) one_number(lp_of(d)), NA)) &&
        all(vapply(thetas, function(d) one_number(lp_of(d)), NA)) &&
        n_free - n_hold > K) {
    pars <- se_lp_pars(fit, resp, c(hu, thetas))
    se_explain(fit, pars)
    cert_say(fam[["family"]], ": with ", paste(hu, collapse = ", "),
             " and the mixing weights each a single number, the ",
             "likelihood sees only P(Y = 0) and each component's ",
             "share of the rows above it, ", K, " numbers for ",
             n_free, " parameters, so hu and theta have no ",
             "usable standard error. Give an hu<k> a predictor, hold ",
             "them with priors, as brms does with beta(1, 1), or use ",
             "one hurdle_cumulative() component", cert = "ord_mix_hurdle",
             pars = pars)
  }
  # shared thresholds and no mu predictor make the components one
  # distribution only when they ARE one: the same family, link and
  # structure, and the same held disc. Two families, or two links, at
  # one threshold vector are two distributions, and theta is in the
  # likelihood (SEs finite in 16 of 20 fits each)
  discs <- lapply(paste0("disc", seq_len(K)), function(d) {
    lp_of(d)[["constant"]]
  })
  same <- function(f) length(unique(vapply(mx$comps, f, ""))) == 1L
  identical_comps <- !any(vapply(discs, is.null, NA)) &&
    length(unique(unlist(discs))) == 1L &&
    same(function(cp) cp[["family"]]) &&
    same(function(cp) cp[["ord_link"]][["name"]] %||% "") &&
    same(function(cp) cp[["threshold"]] %||% "flexible")
  if (isTRUE(mx$shared) && no_mu && !isTRUE(fam[["extra_cat"]]) &&
        identical_comps) {
    pars <- se_lp_pars(fit, resp, thetas)
    se_explain(fit, pars)
    cert_say(fam[["family"]], ": order = \"mu\" shares the thresholds, ",
             "and no mu<k> has a predictor, so the components are one ",
             "distribution and the mixing weights are not in the ",
             "likelihood. Give the mu<k> predictors, or use order = ",
             "\"none\", where each component has thresholds of its own",
             cert = "ord_mix_order_mu", pars = pars)
  }
  invisible(NULL)
}

#' The parameters a prior entry of the fit holds, as `"<component>
#' <index>"` keys into the parameter template.
#'
#' @noRd
mixture_ord_prior_held <- function(fit) {
  if (is.null(fit$prior)) return(character(0))
  ent <- resolve_prior_input(list(frame = fit$frame, spec = fit$spec),
                             fit$prior)$entries
  unique(unlist(lapply(ent, function(e) {
    if (length(e$idx)) paste(e$comp, e$idx)
  })))
}

#' How many of the optimizer's parameters the keys `held` cover: per
#' template component, at most its free count.
#'
#' @noRd
mixture_ord_n_held <- function(fit, held) {
  if (!length(held)) return(0L)
  comp <- sub(" [^ ]*$", "", held)
  free <- table(names(fit$opt$par))
  sum(vapply(unique(comp), function(cp) {
    if (is.na(free[cp])) 0L else min(sum(comp == cp), as.integer(free[cp]))
  }, 0L))
}

#' Warn when a component of a fitted ordinal mixture ends at a
#' degenerate boundary, which maximum likelihood often reaches for
#' these mixtures: with nothing like brms's priors to hold it, a
#' component can turn into a step function of its predictors, and the
#' likelihood is often highest there. On one two-class data-generating
#' process 22 of 160 default fits were degenerate, and in 16 of the 22
#' the degenerate point had the higher likelihood than the best of 6
#' other starts.
#'
#' A component is flagged in five cases (`mixture_ord_degeneracy()`):
#'
#' - It is a step function: doubling its discrimination, which doubles
#'   every latent distance of the component, changes the mixture's
#'   log-likelihood by less than 0.1 (`sharpen > -0.1`); with cs(),
#'   doubling one threshold's distances alone does too. A component
#'   whose slopes and thresholds have run off loses nothing by running
#'   further; a sound one loses. This does not depend on the link or
#'   on how strong the predictors are, and a fixed latent distance did:
#'   an earlier cut of 50 fired on 20 of 20 sound fits with slopes of
#'   15 and -8, and missed cauchit step functions, whose tails reach 0
#'   or 1 only far out (F(50) = 0.9936).
#' - A threshold has run off: no row's latent position lies within 50
#'   of it (`near > 50`), so the data do not place it. Thresholds above
#'   the data are left out; thres_fit_check() reports them.
#' - Two of its ordered thresholds are the same double up to rounding (8
#'   ulps), where the category between them has no probability; at the
#'   same double the gap floor of `ord_log_interior()` holds it at about
#'   `ord_gap_lo` times the latent density. Through 0.82.0 the test was
#'   exact equality, so a point
#'   warned and its twin 1e-15 apart, of the same likelihood, did not.
#' - A threshold the data place has a standard error above
#'   `mixture_ord_se_cut` on the latent scale (`mixture_ord_thres_se()`):
#'   the likelihood is flat along it, short of `near > 50`. cum_sratio
#'   seed 16 put one at -39.8, near 33, standard
#'   error 1.75e7, and passed without a word through 0.82.0.
#' - A `cs()` effect has closed a row's own category: the two thresholds
#'   that bound it on that row are less than 1e-8 apart on the link
#'   scale (`closed`). Past that point they cross and the category's
#'   probability would be negative, so the likelihood stops at a wall
#'   (`ord_touch_nan()`), and nlminb ends there at "false convergence".
#'   On 20 data sets
#'   (`mixture(cumulative(), sratio())` with `cs(z)`), the 18 fits that
#'   stop at code 1 have a closed category, 1.4e-15 to 2.3e-13 wide, and
#'   the 2 that converge have none narrower than 0.509.
#'
#' Measured with the
#' label `|estimate| > 30` or a non-finite standard error
#' as the truth: on those 160 fits, 20 of 22 degenerate fits
#' warn and 0 of 138 others; on 140 fits of seven identified designs, 3
#' of 8 and 0 of 132; on 237 fits of margin designs (four
#' links, slopes scaled 1 to 10 times, n up to 5000; three probit fits
#' stopped at a NaN gradient), 0 of 167 sound fits and 0 of
#' 43 poorly estimated ones warn, and 7 of 8 degenerate ones do. Among
#' the sound and poor fits the largest `sharpen` is -0.31 and the
#' largest `near` 20.5. The misses are components that stopped using
#' an interior category without running off (`near` 9.4 to 33.8).
#' Probit fits whose standard errors are NaN at a latent distance of
#' about 38 are the probit's own underflow, not a
#' degenerate component, and do not warn.
#'
#' A fit whose standard-error check waits (`se_check_at_fit()`) has no
#' covariance at the fit, so the threshold test cannot run there. The
#' check then runs again at the first standard-error use
#' (`fit_end_defer()`), on the components it passed, with `only`
#' naming them. Before that, 1 of 4 such fits
#' stayed silent at a threshold standard error of 4490, and `summary()`
#' said nothing (cum_sratio, `(1 | g)`, n = 300, seed 38).
#'
#' @noRd
mixture_ord_degenerate_check <- function(fit, resp, only = NULL) {
  dg <- mixture_ord_degeneracy(fit, resp)
  step <- (dg$sharpen > -0.1) %in% TRUE
  runoff <- (dg$near > 50) %in% TRUE
  # a threshold on a flat direction short of the near > 50 cut
  # (-39.8 at near 33, standard error 1.75e7, no warning). Under
  # check_se = "stop" the check builds the covariance next anyway
  se <- mixture_ord_thres_se(fit, resp,
                             force = identical(fit$control$check_se, "stop"))
  unplaced <- !runoff & (se > mixture_ord_se_cut) %in% TRUE
  # a threshold the standard-error check lost: its covariance entries are
  # not a standard error, so no number is quoted
  nose <- attr(se, "lost") %in% TRUE
  shut <- (dg$closed < 1e-8) %in% TRUE
  bad <- step | runoff | unplaced | dg$collapsed %in% TRUE | shut
  if (!is.null(only)) {
    # the deferred run: what the fit-end run said stays said
    bad <- bad & dg$component %in% only
  } else if (all(is.na(se)) && any(!bad) && fit_se_waits(fit)) {
    fit_end_defer(fit, mixture_ord_degenerate_check, resp,
                  only = dg$component[!bad])
  }
  if (!any(bad)) return(invisible(NULL))
  fam <- fit$spec$responses[[resp]]$family
  what <- vapply(which(bad), function(i) {
    paste0("component ", dg$component[i], " (", paste(c(
      if (step[i]) {
        paste0("a step function of its predictors: doubling its ",
               "latent distances changes the log-likelihood by ",
               format(signif(dg$sharpen[i], 2)), ", so its slopes and ",
               "thresholds run off")
      },
      if (runoff[i]) {
        paste0("a threshold no row is near: the closest latent distance ",
               "is ", format(signif(dg$near[i], 3)), ", so the data do ",
               "not place it")
      },
      if (unplaced[i] && nose[i]) {
        "a threshold the data do not place: it has no standard error"
      } else if (unplaced[i]) {
        paste0("a threshold the data do not place: its standard error ",
               "is ", format(signif(se[i], 3)), " on the latent scale, ",
               "so the likelihood is flat along it")
      },
      if (isTRUE(dg$collapsed[i])) {
        paste0("two of its thresholds are the same number up to ",
               "rounding, so the category between them has no ",
               "probability in it")
      },
      if (shut[i]) {
        rn <- rownames(fit$frame[["data_frame"]])[dg$closed_row[i]]
        paste0("a cs() effect has closed a category: on row ",
               rn %||% dg$closed_row[i], " the two thresholds of the ",
               "observed category are ", format(signif(dg$closed[i], 2)),
               " apart on the link scale, and past that they cross, ",
               "where the category's probability would be negative")
      }), collapse = "; "), ")")
  }, "")
  # the named components' mu and disc, and their thresholds: all of
  # them, or those at the positions `at` of the threshold vector
  comp_pars <- function(i, lp = TRUE, at = NULL) {
    k <- dg$component[i]
    lpk <- fit$frame[["linpreds"]][[linpred_key(resp, paste0("mu", k))]]
    ob <- if (!is.null(lpk)) ord_lp_block(fit$frame, fit$spec, lpk)
    om <- outer_par_map(fit)
    th <- if (!is.null(ob$comp)) om$names[om$comp == ob$comp]
    # where the family has one raw parameter per threshold, the raw
    # parameter at the threshold's position carries its direction (for
    # cumulative, raw j > 1 is the log gap below threshold j, which is the
    # direction of a threshold run off upward); otherwise each moves them
    # all
    if (!is.null(at) && length(th) == length(as.numeric(
      ord_threshold_values(ob$fam, fit$estimates[[ob$comp]])))) {
      th <- th[at[at >= 1L & at <= length(th)]]
    }
    c(if (lp) se_lp_pars(fit, resp, paste0(c("mu", "disc"), k)), th)
  }
  # what the verdict's directions are: a step function runs off in its
  # slopes and thresholds together; the other endings move only the
  # thresholds they name, and the placed ones keep their reading (two
  # run-off thresholds held all six of two components, whose four placed
  # ones have standard errors of 0.43 to 1.07)
  ends <- attr(dg, "ends")
  each <- attr(se, "each")
  held <- unlist(lapply(which(bad), function(i) {
    if (step[i]) return(comp_pars(i))
    e <- ends[[i]]
    at <- c(if (runoff[i]) e$far,
            if (isTRUE(dg$collapsed[i])) e$collapsed,
            if (shut[i]) e$closed,
            if (unplaced[i]) which(each[[i]] > mixture_ord_se_cut))
    comp_pars(i, FALSE, unique(at))
  }))
  # explained, unless a threshold named by its standard error leaves the
  # check's own list standing (the class below). What is explained is
  # what the record holds: whole components took the placed thresholds
  # of a run-off component out of the flat test's reading, on the ulp
  # draws where its far threshold fell past the run-off cut
  if (!any(unplaced) && !any(nose & !bad)) se_explain(fit, held)
  # a step function's estimates run off, and the warning says their
  # standard errors mean nothing: vcov() and summary() show none, with
  # that reason, as every verdict that says a standard error does not
  # exist does. Finite values there were 1.75e5 to 7.28e135 on the
  # reference BLAS and 1.64e4 to 3.78e4 on OpenBLAS for one fit
  st <- unlist(lapply(which(step & bad), comp_pars))
  if (length(st)) cert_flat_lose(fit, st, why = "degenerate")
  ms <- fit$opt[["mixture_starts"]]
  n_starts <- if (is.null(ms)) 0 else ms[["starts"]]
  # no fit runs jittered starts by default (they cost 5 to
  # 18 times the fit), so the call to make is named, but only where it
  # would run them: mixture_starts() keeps a default flat by its
  # thresholds' travel, and an unconverged one that is not a step
  # function, and runs none there
  step_any <- any(!((dg$sharpen <= -0.1) %in% TRUE))
  travel <- any(runoff | dg$collapsed %in% TRUE)
  would_run <- step_any ||
    (!travel && isTRUE(fit$opt$convergence == 0))
  unasked <- n_starts == 0 && is.null(fit$control$starts) && would_run
  lead <- if (unasked) {
    paste0("No jittered starts run by default: run them with ",
           "frmtmb_control(starts = 10), ")
  } else if (n_starts == 0) {
    "Compare several starts (frm(start = )), "
  } else if (any(step)) {
    paste0("None of ", n_starts, " jittered starts reached a maximum ",
           "without a step function. ")
  }
  msg <- paste0(fam[["family"]], ": ", paste(what, collapse = "; "),
                " ended at a degenerate boundary. Maximum likelihood for ",
                "an ordinal mixture often has its supremum there, so its ",
                "estimates run off and their standard errors mean ",
                "nothing. ", lead,
                if (n_starts == 0) "hold" else "Hold",
                " the component with priors, as brms does (class ",
                "Intercept and b with dpar = \"mu<k>\"), or use fewer ",
                "components")
  # a threshold this check names by its standard error leaves the
  # standard-error check's own list of lost parameters standing, which can
  # name more; so does a component it passes whose threshold that check
  # lost, which no warning named. Either way the verdict is a record of
  # the certificate's SE level, which names the parameters its directions
  # move, so that the flat-direction test (cert_flat_check()) does not
  # name one a second time. A plain warning left no record: under
  # check_se = "ignore", with no standard errors to read, a step-function
  # component that said its estimates run off read "certified"
  cert_signal(msg, if (any(unplaced) || any(nose & !bad)) {
    "ord_unplaced"
  } else "ord_degenerate", pars = held)
  invisible(NULL)
}

#' Per component of a fitted ordinal mixture, the largest standard error
#' of a threshold the data place, on the latent scale (times the
#' component's median `disc`) and per unit of mean case weight, from the
#' covariance the fit-end standard error check builds
#' (`se_fit_analysis()`, or sdreport()'s when the fit made one). `NA`
#' for a component whose thresholds have no such covariance: a fit with
#' random effects whose check waits for the first standard-error use,
#' `check_se = "ignore"`, a Hessian that could not be built, or a block
#' the optimizer does not hold whole. Building the covariance for the
#' waiting fits was measured and not taken: on the n = 1000, 50-group
#' design it costs 1.31 and 1.36 times the fit.
#' Attribute `lost`:
#' per component, whether the check lost the standard error of one of
#' its raw threshold parameters, whose covariance entries are then no
#' standard error. Attribute `each`: per component, each threshold's
#' standard error on the same scale (NA where the data place none), so
#' that a verdict names the threshold above the cut.
#'
#' `lost_inf = TRUE`, as `mixture_ord_start_class()` asks: a threshold
#' the data place that moves with such a parameter reads `Inf`. Read as
#' a number, the entry of a lost threshold was 1.8 on one fit
#' (cum_sratio n = 300 seed 24), below the cut,
#' and the jittered starts took that flat point for a proper one. The
#' fit-end degenerate check keeps the entry (`lost_inf = FALSE`) and
#' says "no standard error" only above the cut: the check's list of
#' lost parameters depends on the weights' scale, and with `Inf` the
#' sound fit of constant weights 1/500 in test-ordinal-mixture.R warned,
#' as did each shared-threshold mixture whose flat direction another
#' warning already names. `force` builds the covariance where the check
#' would wait, as the ranking needs at every point it ranks.
#'
#' @noRd
mixture_ord_thres_se <- function(fit, resp, force = FALSE,
                                 lost_inf = FALSE, unit_lost = FALSE) {
  rspec <- fit$spec$responses[[resp]]
  K <- rspec$family[["mix"]][["ord"]]$K
  out <- rep(NA_real_, K)
  lost_k <- rep(FALSE, K)
  each <- vector("list", K)
  attr(out, "lost") <- lost_k
  if (identical(fit$control$check_se, "ignore")) return(out)
  sdr <- fit$cache$sdr
  an <- if (is.null(sdr)) {
    tryCatch(se_fit_analysis(fit, force = force), error = function(e) NULL)
  }
  V <- sdr$cov.fixed %||% an$V
  lost <- names(sdr$se_lost %||% an$lost)
  p <- fit$opt$par
  if (!is.matrix(V) || !all(dim(V) == length(p))) return(out)
  onm <- outer_par_map(fit)$names
  dp <- eval_dpars(fit)[[resp]]
  # per unit of mean case weight, as the sharpening is: weights 1/n
  # inflate every standard error sqrt(n) times without moving the fit
  wm <- mean(as.numeric(fit$frame[["aterm_values"]][[resp]][["weights"]] %||%
                          1))
  # the check's lost list moves with the weights' scale (weights 1/500
  # lost a threshold on a sound fit), so `unit_lost` reads it off the
  # Hessian per unit of mean weight
  if (unit_lost && is.finite(wm) && wm > 0 && abs(wm - 1) > 1e-12) {
    lu <- tryCatch(mixture_ord_lost_unit(fit, wm), error = function(e) NULL)
    if (!is.null(lu)) lost <- lu
  }
  for (k in seq_len(K)) {
    lp <- fit$frame[["linpreds"]][[linpred_key(resp, paste0("mu", k))]]
    ob <- ord_lp_block(fit$frame, fit$spec, lp)
    pos <- which(names(p) == ob$comp)
    raw <- as.numeric(fit$estimates[[ob$comp]])
    if (!length(pos) || length(pos) != length(raw)) next
    lost_raw <- if (length(onm) == length(p)) which(onm[pos] %in% lost) else
      integer(0)
    lost_k[k] <- length(lost_raw) > 0L
    unident <- ob$fam[["thres"]][["unident"]] %||% integer(0)
    nth <- length(ord_threshold_values(ob$fam, raw))
    keep <- setdiff(seq_len(nth), unident)
    if (!length(keep)) next
    # the thresholds' Jacobian in their raw coordinates, by central
    # differences: the map is a cumulative sum of exponentials at most
    J <- vapply(seq_along(raw), function(i) {
      h <- 1e-6 * max(1, abs(raw[i]))
      up <- raw
      dn <- raw
      up[i] <- up[i] + h
      dn[i] <- dn[i] - h
      (as.numeric(ord_threshold_values(ob$fam, up)) -
         as.numeric(ord_threshold_values(ob$fam, dn))) / (2 * h)
    }, numeric(nth))
    J <- matrix(J, nrow = nth)[keep, , drop = FALSE]
    v <- rowSums((J %*% V[pos, pos, drop = FALSE]) * J)
    if (lost_inf && length(lost_raw)) {
      v[rowSums(abs(J[, lost_raw, drop = FALSE])) > 0] <- Inf
    }
    disc <- stats::median(as.numeric(dp[[paste0("disc", k)]] %||% 1))
    ek <- rep(NA_real_, nth)
    ek[keep] <- sqrt(pmax(v, 0) * wm) * disc
    each[[k]] <- ek
    v <- v[!is.na(v)]
    if (!length(v)) next
    out[k] <- sqrt(max(v, 0) * wm) * disc
  }
  attr(out, "lost") <- lost_k
  attr(out, "each") <- each
  out
}

#' The parameters the standard-error check loses on a fit's Hessian per
#' unit of mean case weight `wm`, by the check's own rule
#' (`cov_from_hessian()`), from the Hessian `se_fit_analysis()` built:
#' the exact one without random effects, the cached finite-difference
#' one with them. NULL where there is none to read.
#'
#' @noRd
mixture_ord_lost_unit <- function(fit, wm) {
  obj <- fit$obj
  p <- fit$opt$par
  if (!length(obj$env$random)) {
    saved <- obj_state_save(obj)
    Hx <- tryCatch(obj_he_cached(obj, p), error = function(e) NULL)
    obj_state_restore(obj, saved)
    if (!is.matrix(Hx) || !all(is.finite(Hx))) return(NULL)
    H <- (Hx + t(Hx)) / 2 / wm
    E <- abs(Hx - t(Hx)) / 2 / wm
    exact <- TRUE
  } else {
    h <- fit$cache$hessian_fixed
    if (!is.matrix(h$H)) return(NULL)
    H <- h$H / wm
    E <- if (is.matrix(h$E)) h$E / wm
    exact <- isTRUE(h$exact)
  }
  an <- cov_from_hessian(fit, H, E, exact = exact)
  if (an$tier > 1L) names(se_relabel(fit, an$lost)) else character(0)
}

#' The standard error, on the latent scale, above which a threshold
#' counts as one the data do not place. On the controls (40 fits of
#' the start study and 145 more), 163 fits passed the check of 0.82.0.
#' Their largest
#' threshold standard errors (fixef()) split into two groups with nothing
#' between: 143 at most 27.2, and 20 at 640 or more.
#'
#' @noRd
mixture_ord_se_cut <- 100

#' The components of a fitted ordinal mixture at a degenerate boundary,
#' by the rule of `mixture_ord_degenerate_check()`, for
#' `mixture_starts()`: `step`, those that are step functions of their
#' predictors, the boundary that buys likelihood; `boundary`, the others
#' the rule flags (a threshold no row is near, two thresholds the same
#' number), along which the likelihood is flat. A component whose
#' sharpening could not be measured (the doubled likelihood not finite)
#' counts as a step function: on three cumulative components every such
#' point had coefficients of 740 to 9.5e4 and was not a measured maximum.
#'
#' A component the sharpening and the distances pass is flat too when a
#' threshold the data place has a standard error above
#' `mixture_ord_se_cut`, or none (the standard-error check lost it), on
#' the covariance built at this point whether or not the fit-end check
#' would wait. Without that test the class called proper what the
#' degenerate check then warned about: today's 10 starts without random
#' effects moved 3 of 120 proper fits to such a point, and with
#' `(1 | g)` 3 of 34 upward moves did, and 7 more ended at a lost
#' threshold. The covariance is built only
#' for a point the cheaper tests pass, and the lost list is read per unit
#' of mean case weight (`unit_lost`): weights 1/500 lost a threshold on a
#' sound fit, which kept the starts off.
#' Such a component is returned apart, as `unplaced`: unlike `boundary`,
#' a flag the optimizer's travel decides, it does not keep the default
#' (`mixture_starts_pick()`).
#'
#' @noRd
mixture_ord_start_class <- function(fit, resp) {
  dg <- mixture_ord_degeneracy(fit, resp)
  step <- !((dg$sharpen <= -0.1) %in% TRUE)
  flat <- (dg$near > 50) %in% TRUE | dg$collapsed %in% TRUE
  unplaced <- rep(FALSE, length(step))
  if (any(!step & !flat)) {
    se <- mixture_ord_thres_se(fit, resp, force = TRUE, lost_inf = TRUE,
                               unit_lost = TRUE)
    unplaced <- !step & !flat & (se > mixture_ord_se_cut) %in% TRUE
  }
  list(step = dg$component[step], boundary = dg$component[flat & !step],
       unplaced = dg$component[unplaced])
}

#' How far each component of a fitted ordinal mixture has run toward a
#' degenerate boundary, one row per component.
#'
#' - `reach`: the largest `|disc (tau_j - cs_ij - eta_i)|` over the
#'   rows and the component's own thresholds that the data place, on
#'   its link's scale.
#' - `collapsed`: two of an ordered component's thresholds are the same
#'   double up to rounding, where the gap floor of `ord_log_interior()`
#'   binds or nearly does.
#' - `sharpen`: the mixture's log-likelihood with the component's
#'   discrimination doubled, less its log-likelihood at the fit; near 0
#'   or above for a step function. NA where the doubled likelihood is
#'   not finite (a saturated probit). Case weights enter divided by
#'   their mean, so constant weights do not change it.
#' - `near`: for each threshold the data place, the latent distance to
#'   the closest row; the largest over the thresholds.
#' - `cover`: the smallest, over categories, of the largest probability
#'   any row gives the category.
#' - `weight`: the component's mixing weight, averaged over the rows.
#'
#' Attribute `ends`: per component, the positions in its threshold
#' vector that each ending names, `far` (no row within 50), `collapsed`
#' (both of a tied pair) and `closed` (the two that bound the closed
#' category), so that a verdict holds those thresholds and not the
#' placed ones.
#'
#' @noRd
mixture_ord_degeneracy <- function(fit, resp) {
  rspec <- fit$spec$responses[[resp]]
  fam <- rspec$family
  mx <- fam[["mix"]][["ord"]]
  dp <- with_cs_offsets(fit, rspec, eval_dpars(fit))[[resp]]
  lpi <- fam[["mix"]][["log_pi"]](dp)
  av <- fit$frame[["aterm_values"]][[resp]]
  ex <- fit_extras(fit, resp)
  y <- fit$frame[["y"]][[resp]]
  n_all <- length(y)
  wts <- rep(as.numeric(av[["weights"]] %||% 1), length.out = n_all)
  # per unit of mean weight: the sharpening cut is an absolute change in
  # log-likelihood, and constant weights rescale it without moving the
  # fit (weights 1/n warned on 20 of 20 fits, 11 of them sound; weights
  # 0.1 on none)
  wts <- wts / mean(wts)
  # the weighted mixture log-likelihood at dpars `d`, as the objective
  # sums it
  ll_at <- function(d) {
    lp_k <- fam[["mix"]][["log_pi"]](d)
    L <- vapply(seq_len(mx$K), function(k) {
      rep(as.numeric(lp_k[[k]]), length.out = n_all) +
        as.numeric(fam[["mix"]][["comp_lpdf"]](y, d, av, k, ex))
    }, numeric(n_all))
    m <- apply(L, 1L, max)
    sum(wts * (m + log(rowSums(exp(L - m)))))
  }
  ll0 <- ll_at(dp)
  out <- NULL
  ends <- list()
  for (k in seq_len(mx$K)) {
    lp <- fit$frame[["linpreds"]][[linpred_key(resp, paste0("mu", k))]]
    ob <- ord_lp_block(fit$frame, fit$spec, lp)
    tau <- as.numeric(ord_threshold_values(ob$fam,
                                           fit$estimates[[ob$comp]]))
    eta <- as.numeric(dp[[paste0("mu", k)]])
    n <- length(eta)
    disc <- rep(as.numeric(dp[[paste0("disc", k)]] %||% 1), length.out = n)
    cs <- dp[[cs_slot(paste0("mu", k))]]
    th <- ob$fam[["thres"]]
    lay <- thres_layout(th[["nthres"]] %||% length(tau))
    gi <- if (isTRUE(th[["grouped"]])) as.integer(av[["thres_gr"]]) else
      rep(1L, n)
    reach <- 0
    near <- 0
    collapsed <- FALSE
    closed <- Inf
    closed_row <- NA_integer_
    # the thresholds each ending names, by position in tau
    end_far <- integer(0)
    end_coll <- integer(0)
    end_closed <- integer(0)
    # a threshold that bounds only categories no row takes (thres(x = )
    # above the data) runs off whatever the component does, and
    # thres_fit_check() already says so: it is left out here, or every
    # such fit would be called degenerate (reach 2.2e7 on the "thres(x
    # = ) above the data" test's fit)
    unident <- th[["unident"]] %||% integer(0)
    for (g in seq_len(lay$G)) {
      jg <- lay$start[g]:lay$end[g]
      keep <- !jg %in% unident
      tg <- tau[jg]
      # the same double up to rounding: a twin of the same likelihood
      # 1e-15 apart passed where the tied point warned (cum_cum,
      # seed 5)
      tie <- if (ob$ordered && length(tg) > 1L) {
        which(diff(tg) <= 8 * .Machine$double.eps * pmax(1, abs(tg[-1L])) &
                keep[-1L] & keep[-length(keep)])
      }
      if (length(tie)) {
        collapsed <- TRUE
        end_coll <- c(end_coll, jg[c(tie, tie + 1L)])
      }
      r <- which(gi == g)
      if (!length(r) || !any(keep)) next
      M <- matrix(tg, length(r), length(tg), byrow = TRUE) - eta[r]
      if (!is.null(cs)) M <- M - cs[r, seq_along(tg), drop = FALSE]
      if (ob$ordered && !is.null(cs) && length(tg) > 1L) {
        # the width of each row's own category, between the two
        # thresholds that cs() moves row by row
        own <- y[r]
        mid <- which(own >= 2 & own <= length(tg))
        if (length(mid)) {
          gap <- disc[r[mid]] * (M[cbind(mid, own[mid])] -
                                   M[cbind(mid, own[mid] - 1L)])
          if (any(!is.na(gap)) && min(gap, na.rm = TRUE) < closed) {
            closed <- min(gap, na.rm = TRUE)
            closed_row <- r[mid][which.min(gap)]
            oc <- own[mid][which.min(gap)]
            end_closed <- jg[c(oc - 1L, oc)]
          }
        }
      }
      A <- abs(disc[r] * M[, keep, drop = FALSE])
      reach <- max(reach, A, na.rm = TRUE)
      # an all-NaN column has no closest row, and min() of nothing
      # warns
      nj <- vapply(seq_len(ncol(A)), function(j) {
        v <- A[, j][!is.na(A[, j])]
        if (length(v)) min(v) else 0
      }, 0)
      near <- max(near, nj)
      end_far <- c(end_far, jg[keep][nj > 50])
    }
    # every latent distance of the component doubled at once
    d2 <- dp
    dk <- paste0("disc", k)
    d2[[dk]] <- 2 * (dp[[dk]] %||% 1)
    sh <- ll_at(d2) - ll0
    # With cs() each threshold has a slope of its own, and one of them
    # can be a step function while the rest are placed: sratio's third
    # step on the gated brms test's y ~ cs(x), slope -2607 with a
    # standard error of 4e5, where doubling the whole component costs
    # 2.2. Each threshold's distances
    # are doubled alone through the cs slot, tau_j - cs'_ij - eta_i =
    # 2 (tau_j - cs_ij - eta_i).
    if (!is.null(cs) && lay$G == 1L) {
      sh <- c(sh, vapply(seq_len(ncol(cs)), function(j) {
        d3 <- dp
        cs3 <- cs
        cs3[, j] <- 2 * cs[, j] + eta - tau[j]
        d3[[cs_slot(paste0("mu", k))]] <- cs3
        ll_at(d3) - ll0
      }, 0))
    }
    sh <- sh[is.finite(sh)]
    sharpen <- if (length(sh)) max(sh) else NA_real_
    # the largest probability any row gives each category, and the
    # smallest of those over the categories: a category the component
    # no longer uses
    codes <- ord_code0(fam) + seq_len(ordinal_ncat(fit, resp)) - 1L
    # a component at the boundary can give NaN on every row for a
    # category, and max() of nothing warns, which
    # a fit-end check must not
    cover <- vapply(codes, function(cd) {
      v <- exp(fam[["mix"]][["comp_lpdf"]](rep.int(cd, n), dp, av, k, ex))
      v <- v[!is.na(v)]
      if (length(v)) max(v) else NA_real_
    }, 0)
    cover <- if (all(is.na(cover))) NA_real_ else min(cover, na.rm = TRUE)
    out <- rbind(out, data.frame(component = k, reach = reach,
                                 collapsed = collapsed, sharpen = sharpen,
                                 near = near, cover = cover,
                                 closed = closed, closed_row = closed_row,
                                 weight = mean(exp(rep(lpi[[k]],
                                                       length.out = n)))))
    ends[[k]] <- list(far = unique(end_far), collapsed = unique(end_coll),
                      closed = end_closed)
  }
  attr(out, "ends") <- ends
  out
}

#' The two fitting options every mixture-type family refuses, in its own
#' name.
#'
#' A mixture likelihood is invariant to permuting its components, so the
#' location coefficients enter a multimodal objective. Both `REML` and
#' `profile = TRUE` integrate those coefficients out with a Laplace
#' approximation about a single inner mode, which is not defined here:
#' the inner Newton solve walks between the component modes and the fit
#' either dies at "NA/NaN gradient evaluation" or reports an optimum
#' with a gradient near 1e9. Quadrature is unaffected, because it
#' marginalizes the random effects, not the coefficients.
#'
#' `what` is the family as the sentence should name it. These used to be
#' one message listing every mixture-type family, raised from one gate
#' in fit.R that knew all three by name; each family states its own now.
#'
#' @rdname frmtmb-extension-api
#' @export
mixture_multimodal_refusals <- function(what) {
  list(
    reml = paste0(
      "REML = TRUE cannot be combined with ", what, ": the mixture ",
      "likelihood is multimodal in the fixed effects REML integrates ",
      "out, so the restricted likelihood is not defined. Use ",
      "REML = FALSE"),
    profile = paste0(
      "frmtmb_control(profile = TRUE) cannot be combined with ", what,
      ": profiling moves the fixed effects into the inner Laplace ",
      "problem, and the mixture likelihood is multimodal in them. Use ",
      "profile = FALSE")
  )
}

#' The structured-family protocol for a group-level (latent-class)
#' mixture: `mixture(groups = ~g)`.
#'
#' This is the protocol's reference implementation, and it is short on
#' purpose. Only the likelihood, the grouping data it reads and the draw
#' are not rowwise. Everything else about a mixture IS rowwise - its
#' per-row mean is the mixing-weighted mean of the component means, one
#' row at a time - so the four capability flags that depend on that mean
#' are the ones it opts into, `fitted_mean` stays `NULL`, and the core
#' keeps using the family's own `post$mean_fn`.
#'
#' @noRd
mixture_structure <- function(mx) {
  force(mx)
  frmtmb_structure(
    frame_vars = function(fam) list(fam[["mix_groups"]][[2L]]),
    check_spec = mixture_check_spec,
    frame_block = mixture_frame_block,
    unit = "a group-level mixture (mixture(groups = ))",
    loglik = function(y, dpars, aterms, weights, block, extra) {
      lps_pi <- mx[["log_pi"]](dpars)
      total <- NULL
      for (k in seq_len(mx[["K"]])) {
        ll_k <- mx[["comp_lpdf"]](y, dpars, aterms, k)
        g_k <- as.vector(block[["Gt"]] %*% (weights * ll_k)) +
          lps_pi[[k]][block[["first"]]]
        total <- if (is.null(total)) g_k else {
          RTMB::logspace_add(total, g_k)
        }
      }
      sum(total)
    },
    latent_probs = function(fit, block) mixture_posterior(fit),
    sim_ctx = mixture_sim_groups,
    # The four the doc names are the four that follow from the per-row
    # mean being rowwise. Most of the rest are TRUE not because a
    # group-level mixture can do them but because something ELSE
    # already refuses them in words of its own, and a flag here would
    # only shadow the better message: the missing CDF states cens(),
    # trunc() and mi(). `osa` is the one refusal with no better home:
    # the group branch of the objective registers no observation
    # vector, so there is nothing to step through. `cluster_robust` is
    # allowed and then checked, because the sandwich needs every
    # mixture group to sit inside one cluster rather than needing no
    # groups at all.
    # multivariate = FALSE states what mixture_check_spec() enforces
    # upstream (a latent class belongs to the group; a second response
    # would need a joint class process): the flag must not promise what
    # a future consumer of it would then wrongly allow
    supports = structure_supports_all(reml = FALSE, profile = FALSE,
                                      osa = FALSE, multivariate = FALSE),
    refusals = mixture_multimodal_refusals("a mixture() family")
  )
}

#' The model shape a group-level mixture cannot carry: a latent class
#' belongs to the GROUP, and a second response would need a joint class
#' process across responses.
#'
#' `cens()`, `trunc()` and `mi()` are refused too, but not here. A
#' mixture density carries no CDF, so the generic addition-term guard
#' refuses the first two by naming the missing CDF, and `mi()` by naming
#' the families it needs - and those are the messages a user actually
#' meets, because a `check_spec` runs BEFORE those guards and a
#' duplicate refusal here would only shadow the more specific one.
#'
#' @noRd
mixture_check_spec <- function(resp, spec, av) {
  if (length(spec$responses) > 1L || spec$rescor) {
    frm_stop("Group-level mixtures support univariate models",
             call. = FALSE)
  }
  invisible(NULL)
}

#' The group incidence matrix and the row indices a group-level mixture
#' folds its per-observation densities over. All data, resolved once.
#'
#' @noRd
mixture_frame_block <- function(resp, spec, av, mf, y, n) {
  gv <- factor(eval(resp$family[["mix_groups"]][[2L]], mf,
                    resp$formula_env))
  G <- Matrix::sparseMatrix(i = seq_len(n), j = as.integer(gv),
                            x = 1, dims = c(n, nlevels(gv)))
  list(G = G, Gt = Matrix::t(G), first = match(levels(gv), gv),
       gindex = as.integer(gv), levels = levels(gv))
}

#' A group-level mixture draw: one class per group from the group's own
#' mixing weights, then each row from its group's component. The rowwise
#' `sim` cannot express this - it would resample the class per row and
#' wash the grouping out - which is why `groups =` installs this
#' instead.
#'
#' @noRd
mixture_sim_groups <- function(ctx) {
  mg <- ctx[["block"]]
  fam <- ctx[["family"]]
  mx <- fam[["mix"]]
  if (is.null(mg)) {
    frm_stop("mixture(groups =) simulated without the group structure: the ",
             "frame carries no latent-class grouping for response '",
             ctx[["resp"]], "'. Rebuild the model frame from the same ",
             "formula and data", call. = FALSE)
  }
  n <- ctx[["n"]]
  dp <- ctx[["dpars"]]
  av <- ctx[["aterms"]]
  K <- mx[["K"]]
  lps <- mx[["log_pi"]](dp)
  Pg <- vapply(lps, function(l) {
    exp(rep(l, length.out = n)[mg[["first"]]])
  }, numeric(length(mg[["first"]])))
  kg <- vapply(seq_len(nrow(Pg)), function(g_) {
    sample.int(K, 1L, prob = Pg[g_, ])
  }, integer(1))
  kk <- kg[mg[["gindex"]]]
  ys <- numeric(n)
  for (k in seq_len(K)) {
    idx <- which(kk == k)
    if (!length(idx)) next
    dk <- lapply(mx[["comp_dpars"]](dp, k), function(v) {
      rep(v, length.out = n)[idx]
    })
    # the class rows' own terms, not the first length(idx) of the data
    ys[idx] <- mx[["comp_sim"]](dk, subset_obs(av, idx, n), length(idx), k)
  }
  ys
}

#' Posterior class probabilities of a mixture fit
#'
#' For an ordinary [mixture()] fit, and for a fit of any family that
#' implements the same component interface, such as frmtmb.latent's
#' `mixture_mvn()` and `lca()`, one row per observation; for a
#' group-level mixture (`groups = ~g`), one row per group. The
#' interface is specified under "The mixture component interface" in
#' [frmtmb-extension-api].
#'
#' @param fit A `frmtmb_fit` with a mixture family.
#' @return A matrix of class probabilities (rows sum to one).
#' @examples
#' set.seed(3)
#' dd <- data.frame(y = c(rnorm(80, 0, 1), rnorm(80, 5, 1)))
#' fit <- frm(bf(y ~ 1) + mixture(gaussian(), gaussian()), data = dd)
#'
#' p <- mixture_probs(fit)
#' head(p)
#' rowSums(p)[1:3]                    # rows sum to one
#'
#' # the hard assignment, and how well it recovers the truth
#' cl <- max.col(p)
#' table(cl, truth = rep(1:2, each = 80))
#' @export
mixture_probs <- function(fit) {
  rspec <- single_response(fit, "mixture_probs()")
  if (is.null(rspec$family[["mix"]])) {
    frm_stop("mixture_probs() needs a mixture() family fit", call. = FALSE)
  }
  latent_probs(fit)
}

#' The posterior class probabilities of any family implementing the
#' `fam$mix` component interface: `mixture()`, and frmtmb.latent's
#' `mixture_mvn()` and `lca()`. This is the structures' `latent_probs`
#' slot for all three, and `mixture_probs()` and `lca_probs()` reach it
#' through the `latent_probs()` generic.
#'
#' @rdname frmtmb-extension-api
#' @export
mixture_posterior <- function(fit) {
  rspec <- single_response(fit, "mixture_probs()")
  fam <- rspec$family
  dp <- eval_dpars(fit)[[rspec$resp_name]]
  av <- fit$frame[["aterm_values"]][[rspec$resp_name]]
  yv <- fit$frame[["y"]][[rspec$resp_name]]
  lps_pi <- fam[["mix"]]$log_pi(dp)
  K <- fam[["mix"]]$K
  # the group incidence of a group-level mixture, or NULL for a rowwise
  # one, where the posterior is per observation
  mg <- frame_block_of(fit$frame, rspec$resp_name)
  w <- av[["weights"]] %||% 1
  # a matrix response has one density per ROW, so NROW, not length;
  # a family's own parameters (class covariances, thresholds) live in
  # the extra parameters
  ex <- if (!is.null(fam[["extra_pars"]])) {
    fit$estimates[fit$frame[["extra_names"]]]
  }
  M <- vapply(seq_len(K), function(k) {
    ll_k <- if (is.null(ex)) {
      fam[["mix"]]$comp_lpdf(yv, dp, av, k)
    } else {
      fam[["mix"]]$comp_lpdf(yv, dp, av, k, ex)
    }
    if (!is.null(mg)) {
      as.vector(Matrix::t(mg$G) %*% (w * ll_k)) + lps_pi[[k]][mg$first]
    } else {
      ll_k + rep(lps_pi[[k]], length.out = length(ll_k))
    }
  }, numeric(if (!is.null(mg)) length(mg$first) else NROW(yv)))
  P <- exp(M - apply(M, 1, max))
  P <- P / rowSums(P)
  rownames(P) <- if (!is.null(mg)) mg$levels
  colnames(P) <- paste0("class", seq_len(K))
  P
}

#' von Mises family for a circular response in `(-pi, pi]`, dpars `mu`
#' (the mean direction, through the tan-half link) and `kappa` (the
#' concentration, log link). brms's parameterization exactly.
#'
#' The density needs `log I0(kappa)`, the modified Bessel function of the
#' first kind of order zero. `base::besselI()` is not AD-safe, but RTMB
#' carries its own `besselI` method for advectors, and `RTMBdist::dvm()`
#' already uses it in the exponentially scaled form
#' (`log I0(k) = log besselI(k, 0, expon.scaled = TRUE) + k`), which is
#' what keeps a large concentration from overflowing. So the whole
#' density, and its exact derivative, come off the tape with no series
#' approximation of our own.
#'
#' @noRd
fam_von_mises <- function(link = "tan_half", link_kappa = "log") {
  lk_kappa <- dpar_link(link_kappa, "kappa", "von_mises", dpar_links_positive)
  frmtmb_family(
    "von_mises",
    accepts_aterms = c("weights", "cens", "trunc", "mi"),
    mi_chart = "circle",
    dpars = c("mu", "kappa"),
    links = list(mu = mu_link(link, "von_mises"), kappa = lk_kappa),
    lpdf = function(y, dpars, aterms) {
      RTMBdist::dvm(y, dpars[["mu"]], dpars[["kappa"]], log = TRUE)
    },
    # Stan's and brms's convention: F(y) = P(-pi <= Y <= y) on the
    # response's own interval, wherever the mean direction is
    cdf_log = function(q, dpars, aterms) {
      von_mises_cdf_log(q, dpars[["mu"]], dpars[["kappa"]])
    },
    valid_y = function(y, aterms) {
      if (any(y < -pi) || any(y > pi)) {
        frm_stop("von_mises: response must be angles in radians on ",
                 "(-pi, pi]; wrap the response first, for example ",
                 "atan2(sin(y), cos(y))", call. = FALSE)
      }
    },
    init_dpars = list(
      # the resultant vector's direction and length: the circular
      # analogues of the mean and (through Fisher's approximation of
      # A(kappa) = I1/I0) the precision
      mu = function(y, aterms) atan2(mean(sin(y)), mean(cos(y))),
      kappa = function(y, aterms) {
        rbar <- sqrt(mean(sin(y))^2 + mean(cos(y))^2)
        rbar <- min(max(rbar, 0.02), 0.99)
        if (rbar < 0.53) {
          2 * rbar + rbar^3 + 5 * rbar^5 / 6
        } else if (rbar < 0.85) {
          -0.4 + 1.39 * rbar + 0.43 / (1 - rbar)
        } else {
          1 / (rbar^3 - 4 * rbar^2 + 3 * rbar)
        }
      }
    ),
    type = "continuous",
    post = list(
      # the mean DIRECTION, which is what brms's posterior_epred()
      # reports for this family; a circular response has no mean in the
      # arithmetic sense
      mean_fn = function(dpars, aterms) dpars[["mu"]],
      # the circular variance 1 - A(kappa), on (0, 1)
      var_fn = function(dpars, aterms) {
        k <- dpars[["kappa"]]
        1 - besselI(k, 1, expon.scaled = TRUE) /
          besselI(k, 0, expon.scaled = TRUE)
      }
    ),
    sim = function(dpars, aterms, n) {
      rvon_mises(n, rep(dpars[["mu"]], length.out = n),
                 rep(dpars[["kappa"]], length.out = n))
    }
  )
}

#' von Mises draws with a per-row mean direction and concentration, by
#' Best and Fisher's (1979) wrapped-Cauchy rejection scheme. `RTMBdist`
#' ships `rvm()`, but it takes scalar parameters only, and a
#' distributional fit (or `dharma_residuals()`, which draws hundreds of
#' replicates) needs one draw per row of a varying `kappa`. Rejection
#' runs vectorized over the rows still outstanding.
#'
#' @noRd
rvon_mises <- function(n, mu, kappa) {
  mu <- rep(mu, length.out = n)
  kappa <- rep(kappa, length.out = n)
  out <- numeric(n)
  # kappa near zero is the uniform distribution on the circle, and the
  # rejection constants below divide by it
  flat <- kappa < 1e-8
  if (any(flat)) out[flat] <- stats::runif(sum(flat), -pi, pi)
  todo <- which(!flat)
  if (!length(todo)) return(out)
  k <- kappa[todo]
  a <- 1 + sqrt(1 + 4 * k^2)
  b <- (a - sqrt(2 * a)) / (2 * k)
  r <- (1 + b^2) / (2 * b)
  left <- seq_along(todo)
  it <- 0L
  while (length(left)) {
    it <- it + 1L
    if (it > 1000L) {
      frm_stop("von Mises simulation did not converge for ", length(left),
               " of ", n, " rows", call. = FALSE)
    }
    m <- length(left)
    z <- cos(pi * stats::runif(m))
    f <- (1 + r[left] * z) / (r[left] + z)
    c_ <- k[left] * (r[left] - f)
    u2 <- stats::runif(m)
    ok <- c_ * (2 - c_) - u2 > 0 | log(c_ / u2) + 1 - c_ >= 0
    if (any(ok)) {
      idx <- left[ok]
      sgn <- sign(stats::runif(sum(ok)) - 0.5)
      out[todo[idx]] <- mu[todo[idx]] + sgn * acos(pmin(pmax(f[ok], -1), 1))
    }
    left <- left[!ok]
  }
  # back onto (-pi, pi], the support the family declares
  (out + pi) %% (2 * pi) - pi
}

# --- categorical (nominal) responses ---------------------------------

#' Multinomial-logit log-density over a CATEGORY INDEX response `1..K`.
#' `eta` is the list of linear predictors of the categories at positions
#' `pred`, in category order. With a reference category (`pred` shorter
#' than `K`) that category's predictor is the pinned 0; with none (brms's
#' `refcat = NA`) every category has one. The shared code is factored
#' out so the taped path (`ord_cat_sel`, which needs no comparison
#' operators) and the data path agree term for term.
#'
#' @noRd
cat_logit_lpdf <- function(y, eta, K, sel = NULL, pred = seq_len(K)[-1L]) {
  if (is.null(sel)) sel <- lapply(seq_len(K), function(k) {
    as.numeric(y == k)
  })
  # the denominator accumulates in LOG space from the reference
  # category's implicit zero, so a wide predictor cannot overflow it;
  # summing exp(eta_j) first loses the model at eta = 709
  has_ref <- length(pred) < K
  lden <- if (has_ref) 0 * eta[[1L]] else eta[[1L]]
  num <- 0
  for (j in seq_along(pred)) {
    if (has_ref || j > 1L) lden <- RTMB::logspace_add(lden, eta[[j]])
    num <- num + sel[[pred[j]]] * eta[[j]]
  }
  num - lden
}

#' The positions of the categories that carry a linear predictor, for a
#' categorical or multinomial family: every category but the reference,
#' or all of them under `refcat = NA`. A family built without the field
#' (an extension's) has category 1 as its reference.
#'
#' @noRd
cat_pred_pos <- function(fam, n_pred = length(fam[["primary_dpars"]])) {
  fam[["cat_pred"]] %||% (seq_len(n_pred) + 1L)
}

#' The number of categories of a categorical or multinomial family.
#'
#' @noRd
cat_ncat <- function(fam, n_pred = length(fam[["primary_dpars"]])) {
  fam[["cat_K"]] %||% (n_pred + 1L)
}

#' The reference position and predicted positions of a categorical or
#' multinomial family over the categories `cats`, from a checked
#' `refcat`: brms's rule, `NULL` is the first category, a name must be
#' one of `cats`, and `NA` predicts every category.
#'
#' @noRd
cat_ref_info <- function(cats, refcat) {
  ref <- simplex_refcat(refcat, cats)
  K <- length(cats)
  pred <- if (is.na(ref)) seq_len(K) else seq_len(K)[-ref]
  list(ref = ref, pred = pred,
       dpars = simplex_dpar_names("mu", cats[pred]))
}

#' Categorical (nominal) family over a `1..K` category index. One linear
#' predictor per category but the reference (`refcat`, the first by
#' default; `NA` for none), all receiving the main model formula unless
#' overridden.
#'
#' `cats` are the category labels in code order. `levels` is what the
#' frame reads them back as: the labels when the levels are known, and
#' `NULL` when only `K` is (then `cats` is `1..K` and the dpars are the
#' positional `mu2 ... muK`). The dpar names are brms's,
#' `make_stan_names(paste0("mu", cat))` over the predicted categories.
#'
#' @noRd
fam_categorical_impl <- function(cats, refcat = NULL, link = "logit",
                                 levels = cats) {
  categorical_link_check(link)
  K <- length(cats)
  ri <- cat_ref_info(cats, refcat)
  dpar_names <- ri$dpars
  pred <- ri$pred
  fam <- frmtmb_family(
    "categorical",
    accepts_aterms = "weights",
    dpars = dpar_names,
    links = stats::setNames(rep(list("identity"), length(pred)), dpar_names),
    lpdf = function(y, dpars, aterms) {
      eta <- lapply(dpar_names, function(nm) dpars[[nm]])
      ov <- osa_unwrap(y)
      if (!is.null(ov)) {
        # the response is on the tape: pick the category arithmetically
        return(cat_logit_lpdf(NULL, eta, K, sel = ord_cat_sel(ov$y, K),
                              pred = pred) * ov$keep)
      }
      cat_logit_lpdf(y, eta, K, pred = pred)
    },
    valid_y = function(y, aterms) {
      if (any(y < 1) || any(y > K) || any(y != round(y))) {
        frm_stop("categorical: response must be a factor with ", K,
                 " levels, or integer category codes 1..", K, call. = FALSE)
      }
      if (length(unique(y)) < 2) {
        frm_stop("categorical: the response takes only one value; there is ",
                 "nothing to model", call. = FALSE)
      }
    },
    type = "categorical",
    sim = function(dpars, aterms, n) {
      E <- matrix(0, n, K)
      for (j in seq_along(pred)) {
        E[, pred[j]] <- rep(dpars[[dpar_names[j]]], length.out = n)
      }
      P <- exp(E - apply(E, 1L, max))
      P <- P / rowSums(P)
      cp <- t(apply(P, 1L, cumsum))
      if (n == 1L) cp <- matrix(cp, 1L, K)
      pmin(1L + rowSums(cp < stats::runif(n)), K)
    },
    primary_dpars = dpar_names
  )
  fam[["cat_levels"]] <- levels
  fam[["cat_K"]] <- K
  fam[["cat_pred"]] <- pred
  fam[["refcat"]] <- if (is.na(ri$ref)) NA_character_ else cats[ri$ref]
  # the same model with a reference category, whose parameters are the
  # degrees of freedom of this one's likelihood (loglik_df())
  if (is.na(ri$ref)) {
    fam[["refcat_first"]] <- function() {
      fam_categorical_impl(cats, NULL, link, levels)
    }
  }
  fam
}

#' Refuse any categorical link but the logit, in brms's words.
#'
#' @noRd
categorical_link_check <- function(link) {
  if (identical(link, "logit")) return(invisible(NULL))
  shown <- if (is.character(link) && length(link) == 1L) link else {
    arg_desc(link)
  }
  frm_stop("'", shown, "' is not a supported link for family ",
           "'categorical'. Supported links are: 'logit'. categorical() ",
           "takes the 'logit' link only, the multinomial logit its ",
           "category probabilities are defined by", call. = FALSE)
}

#' Placeholder returned by a bare `categorical()`: the category count is
#' a property of the data, and the formula grammar is resolved before any
#' data arrives, so `frm()` swaps this for the real family through
#' `resolve_deferred_families()` once it can see the response. It carries
#' one `mu` so a spec built from it is still well formed; anything that
#' reaches the likelihood with it in place says so.
#'
#' @noRd
fam_categorical_deferred <- function(link = "logit", refcat = NULL) {
  # checked here and not only once the levels are known: the levels come
  # from the data, and a data problem would otherwise mask the bad link
  categorical_link_check(link)
  refcat <- check_simplex_refcat(refcat, "categorical", allow_na = TRUE)
  fam <- frmtmb_family(
    "categorical",
    accepts_aterms = "weights",
    dpars = "mu",
    links = list(mu = "identity"),
    lpdf = function(y, dpars, aterms) {
      frm_stop("categorical(): the response categories were never resolved. ",
               "They are read from the data by frm(); on another entry point ",
               "name them, categorical(levels = c(\"a\", \"b\", \"c\")) or ",
               "categorical(K = 3)", call. = FALSE)
    },
    type = "categorical"
  )
  fam[["defer"]] <- function(formula, data) {
    lv <- categorical_levels(formula, data)
    fam_categorical_impl(lv, refcat, link = link)
  }
  fam[["refcat"]] <- refcat
  fam
}

#' The response's category levels, for the deferred `categorical()`. The
#' response expression is evaluated against the data with the addition
#' terms stripped; a character response becomes a factor here, and says
#' which order it took.
#'
#' @noRd
categorical_levels <- function(formula, data) {
  ri <- parse_response(formula)
  y <- tryCatch(eval(ri$resp, data, environment(formula) %||% globalenv()),
                error = function(e) NULL)
  if (is.null(y)) {
    frm_stop("categorical(): the response '", deparse1(ri$resp),
             "' could not be evaluated on the data to find its categories. ",
             "Name them instead: categorical(levels = c(\"a\", \"b\"))",
             call. = FALSE)
  }
  lv <- categorical_y_levels(y, deparse1(ri$resp))
  if (length(lv) < 2L) {
    frm_stop("categorical(): the response '", deparse1(ri$resp),
             "' has fewer than two categories", call. = FALSE)
  }
  lv
}

#' The category labels of a categorical response, in the order that fixes
#' the reference category and the dpar names. A character vector is
#' coerced with a message naming the order it took, because that order is
#' the model; a factor keeps its own levels but the ones no row takes;
#' numeric codes are read in numeric order, as brms reads them.
#'
#' @noRd
categorical_y_levels <- function(y, label) {
  if (is.character(y) || is.logical(y)) {
    lv <- levels(factor(y))
    frm_message("Categorical response '", label, "' is a ",
                if (is.logical(y)) "logical" else "character",
                " vector; it is read as a factor with levels ",
                paste(lv, collapse = ", "), " and '", lv[1L],
                "' as the reference category. Set the order with factor() ",
                "if that is not what you want.")
    return(lv)
  }
  # a level no row takes is no category, as in brms (its ncat counts the
  # observed ones); kept, it was a category with no data, whose
  # coefficients the likelihood pushes to minus infinity
  if (is.factor(y)) return(levels(droplevels(y)))
  # Numeric codes are categories too, in numeric order, as brms reads
  # them: 11:20 is ten categories with 11 the reference. This returned
  # NULL once, and the caller then claimed "fewer than two categories"
  # of a response that had ten.
  if (is.numeric(y) && !is.matrix(y)) return(levels(factor(y)))
  NULL
}

#' Swap every deferred family of a bform for the concrete one its data
#' implies. Called by `frm()` before parsing, so a per-category dpar
#' formula (`bf(y ~ x, mub ~ z)`) reaches the parser with the dpar
#' already in the family's vocabulary.
#'
#' @noRd
resolve_deferred_families <- function(bform, data) {
  if (is.null(data)) return(bform)
  one <- function(f) {
    if (is.null(f$family) || is.null(f$family[["defer"]])) return(f)
    f$family <- f$family[["defer"]](f$formula, data)
    f
  }
  if (inherits(bform, "frmtmb_mvformula")) {
    bform$forms <- lapply(bform$forms, one)
  } else {
    bform <- one(bform)
  }
  bform
}

#' Carry a frame's finalized responses back into the spec beside it.
#'
#' A family with a `family_finalize` slot is not itself until the
#' response has been seen: assembly is where it derives its links and
#' any slot it computes from the data. Every stage that keeps the spec
#' separately from the frame has to take the finalized copy, or it
#' reads the family as written rather than the one the likelihood
#' scores. Only responses whose family declares the slot are replaced;
#' the rest of the spec stays as parsed, which is what every stage has
#' always read. A bernoulli response's coding of its two values
#' (`bin_levels`) is carried the same way, because refits and newdata
#' are coded against it.
#'
#' @noRd
carry_finalized_responses <- function(spec, frame) {
  for (rn_ in names(spec$responses)) {
    fr_ <- frame[["spec"]]$responses[[rn_]]
    # the codes of a level-coded addition term, which newdata and
    # refits are read against (aterm_coerce())
    if (!is.null(fr_[["aterm_codes"]])) {
      spec$responses[[rn_]][["aterm_codes"]] <- fr_[["aterm_codes"]]
    }
    if (is.null(spec$responses[[rn_]]$family[["family_finalize"]])) {
      if (!is.null(fr_$family[["bin_levels"]])) {
        spec$responses[[rn_]]$family[["bin_levels"]] <-
          fr_$family[["bin_levels"]]
      }
      next
    }
    spec$responses[[rn_]] <- fr_
  }
  spec
}

#' The CDF slot's former name. It read as a log CDF beside `lccdf` and
#' `cdf_log`, while the slot returns probabilities.
#'
#' @noRd
old_cdf_slot <- "lcdf"

#' Refuse a family that stores its CDF under the slot's former name.
#'
#' Refused, not aliased: every reader looks only at `cdf`, so a family
#' that fills the old name would lose its CDF without a word, and cens()
#' and trunc() would then say the family has none. A list is checked
#' rather than only the class, because an extension can edit a family
#' after frmtmb_family() built it.
#'
#' @noRd
check_cdf_slot_name <- function(fam) {
  if (is.list(fam) && old_cdf_slot %in% names(fam)) {
    nm <- fam[["family"]]
    frm_stop("Family ", if (is.character(nm)) paste0("'", nm[1L], "' "),
             "stores its CDF in `", old_cdf_slot, "`, the slot's former ",
             "name. The slot is `cdf`, and it returns F(q) on the ",
             "probability scale: rename the element (or the argument of ",
             "frmtmb_family())", call. = FALSE,
             class = "frmtmb_cdf_slot_renamed",
             package = frm_family_package(fam))
  }
  invisible(fam)
}

#' Refuse what reaches frmtmb_family()'s `...`, which exists only to
#' name `cdf` to a caller who passes the slot's former name; any other
#' argument there is as unused as it always was.
#'
#' @noRd
refuse_family_dots <- function(...) {
  n <- ...length()
  if (!n) return(invisible())
  nms <- ...names() %||% character(n)
  nms[is.na(nms)] <- ""
  if (old_cdf_slot %in% nms) {
    frm_stop("frmtmb_family() has no argument `", old_cdf_slot, "`: the ",
             "CDF slot is `cdf`, and it returns F(q) on the probability ",
             "scale", call. = FALSE, class = "frmtmb_cdf_slot_renamed")
  }
  named <- nms[nzchar(nms)]
  k <- sum(!nzchar(nms))
  shown <- c(if (length(named)) paste0("`", named, "`"),
             if (k) paste0(k, " unnamed"))
  frm_stop("frmtmb_family(): unused argument", if (n > 1L) "s", ": ",
           paste(shown, collapse = ", "), call. = FALSE)
}

#' A family's CDF slot, read through the refusal of the former name.
#'
#' Every reader goes through this, not only the routes a family enters
#' by: a fit saved before the rename carries its family in the old
#' shape into post-fit methods that build no frame, and there a NULL
#' read as "no CDF" changes the method's answer without a word
#' (residuals(type = "osa") left the "cdf" route and gave NaN).
#'
#' @noRd
fam_cdf_slot <- function(fam) check_cdf_slot_name(fam)[["cdf"]]

#' Call a family's CDF (its `cdf` slot, which returns probabilities and
#' not their log), passing the family-level extra
#' parameters to the families that declare them. The baseline of
#' frmtmb.survival's
#' `cox()` lives there, so its survivor function needs them; every other
#' CDF keeps the three-argument contract.
#'
#' @noRd
fam_cdf <- function(fam, q, dpars, aterms, extra) {
  cdf <- fam_cdf_slot(fam)
  if (length(formals(cdf)) >= 4L) {
    cdf(q, dpars, aterms, extra)
  } else {
    cdf(q, dpars, aterms)
  }
}

#' Call a family's log survivor function, with the same extra-parameter
#' arity shim `fam_cdf()` carries.
#'
#' @noRd
fam_lccdf <- function(fam, q, dpars, aterms, extra) {
  if (length(formals(fam[["lccdf"]])) >= 4L) {
    fam[["lccdf"]](q, dpars, aterms, extra)
  } else {
    fam[["lccdf"]](q, dpars, aterms)
  }
}

#' Whether a family can score a RIGHT-censored row exactly, which it can
#' when it declares `lccdf`.
#'
#' @noRd
has_lccdf <- function(fam) !is.null(fam[["lccdf"]])

#' The families whose response is an `n x K` matrix of counts over
#' categories with a known number of trials per row: brms's
#' multinomial() and dirichlet_multinomial(). They share one
#' implementation, `fam_multinomial_impl()`, and every post-fit path
#' that reads such a response asks this rather than a family name.
#'
#' @noRd
multinomial_families <- c("multinomial", "dirichlet_multinomial")

#' @noRd
fam_is_multinomial <- function(fam) {
  isTRUE(fam[["family"]] %in% multinomial_families)
}

#' Matrix-response multinomial: y is an n x K count matrix over the
#' categories `cats` (its columns, in order). One linear predictor per
#' category but the reference (`refcat`, the first by default; `NA` for
#' none), all receiving the main model formula unless overridden, named
#' as brms names them, `make_stan_names(paste0("mu", cat))`.
#'
#' With `link_phi`, the same response under brms's dirichlet_multinomial:
#' the category probabilities of each row are Dirichlet with mean
#' `softmax(mu)` and precision `phi`, which brms's
#' `dirichlet_multinomial_logit2_lpmf()` writes as
#' `lgamma(phi) + lgamma(T + 1) - lgamma(T + phi) +
#' sum(lgamma(y + alpha) - lgamma(alpha) - lgamma(y + 1))`,
#' `alpha = phi softmax(mu)` and `T = sum(y)`. The mean is the
#' multinomial's; `phi -> Inf` is the multinomial.
#'
#' @noRd
fam_multinomial_impl <- function(cats, refcat = NULL, link = "logit",
                                 link_phi = NULL) {
  dm <- !is.null(link_phi)
  fname <- if (dm) "dirichlet_multinomial" else "multinomial"
  multinomial_link_check(link, fname)
  lk_phi <- if (dm) {
    dpar_link(link_phi, "phi", fname, dpar_links_positive)
  }
  K <- length(cats)
  ri <- cat_ref_info(cats, refcat)
  dpn <- ri$dpars
  pred <- ri$pred
  has_ref <- !is.na(ri$ref)
  # the category probabilities on doubles, the row maximum out before
  # exp(), for the mean and the Dirichlet draw
  probs <- function(dpars, n) {
    E <- matrix(0, n, K)
    for (j in seq_along(pred)) {
      E[, pred[j]] <- rep(as.numeric(dpars[[dpn[j]]]), length.out = n)
    }
    P <- exp(E - apply(E, 1L, max))
    P <- P / rowSums(P)
    colnames(P) <- cats
    P
  }
  lpdf_mn <- function(y, dpars, aterms) {
    # log-space denominator, as in cat_logit_lpdf(): a count response
    # multiplies it by the row total, so an overflow there is fatal
    lden <- if (has_ref) 0 * dpars[[dpn[1L]]] else dpars[[dpn[1L]]]
    for (k in if (has_ref) dpn else dpn[-1L]) {
      lden <- RTMB::logspace_add(lden, dpars[[k]])
    }
    nvec <- rowSums(y)
    ll <- -nvec * lden
    for (j in seq_along(dpn)) {
      ll <- ll + y[, pred[j]] * dpars[[dpn[j]]]
    }
    # multinomial coefficient: data-only
    ll + lgamma(nvec + 1) - rowSums(lgamma(y + 1))
  }
  lpdf_dm <- function(y, dpars, aterms) {
    lden <- if (has_ref) 0 * dpars[[dpn[1L]]] else dpars[[dpn[1L]]]
    for (k in if (has_ref) dpn else dpn[-1L]) {
      lden <- RTMB::logspace_add(lden, dpars[[k]])
    }
    phi <- dpars[["phi"]]
    # T is the row's own total, as in brms: trials() is checked against
    # it at assembly and is not read here
    nvec <- rowSums(y)
    # brms's lgamma(phi) - lgamma(T + phi) and lgamma(y + alpha) -
    # lgamma(alpha), each formed by lgamma_shift_diff(): the plain
    # differences lose the density as phi grows (2.5e-7 at phi = 1e8),
    # and phi grows without bound on data with
    # no overdispersion, where that loss is all the optimizer would see
    ll <- lgamma(nvec + 1) - rowSums(lgamma(y + 1)) -
      lgamma_shift_diff(phi, nvec)
    lphi <- log(phi)
    for (k in seq_len(K)) {
      j <- match(k, pred)
      # alpha_k from the log probability, so a category whose softmax
      # underflows on the probability scale still has a concentration
      lp <- if (is.na(j)) -lden else dpars[[dpn[j]]] - lden
      la <- lphi + lp
      a <- phi * exp(lp)
      # lgamma(y + a) - lgamma(a) through a + 1, as the shift from a + 1
      # less log1p(y / a), and log1p(y / a) = log(y + a) - log(a) from
      # log(a): once a underflows to 0, from a predictor gap of about
      # 745, the shift from a itself is -Inf where the density is an
      # ordinary number (-2136 at a gap of 1420).
      # A count of 0 adds 0.
      ly <- log(y[, k]) + 0 * la
      ll <- ll + lgamma_shift_diff(1 + a, y[, k]) -
        (RTMB::logspace_add(ly, la) - la)
    }
    ll
  }
  links <- stats::setNames(rep(list("identity"), length(pred)), dpn)
  init <- list()
  if (dm) {
    links <- c(links, list(phi = lk_phi))
    init[["phi"]] <- function(y, aterms) dm_phi_start(y)
  }
  fam <- frmtmb_family(
    fname,
    accepts_aterms = c("weights", "trials"),
    dpars = c(dpn, if (dm) "phi"),
    links = links,
    lpdf = if (dm) lpdf_dm else lpdf_mn,
    valid_y = function(y, aterms) {
      if (!is.matrix(y) || ncol(y) != K) {
        frm_stop(fname, "(): the response must be an n x ", K,
                 " count matrix, one column per category (",
                 paste(cats, collapse = ", "), ")", call. = FALSE)
      }
      if (any(y < 0) || any(y != round(y))) {
        frm_stop("Family '", fname, "' requires integer responses. The ",
                 "counts must be non-negative whole numbers", call. = FALSE)
      }
      tr <- aterms[["trials"]]
      if (!is.null(tr) && any(rowSums(y) != tr)) {
        frm_stop("Number of trials does not match the number of events. ",
                 fname, ": rowSums(response) must equal trials()",
                 call. = FALSE)
      }
    },
    init_dpars = init,
    type = "discrete",
    post = list(
      # brms's posterior_epred(): the expected count of each category,
      # its probability times the row's trials. phi does not enter it.
      mean_fn = function(dpars, aterms) {
        tr <- aterms[["trials"]]
        n <- max(length(tr), vapply(dpn, function(k) {
          length(dpars[[k]])
        }, 1L))
        probs(dpars, n) * rep(tr %||% 1, length.out = n)
      }
    ),
    sim = function(dpars, aterms, n) {
      size <- aterms[["trials"]]
      if (is.null(size)) {
        frm_stop("simulate(): a ", fname, " fit needs trials() to know ",
                 "how many draws each row gets", call. = FALSE)
      }
      if (dm) {
        # brms's posterior_predict_dirichlet_multinomial(): a Dirichlet
        # draw of the probabilities, then the multinomial
        P <- simplex_rdirichlet(
          probs(dpars, n) * rep(as.numeric(dpars[["phi"]]), length.out = n),
          cats)
      } else {
        # the row maximum out before exp(): the plain sum overflowed at a
        # predictor of 710 and every draw stopped in rmultinom() on NaN
        # probabilities
        P <- probs(dpars, n)
      }
      size <- rep(size, length.out = n)
      out <- matrix(0L, n, K)
      for (i in seq_len(n)) {
        out[i, ] <- stats::rmultinom(1L, size[i], P[i, ])
      }
      colnames(out) <- cats
      out
    },
    primary_dpars = dpn
  )
  fam[["cat_levels"]] <- cats
  fam[["cat_K"]] <- K
  fam[["cat_pred"]] <- pred
  fam[["refcat"]] <- if (has_ref) cats[ri$ref] else NA_character_
  # see fam_categorical_impl()
  if (!has_ref) {
    fam[["refcat_first"]] <- function() {
      fam_multinomial_impl(cats, NULL, link, link_phi)
    }
  }
  fam
}

#' A starting precision for dirichlet_multinomial(), by moments. With
#' the pooled category proportions `p`, the Pearson statistic per degree
#' of freedom estimates `(T + phi) / (1 + phi)`, the variance inflation
#' over the multinomial at `T` trials, which is solved for `phi`.
#' Without overdispersion the inflation is near one and the start is
#' large, near the multinomial.
#'
#' @noRd
dm_phi_start <- function(y) {
  y <- y[stats::complete.cases(y), , drop = FALSE]
  tr <- rowSums(y)
  y <- y[tr > 0, , drop = FALSE]
  tr <- tr[tr > 0]
  p <- colSums(y) / sum(y)
  ok <- p > 0
  df <- (nrow(y) - 1) * (sum(ok) - 1)
  if (!length(tr) || df < 1) return(10)
  ex <- outer(tr, p[ok])
  r <- sum((y[, ok, drop = FALSE] - ex)^2 / ex) / df
  tbar <- mean(tr)
  ph <- if (r > 1) (tbar - r) / (r - 1) else 1e3
  if (!is.finite(ph)) ph <- 10
  min(max(ph, 0.5), 1e3)
}

#' Refuse any multinomial link but the logit, in brms's words.
#'
#' @noRd
multinomial_link_check <- function(link, fname = "multinomial") {
  if (identical(link, "logit")) return(invisible(NULL))
  shown <- if (is.character(link) && length(link) == 1L) link else {
    arg_desc(link)
  }
  # multinomial(3) set K before brms's argument order was adopted
  hint <- if (grepl("^[0-9]+$", shown)) {
    paste0(". The link comes first, as in brms; a number of categories ",
           "is ", fname, "(K = ", shown, ")")
  } else ""
  frm_stop("'", shown, "' is not a supported link for family ",
           "'", fname, "'. Supported links are: 'logit'", hint,
           call. = FALSE)
}

#' Placeholder returned by a bare `multinomial()` or
#' `dirichlet_multinomial()`, as brms spells them: the categories are
#' the columns of the response matrix, which `frm()` reads through
#' `resolve_deferred_families()` once it can see the data.
#'
#' `links` carries `phi` for dirichlet_multinomial(), so the placeholder
#' answers brms's `$link_phi` before the categories are known.
#'
#' @noRd
fam_multinomial_deferred <- function(link = "logit", refcat = NULL,
                                     link_phi = NULL) {
  fname <- if (is.null(link_phi)) "multinomial" else "dirichlet_multinomial"
  multinomial_link_check(link, fname)
  refcat <- check_simplex_refcat(refcat, fname, allow_na = TRUE)
  # checked now and not only once the categories are known, so a bad link
  # is not masked by a data problem
  if (!is.null(link_phi)) {
    dpar_link(link_phi, "phi", fname, dpar_links_positive)
  }
  fam <- frmtmb_family(
    fname,
    accepts_aterms = c("weights", "trials"),
    dpars = c("mu", if (!is.null(link_phi)) "phi"),
    links = c(list(mu = "identity"),
              if (!is.null(link_phi)) list(phi = link_phi)),
    lpdf = function(y, dpars, aterms) {
      frm_stop(fname, "(): the response categories were never ",
               "resolved. They are read from the response matrix by frm(); ",
               "on another entry point give their number, ", fname,
               "(K = 3)", call. = FALSE)
    },
    type = "discrete"
  )
  fam[["defer"]] <- function(formula, data) {
    fam_multinomial_impl(multinomial_categories(formula, data, fname),
                         refcat, link, link_phi)
  }
  fam[["refcat"]] <- refcat
  fam
}

#' The registry's multinomial constructor, which `multinomial()`,
#' `brmsfamily()` and a brms family object reach.
#'
#' @noRd
fam_multinomial <- function(link = "logit", refcat = NULL, K = NULL) {
  multinomial_link_check(link)
  if (is.null(K)) return(fam_multinomial_deferred(link, refcat))
  refcat <- check_simplex_refcat(refcat, "multinomial", allow_na = TRUE)
  K <- check_ncat_arg(K, "multinomial")
  fam <- fam_multinomial_impl(as.character(seq_len(K)), refcat, link)
  # named response columns name the dpars, muy2 and not mu2, as brms
  # names them
  fam[["defer"]] <- k_defer(fam, K, function(formula, data) {
    cats <- tryCatch(multinomial_categories(formula, data),
                     error = function(e) NULL)
    if (length(cats) == K) fam_multinomial_impl(cats, refcat, link)
  })
  fam
}

#' The `defer` slot of a family built from `K =`: `resolve()` gives the
#' family the data's own category names, or `NULL` when the data have
#' another number of categories or none to read, and then the family
#' built from `K` stays, without the slot, so the frame's own check
#' reports the mismatch.
#'
#' @noRd
k_defer <- function(fam, K, resolve) {
  force(fam)
  force(K)
  function(formula, data) {
    out <- resolve(formula, data)
    if (is.null(out)) {
      fam[["defer"]] <- NULL
      return(fam)
    }
    out
  }
}

#' The registry's dirichlet_multinomial constructor, which
#' `dirichlet_multinomial()`, `brmsfamily()` and a brms family object
#' reach.
#'
#' @noRd
fam_dirichlet_multinomial <- function(link = "logit", link_phi = "log",
                                      refcat = NULL, K = NULL) {
  fname <- "dirichlet_multinomial"
  multinomial_link_check(link, fname)
  if (is.null(K)) return(fam_multinomial_deferred(link, refcat, link_phi))
  refcat <- check_simplex_refcat(refcat, fname, allow_na = TRUE)
  K <- check_ncat_arg(K, fname)
  fam <- fam_multinomial_impl(as.character(seq_len(K)), refcat, link,
                              link_phi)
  fam[["defer"]] <- k_defer(fam, K, function(formula, data) {
    cats <- tryCatch(multinomial_categories(formula, data, fname),
                     error = function(e) NULL)
    if (length(cats) == K) {
      fam_multinomial_impl(cats, refcat, link, link_phi)
    }
  })
  fam
}

#' The categories of a multinomial response: its column names, or `1..K`
#' when it has none, as brms's `extract_cat_names()` reads them.
#'
#' @noRd
multinomial_categories <- function(formula, data, fname = "multinomial") {
  ri <- parse_response(formula)
  y <- tryCatch(eval(ri$resp, data, environment(formula) %||% globalenv()),
                error = function(e) NULL)
  if (is.null(y)) {
    frm_stop(fname, "(): the response '", deparse1(ri$resp), "' could ",
             "not be evaluated on the data to find its categories. Give ",
             "their number instead: ", fname, "(K = 3)", call. = FALSE)
  }
  y <- as.matrix(y)
  cats <- colnames(y) %||% as.character(seq_len(ncol(y)))
  if (length(cats) < 2L) {
    frm_stop("At least 2 response categories are required. ", fname, "() ",
             "takes an n x K matrix of counts, as cbind(y1, y2, y3) or a ",
             "matrix column of the data; '", deparse1(ri$resp), "' has ",
             length(cats), " column", call. = FALSE)
  }
  cats
}

family_registry <- list(
  gaussian    = fam_gaussian,
  poisson     = fam_poisson,
  binomial    = fam_binomial,
  Gamma       = fam_Gamma,
  lognormal   = fam_lognormal,
  student     = fam_student,
  negbinomial = fam_negbinomial,
  nbinom2     = fam_negbinomial,
  # brms's sigma = 1 / shape spelling, which brms does not export either
  negbinomial2 = fam_negbinomial2,
  nbinom1     = fam_nbinom1,
  beta        = fam_beta,
  Beta        = fam_beta,
  tweedie     = fam_tweedie,
  compois     = fam_compois,
  com_poisson = fam_com_poisson,
  zero_inflated_poisson     = fam_zi_poisson,
  zero_inflated_negbinomial = fam_zi_negbinomial,
  hurdle_poisson            = fam_hurdle_poisson,
  hurdle_negbinomial        = fam_hurdle_negbinomial,
  multinomial               = fam_multinomial,
  dirichlet_multinomial     = fam_dirichlet_multinomial,
  cumulative                = fam_cumulative,
  hurdle_cumulative         = fam_hurdle_cumulative,
  beta_binomial             = fam_beta_binomial,
  zero_inflated_beta_binomial = fam_zi_beta_binomial,
  skew_normal               = fam_skew_normal,
  inverse.gaussian          = fam_inverse_gaussian,
  exgaussian                = fam_exgaussian,
  bernoulli                 = fam_bernoulli,
  geometric                 = fam_geometric,
  exponential               = fam_exponential,
  weibull                   = fam_weibull,
  shifted_lognormal         = fam_shifted_lognormal,
  hurdle_gamma              = fam_hurdle_gamma,
  hurdle_lognormal          = fam_hurdle_lognormal,
  zero_inflated_binomial    = fam_zi_binomial,
  zero_inflated_beta        = fam_zi_beta,
  zero_one_inflated_beta    = fam_zoi_beta,
  xbeta                     = fam_xbeta,
  # R/families-ordbeta.R
  ordbeta                   = fam_ordbeta,
  asym_laplace              = fam_asym_laplace,
  zero_inflated_asym_laplace = fam_zi_asym_laplace,
  huber                     = fam_huber,
  sratio                    = fam_sratio,
  cratio                    = fam_cratio,
  acat                      = fam_acat,
  von_mises                 = fam_von_mises,
  categorical               = fam_categorical_deferred,
  # the simplex families (R/families-simplex.R); dirichlet2 has no
  # constructor, as in brms, and is reached through brmsfamily()
  dirichlet                 = fam_dirichlet_deferred,
  dirichlet2                = fam_dirichlet2_deferred,
  logistic_normal           = fam_logistic_normal_deferred,
  # R/families-extreme.R
  frechet                   = fam_frechet,
  gen_extreme_value         = fam_gen_extreme_value,
  discrete_weibull          = fam_discrete_weibull,
  # R/families-quantile.R
  quantile_elf              = fam_quantile_elf
)

#' The tiers a family can declare (`frmtmb_family(tier =)`), from the
#' strongest statement about its maxima to none.
#'
#' @noRd
family_tier_levels <- c("T1", "T2", "T3", "U")

#' The tier of each core family, by its name: what is known about the
#' maxima of its likelihood (see "Scope" in `?frmtmb-certificate`). A
#' family not named here is "T2". "T3" names a likelihood with several
#' maxima in a model class (asym_laplace's quantile and scale models, the
#' skew normal's skewness, the extreme-value shapes) or as a rule (the
#' Student t's tails, a zero-inflation mixed with its base family's zeros,
#' a shift that runs to the smallest observation, the von Mises circle).
#' A [mixture()] states nothing: its components can trade places or
#' collapse, and the start check has no region for that limit yet.
#'
#' @noRd
family_tiers <- c(
  asym_laplace = "T3", zero_inflated_asym_laplace = "T3",
  skew_normal = "T3", frechet = "T3", gen_extreme_value = "T3",
  quantile_elf = "T3", student = "T3", zero_inflated_poisson = "T3",
  zero_inflated_negbinomial = "T3", zero_inflated_beta_binomial = "T3",
  zero_inflated_binomial = "T3", zero_inflated_beta = "T3",
  shifted_lognormal = "T3", von_mises = "T3")

#' The links at which a core family's generalized linear model has one
#' maximum by a theorem (the canonical links and the log-concave ones):
#' the family is "T1" at these links and "T2" at the others.
#'
#' @noRd
family_t1_links <- list(
  gaussian = "identity", lognormal = "identity", poisson = "log",
  binomial = c("logit", "probit", "cloglog"),
  bernoulli = c("logit", "probit", "cloglog"),
  exponential = "log", geometric = "log", multinomial = "logit",
  categorical = "logit", cumulative = c("logit", "probit", "cloglog"),
  sratio = c("logit", "probit", "cloglog"),
  cratio = c("logit", "probit", "cloglog"), acat = "logit",
  hurdle_poisson = "log")

#' The name of the link that family_t1_links reads. Not always the mu
#' entry of `links`: an ordinal family's mu is the identity on the
#' latent scale and the link reads the thresholds (`ord_link`), and the
#' categorical and multinomial families keep identity links on their
#' linear predictors because the softmax is in the density; both
#' constructors refuse any link but the logit.
#'
#' @noRd
family_mu_link_name <- function(fam) {
  ol <- fam[["ord_link", exact = TRUE]]
  if (!is.null(ol)) return(ol[["name"]])
  if (isTRUE(fam[["family"]] %in% c("categorical", "multinomial"))) {
    return("logit")
  }
  lk <- fam[["links"]] %||% list()
  dp <- intersect(c("mu", fam[["primary_dpars"]]), names(lk))
  if (length(dp)) lk[[dp[1L]]][["name"]] else if (length(lk)) {
    lk[[1L]][["name"]]
  }
}

# brms families that an extension package supplies rather than core,
# keyed by brms's name.
extension_family_homes <- c(
  wiener = "frmtmb.eam",
  cox = "frmtmb.survival"
)

# An unknown value errors and names the supported families.

#' Find a family constructor by name, under brms's spelling rules.
#'
#' brms lower-cases the name and reads `normal` as `gaussian`, `zi_` as
#' `zero_inflated_` and `hu_` as `hurdle_`, so `brmsfamily("zi_poisson")`
#' and `family = "Gamma"` both work there. The exact registry name is
#' tried first, so frmtmb's own spellings keep resolving as they did.
#'
#' @noRd
family_ctor <- function(name) {
  ctor <- family_registry[[name]]
  if (!is.null(ctor)) return(ctor)
  low <- tolower(name)
  low <- sub("^normal$", "gaussian", low)
  low <- sub("^zi_", "zero_inflated_", low)
  low <- sub("^hu_", "hurdle_", low)
  keys <- names(family_registry)
  hit <- keys[tolower(keys) == low]
  if (length(hit)) return(family_registry[[hit[1L]]])
  home <- extension_family_homes[low]
  if (!is.na(home)) {
    # a brms family that an extension supplies: the generic refusal
    # below listed the core families and so read as "not supported at
    # all", when one package away it is
    if (isNamespaceLoaded(home)) {
      return(getExportedValue(home, low))
    }
    frm_stop("The ", low, " family is in the extension package ", home,
             ", which is not loaded. Install it and run library(", home,
             "), then use family = ", low, "()", call. = FALSE)
  }
  if (low %in% names(brms_family_refusals)) {
    frm_stop("The ", low, " family is not a brmsfamily() name here: ",
             brms_family_refusals[[low]], call. = FALSE)
  }
  frm_stop(name, " is not a supported family. Supported families are: ",
           paste(unique(names(family_registry)), collapse = ", "),
           call. = FALSE)
}

#' Build a family from its name and links, the shared body of
#' [brmsfamily()] and a character `family =`.
#'
#' `link` is already a value here: the callers that take an unquoted link
#' have resolved it. `NULL` leaves the constructor's default.
#'
#' @noRd
family_from_name <- function(family, link = NULL, args = list(),
                             caller = "brmsfamily") {
  ctor <- family_ctor(family)
  if (length(args) &&
      (is.null(names(args)) || !all(nzchar(names(args))))) {
    frm_stop(caller, "(): every argument after `family` and `link` has to ",
             "be named, as in link_sigma = \"softplus\"", call. = FALSE)
  }
  unknown <- setdiff(names(args), setdiff(names(formals(ctor)), "link"))
  if (length(unknown)) {
    frm_stop(caller, "(\"", family, "\") has no argument ",
             paste0("`", unknown, "`", collapse = ", "), ". It takes ",
             paste0("`", setdiff(names(formals(ctor)), "..."), "`",
                    collapse = ", "), ". See ?`frmtmb-links`", call. = FALSE)
  }
  if (!is.null(link)) args <- c(list(link = link), args)
  do.call(ctor, args)
}

#' Build a family by name, with a link for any of its parameters
#'
#' `brmsfamily()` is brms's generic family constructor. It names the
#' family with a string, takes the link for the mean as the second
#' argument, and takes a `link_<dpar>` argument for each of the
#' family's other distributional parameters.
#'
#' The family constructors take the same arguments, so
#' `student(link_sigma = "softplus")` does not need it. They exist
#' for the families frmtmb has no constructor of its own for.
#' `gaussian()`, `poisson()`, `binomial()` and `Gamma()` come from
#' 'stats', which knows nothing of a `link_sigma` and refuses several
#' links brms allows for the mean. frmtmb does NOT shadow them: a
#' `gaussian()` that answered a `frmtmb_family` would break every
#' `glm()` call in an attached session.
#'
#' The name follows brms's spelling rules: case does not matter,
#' `"normal"` is `"gaussian"`, and the prefixes `"zi_"` and `"hu_"`
#' stand for `"zero_inflated_"` and `"hurdle_"`. The link may be
#' unquoted, as in `brmsfamily("gaussian", inverse)`.
#'
#' `brmsfamily("com_poisson")` is brms's Conway-Maxwell-Poisson family,
#' with brms's parameters `mu` and `shape` and brms's links. As in brms,
#' it has no constructor of its own. [compois()] is a different family:
#' glmmTMB's, with `mu` the mean. See Conway-Maxwell-Poisson counts in
#' [frmtmb-families].
#'
#' The family and its link as one character vector,
#' `c("weibull", "log")`, is the form brms accepts for `family =` in a
#' model call, and [frm()] accepts it there. `brmsfamily()` refuses it,
#' as brms does.
#'
#' @section Differences from brms:
#' An argument the family does not have is refused by name. brms
#' ignores it, so `brmsfamily("poisson", link_sigma = "log")` builds a
#' poisson family there. `threshold` is an argument of the ordinal
#' families alone, and `refcat` of `"categorical"`, `"multinomial"`,
#' `"dirichlet"` and `"logistic_normal"`.
#'
#' @param family Family name, as a single string.
#' @param link The link for the mean, quoted or not. `NULL` gives the
#'   family's default. See [frmtmb-links] for the set each family takes.
#' @param ... Any `link_<dpar>` argument the named family takes, and its
#'   other constructor arguments. Every one has to be named.
#' @return A `frmtmb_family` object, ready for [frm()].
#' @seealso [frmtmb-links] for the links and which parameter takes
#'   which, [frmtmb-families] for the constructors.
#' @examples
#' # sigma on a softplus: gaussian() from 'stats' has no link_sigma
#' brmsfamily("gaussian", link_sigma = "softplus")
#'
#' # a mean link stats::poisson() refuses, and brms's short names
#' brmsfamily("poisson", softplus)$link
#' brmsfamily("zi_poisson")$link_zi
#'
#' set.seed(2)
#' d <- data.frame(x = rnorm(60))
#' d$y <- rnorm(60, 1 + d$x, exp(0.3 * d$x))
#' frm(bf(y ~ x, sigma ~ x),
#'     family = brmsfamily("gaussian", link_sigma = "softplus"), data = d)
#' @export
brmsfamily <- function(family, link = NULL, ...) {
  if (!is.character(family) || length(family) != 1L || is.na(family)) {
    frm_stop("brmsfamily(): `family` names a family with a single string, ",
             "as in brmsfamily(\"gaussian\", link_sigma = \"softplus\"); not ",
             arg_desc(family), ". frm(family =) also takes ",
             "c(family, link)", call. = FALSE)
  }
  link <- link_arg_value(substitute(link), link, names(frmtmb_links), NULL)
  family_from_name(family, link, list(...), caller = "brmsfamily")
}

#' Split `family = c(name, link)`, brms's one-vector spelling, and
#' refuse every other shape of a family name.
#'
#' brms reads the second element as the link and ignores any third; a
#' third element is refused here, because it means the call says
#' something that would be dropped.
#'
#' @noRd
family_link_pair <- function(family, caller) {
  if (!is.character(family) || !length(family) %in% 1:2 ||
      anyNA(family)) {
    frm_stop(caller, "(): `family` names a family, as \"weibull\" or as ",
             "c(\"weibull\", \"log\") with its link; not ", arg_desc(family),
             call. = FALSE)
  }
  list(family = family[1L],
       link = if (length(family) == 2L) family[2L])
}

#' @rdname frmtmb-extension-api
#' @export
as_frmtmb_family <- function(x) {
  if (inherits(x, "frmtmb_family")) return(check_cdf_slot_name(x))
  # A bare constructor (`family = cumulative`, `family = gaussian`) is
  # legal in brms and in stats::glm, so call it with its defaults. The
  # frmtmb constructors return a `frmtmb_family` rather than a
  # `stats::family`, so the result is re-checked here.
  if (is.function(x)) {
    x <- x()
    if (inherits(x, "frmtmb_family")) return(check_cdf_slot_name(x))
  }
  if (inherits(x, "family")) {
    # [[ ]]: a stats family is a plain list, and `$` on it partial-matches
    ctor <- family_ctor(x[["family"]])
    # a brms family object also carries link_<dpar>; carry the ones the
    # constructor takes rather than silently dropping them
    # and its refcat, which a simplex family reads; brms stores none when
    # the first category is the reference
    extra <- intersect(c(grep("^link_", names(x), value = TRUE),
                         if (!is.null(x[["refcat"]])) "refcat"),
                       names(formals(ctor)))
    return(do.call(ctor, c(list(link = x[["link"]]), unclass(x)[extra])))
  }
  if (is.character(x)) {
    fl <- family_link_pair(x, "frm")
    return(family_from_name(fl$family, fl$link, caller = "frm"))
  }
  frm_stop("Cannot interpret `family` of class ",
           paste(class(x), collapse = "/"),
           ": pass a family constructor or its name as the `family` ",
           "argument of frm(), or attach it with `bf(...) + gaussian()`",
           call. = FALSE)
}

#' Additional response families
#'
#' Family constructors without a [stats::family] equivalent, following
#' brms naming. `gaussian()`, `poisson()`, `binomial()`, and `Gamma()`
#' from 'stats' are accepted directly by [frm()] and `+`.
#'
#' An ordinal family (`cumulative()`, `sratio()`, `cratio()`, `acat()`)
#' takes the response's level order as the category order. Supply an
#' ordered factor, or integer codes `1..K`. An unordered factor is
#' refused, as brms refuses it, because its level order is alphabetical
#' unless someone set it, and that order is the model.
#'
#' A `bernoulli()` response can hold any two values, which are coded 0
#' and 1 by level order as brms codes them: the levels of a factor, the
#' sorted values of a number or a character vector (so `-2` and `-1`
#' become 0 and 1, and so do `1` and `2`), and `FALSE` and `TRUE` of a
#' logical. A number with one value is the 1 of 0 and 1 unless the value
#' is 0. The fit keeps the coding, and codes newdata's response with it.
#' A third value is refused with brms's message. Two values that both
#' lie strictly between 0 and 1, such as 0.1 and 0.9, are coded too, as
#' brms codes them, with a warning: they are usually proportions, which
#' `binomial()` with `trials()` or `Beta()` fits. [simulate()] and the
#' draws return the codes 0 and 1, as brms's `posterior_predict()` does.
#'
#' A response with only two outcomes gets brms's message suggesting
#' `bernoulli()`: an ordinal or categorical response with two
#' categories, and a `binomial()`, `beta_binomial()` or
#' `zero_inflated_binomial()` response whose trials are all one.
#'
#' Every constructor has brms's fields: `$link` is the name of the link
#' for the mean, and `$link_<dpar>` the link of each other parameter,
#' as in `beta_binomial()$link_phi`. See [frmtmb_family()].
#'
#' @section The negative binomial in sigma:
#' `brmsfamily("negbinomial2")` is brms's `negbinomial2`: the negative
#' binomial of `negbinomial()` with the dispersion `sigma = 1 / shape`,
#' so the variance is `mu + sigma * mu^2`, and `sigma` near 0 is the
#' Poisson. brms does not export a constructor for it, and neither does
#' frmtmb. `sigma` takes the positive links (`link_sigma`, default
#' `"log"`) and its own formula, `bf(y ~ x, sigma ~ z)`. The family is
#' `negbinomial()` underneath: the same density, simulator, mean and
#' variance, and the same addition terms, so `rate(d)` multiplies the
#' mean and the shape `1 / sigma` by `d`, as in brms. The fit is
#' `negbinomial()`'s with `sigma` in place of `1 / shape`: the
#' log-likelihood is the same and only the parameter is reported
#' differently.
#'
#' @section Hurdle and zero-one-inflated responses:
#' A hurdle family gives every zero to `hu`, the hurdle probability, and
#' truncates its count or continuous part at zero. For
#' `hurdle_negbinomial()`, `P(Y = 0) = hu` and a positive count `y` has
#' probability `(1 - hu) NB(y | mu, shape) / (1 - NB(0 | mu, shape))`,
#' so `mu` is the mean of the untruncated negative binomial and not the
#' mean of the positive counts.
#'
#' `zero_one_inflated_beta()` takes a response in `[0, 1]`. `zoi` is the
#' probability of an exact 0 or 1, `coi` is the probability that such a
#' value is 1, and a value strictly between 0 and 1 follows a beta
#' distribution with mean `mu` and precision `phi`. The expected
#' response, which `fitted()` returns, is `zoi * coi + (1 - zoi) * mu`.
#' `coi` is scored only on the values at exactly 0 or 1. A response with
#' 0s but no 1 (or the reverse) sends `coi` to that boundary, and one
#' with neither gives `coi` no data at all, so that no standard error of
#' the fit is usable; the fit warns in both cases. brms fits such data
#' through its prior on `coi`. Here, hold `coi` at a value with
#' `bf(coi = 0.5)`.
#'
#' `zero_inflated_beta_binomial()` is `beta_binomial()` with a
#' zero-inflation probability `zi`: `P(Y = 0) = zi + (1 - zi) BB(0)`,
#' and a count `y > 0` has probability `(1 - zi) BB(y)`, with the trials
#' from `trials()`. `fitted()` returns `(1 - zi) * mu * trials`.
#'
#' `hurdle_cumulative()` is brms's hurdle over an ordinal response. The
#' response is `0..K`: 0 is the hurdle, with probability `hu`, and the
#' categories `1..K` follow `cumulative()` with probabilities scaled by
#' `1 - hu`. An ordered factor takes its FIRST level as the category 0.
#' `fitted()` returns the `K + 1` category probabilities, 0 first. The
#' expected category that `conditional_effects()` shows by default is
#' scored by these codes, so the hurdle scores 0; brms scores each
#' column by its position and reads one higher. `disc` and `threshold`
#' work as for the other ordinal families (see Ordinal thresholds and
#' discrimination). `thres(x = )` and `thres(gr = )` count the
#' categories above the hurdle, and `thres(gr = )` keeps the hurdle in
#' each group's density, as brms's `hurdle_cumulative_*_merged_lpmf`
#' does. `cs()` takes the category-specific offsets off each row's
#' thresholds, as in brms; they can make two thresholds cross for some
#' rows, and the probability of the category between them is then
#' negative. The density is then `NaN`, as brms's is, and so are the
#' row's `fitted()` probabilities, where brms returns the negative
#' difference; `simulate()` gives `NA` for the row. `cs()` and
#' `thres(gr = )` together are refused, as in brms.
#'
#' @section Ordinal thresholds and discrimination:
#' Every ordinal family (`cumulative()`, `sratio()`, `cratio()`,
#' `acat()` and `hurdle_cumulative()`) has brms's discrimination
#' parameter `disc`. The distribution function is read at
#' `disc * (tau_k - eta)` (at `disc * (eta - tau_k)` for `cratio()` and
#' `acat()`), with `disc` held at 1 unless the formula models it, as in
#' brms: `bf(y ~ x, disc ~ z)`. Its link is `link_disc`, `"log"` by
#' default. The likelihood cannot tell an intercept in `disc` apart from
#' the scale of the thresholds, so write `disc ~ 0 + z`. brms accepts
#' `disc ~ 1 + z` and holds the intercept with its default
#' `normal(0, 1)` prior; frmtmb fits it too, and warns unless a prior
#' holds the intercept, as it does for cell-means columns that add up to
#' one (`disc ~ 0 + h`). Held at 1, `disc` shows nowhere in the output,
#' as in brms: not on the `Links:` line, not as a fixed parameter, and
#' not in `fixef(flatten = TRUE)` or `coef()`.
#'
#' `threshold` selects brms's threshold structure. `"flexible"`
#' estimates each threshold. `"equidistant"` estimates the first
#' threshold and the distance `delta` between neighbors, so that
#' `tau_k = tau_1 + (k - 1) * delta`; `variables()` and `summary()` name
#' it `delta` as brms does, and `set_prior(class = "delta")` gives it a
#' prior, while class `"Intercept"` addresses the first threshold only.
#' `delta` is positive for `cumulative()` and `hurdle_cumulative()`,
#' whose thresholds are ordered. `"sum_to_zero"` holds the thresholds
#' to a sum of zero and does not center the design, as in brms. brms
#' declares one parameter per threshold and relies on its prior for the
#' common location, which the likelihood does not see; frmtmb estimates
#' the `K - 2` free directions instead, so class `"Intercept"` has
#' nothing to address there and is refused. `thres(gr = )` gives each
#' level its own first threshold and `delta`, or its own zero sum.
#' `"equidistant"` needs two thresholds per vector, since `delta` has
#' nothing to measure on one. `"sum_to_zero"` holds a single threshold
#' at zero, a vector with no parameter, which brms runs under
#' `thres(gr = )` and frmtmb also fits without it.
#'
#' @section Extended-support beta:
#' `xbeta()` is the extended-support beta of Kosmidis and Zeileis
#' (2024), brms's `xbeta`, for a response in `[0, 1]` with exact 0s and
#' 1s. A latent beta variable with mean `mu` and precision `phi` is
#' stretched by the exceedance `kappa` to `(1 + 2 kappa) Z - kappa` and
#' censored at 0 and 1, so the ends carry the latent mass beyond them.
#' `mu` is the mean of the latent variable, not of the response;
#' `fitted()` returns the mean of the response, brms's
#' `posterior_epred()`. The mass at each end is an incomplete beta
#' function, which is taken mostly from a continued fraction rather
#' than from `RTMB::pbeta()`, whose third derivatives are not finite
#' everywhere and which therefore failed the Laplace approximation of a
#' model with random effects.
#'
#' `kappa` is placed mostly by the rows at exactly 0 or 1. With none,
#' only the shape of the interior places it, and it can run to 0,
#' where the model is `Beta()`, or grow without bound. When it runs to
#' 0, or a coefficient of a log-link `kappa` has a standard
#' error above 10 or none, the fit warns; brms fits such data through its
#' `gamma(0.01, 0.01)` prior on `kappa`. Compare the fit with `Beta()`,
#' or hold `kappa` at a value with `bf(kappa = )`.
#'
#' @section Categorical (nominal) responses:
#' `categorical()` fits a multinomial logit to an unordered factor. One
#' category is the reference: its linear predictor is held at zero, and
#' each other category gets its own predictor named `mu<Level>`, as in
#' brms. The reference is the FIRST level, or the level that `refcat`
#' names: `categorical(refcat = "b")` gives the dpars `mua` and `muc`.
#' Changing the reference changes the coefficients, not the model: the
#' log-likelihood and the category probabilities stay the same. The main
#' model formula applies to every predictor, and any single category is
#' overridden by naming it: `bf(y ~ x, muc ~ z)` gives category `"c"`
#' its own predictor and leaves the rest on `~ x`. A dpar name is
#' brms's: dots and underscores in a level are dropped, so the level
#' `"p.q"` gives `mupq`.
#'
#' `refcat = NA` gives every category a predictor, as brms allows. The
#' likelihood then stays the same when one number is added to every
#' predictor, so a maximum-likelihood fit cannot determine the
#' coefficients, only the category probabilities, and the fit warns
#' that their standard errors are not available. A prior on each
#' predictor ([set_prior()]) determines them. brms leans on its priors
#' here too, and with its default priors (flat on the slopes) its
#' sampler does not converge on this model.
#'
#' The categories come from the data, so `frm()` reads them off the
#' response before it parses the formula. A factor level that no row
#' takes is not a category, as in brms. Constructing the family away
#' from a data set (to inspect it, or to reach the parser through
#' another entry point) needs them stated: `categorical(levels = c("a",
#' "b", "c"))`, or `categorical(K = 3)` for a response already coded
#' `1..K`, which names the dpars `mu2 ... muK`.
#'
#' Given to `frm()` with data, `K` does not fix the names: the dpars take
#' the data's category names, as brms names them. A factor `a, b, c`
#' gives `mub` and `muc`, and a dpar formula or a prior then names those,
#' `bf(y ~ x, mub ~ z)` and `set_prior(..., dpar = "mub")`; `mu2` does
#' not apply to factor data and is refused. Numeric codes give their own
#' names, so codes `2, 3, 4` give `mu3` and `mu4`. A character or
#' logical response is coerced to a factor with a message naming the
#' level order, because that order is the model.
#'
#' `fitted()` returns brms's `n x 4 x K` array of category
#' probabilities, one layer per category named `P(Y = <level>)`, and
#' `frm_linpred(type = "response")` the `n x K` matrix of the estimates,
#' rows summing to one: the convention the ordinal families follow.
#' `fitted(scale = "linear")` stacks the predictors into an
#' `n x 4 x (K - 1)` array, layers `eta1, eta2, ...` (`K` layers under
#' `refcat = NA`), as brms does; with one predictor (two categories and
#' a reference) it stays an `n x 4` matrix, as in brms. The intervals of
#' `fitted()` here and for `multinomial()` are Wald intervals, the
#' estimate plus or minus a normal quantile times its delta-method
#' standard error, held inside the range of the quantity (0 to 1 for a
#' probability, 0 to the trials for a count), so near the edge of that
#' range a bound can be exactly 0. `frm_linpred(dpar = "mub")` gives one
#' category's predictor, which is where `se.fit` lives. `simulate()`
#' draws factor levels.
#'
#' `multinomial()` is the same likelihood on an `n x K` matrix of counts,
#' with the number of trials in `trials()`, as in brms. The columns are
#' the categories: `cbind(y1, y2, y3)` gives the dpars `muy2` and `muy3`,
#' and an unnamed matrix numbers them `mu2`, `mu3`. `refcat` works as
#' for `categorical()`. `fitted()` returns brms's `n x 4 x K` array of
#' expected COUNTS, probability times trials, which brms labels
#' `P(Y = <category>)` too. `multinomial(K = 3)` builds the family away
#' from the data, with the categories `1..K`; given data whose response
#' matrix has `K` named columns, the dpars take the column names, as
#' they do without `K`. A one-hot matrix with one
#' trial a row gives the log-likelihood of `categorical()`.
#'
#' `dirichlet_multinomial()` is brms's overdispersed multinomial. The
#' category probabilities of each row are Dirichlet with mean
#' `softmax(mu)` and precision `phi`, and the counts are multinomial
#' given them. The expected counts are those of `multinomial()`, and
#' the covariance of a row is the multinomial one times
#' `(T + phi) / (1 + phi)` at `T` trials, so a large `phi` is close to
#' `multinomial()`. `phi` takes a log link and its own formula,
#' `bf(Y | trials(n) ~ x, phi ~ z)`. Everything else is as for
#' `multinomial()`: the response matrix, `trials()`, `refcat`,
#' `fitted()`, `K` and `simulate()`, which draws the probabilities of
#' each row from the Dirichlet and then the counts. With two categories
#' it is `beta_binomial()` with `phi` the same precision.
#'
#' @section Circular responses:
#' `von_mises()` models an angle in radians on `(-pi, pi]`. Its `mu` is
#' the mean direction and takes the `tan_half` link, which maps the
#' whole line onto that interval; `kappa` is the concentration and takes
#' a log link, with `kappa = 0` the uniform distribution on the circle.
#' Both are brms's choices. `fitted()` and `frm_linpred(type = "response")`
#' report the mean direction. The normalizing constant needs
#' `log I0(kappa)`, which RTMB differentiates exactly through its own
#' `besselI` method, so nothing here is a series approximation.
#' Residuals are differences of angles and are NOT wrapped, so read
#' `residuals()` on a von Mises fit with that in mind.
#'
#' @section Quantile regression inference:
#' `asym_laplace()` and `zero_inflated_asym_laplace()` fit quantile
#' regression through a WORKING likelihood: at a fixed `quantile` the
#' point estimates are consistent quantile estimates, but the
#' asymmetric Laplace is not the data's true density.
#'
#' The log density is linear in `mu` on each side of its mode, so its
#' curvature in `mu` is 0 almost everywhere, and the Hessian carries no
#' information about the uncertainty of the estimates. On a fit without
#' random effects, `frm()` therefore gives no Hessian standard error:
#' it warns once (class `frmtmb_ald_no_se`, under
#' `frmtmb_control(check_se = )`), and `summary()`, `vcov()`,
#' `confint()`, predictions, emmeans and marginaleffects show `NaN` with
#' the reason. A `zi` part keeps its standard errors, since it reads
#' only the zero rows. For intervals, use [quantile_elf()], a smoothed
#' asymmetric Laplace whose log density has curvature, with
#' `vcov_cluster(fit, ~ row, "CR0")` for its standard errors (see its
#' help for the choice of `smoothing`). Or use `quantreg::rq()` with
#' `se = "nid"`, or a bootstrap of the rows. [frm_bootstrap()] and
#' `frmtmb.sample::frm_sample()` read the same asymmetric Laplace
#' likelihood, so their intervals hold only where the data are
#' asymmetric Laplace: on gaussian data at quantile 0.9,
#' `frm_bootstrap()`'s slope standard errors were less than half the
#' Monte Carlo spread.
#'
#' Such a fit ends at the exact quantile regression solution. The
#' optimizer stops on the kinks of the likelihood, so `frm()` solves
#' for the location as the linear program it is at the fitted `sigma`
#' and `quantile`, and settles those two by Newton steps; the location
#' coefficients then equal those of `quantreg::rq()` at that
#' `quantile`, and the result is proved a local maximum. A fit with
#' `cens()` or `trunc()` rows, a link other than the identity, a
#' nonlinear `mu`, `me()` or a prior density on the coefficients is not
#' proved, and keeps its convergence warnings.
#'
#' Such a likelihood can have several local maxima. An estimated
#' `quantile` has one on many of the intervals between the quantile
#' regression's breakpoints, and on 46 simulated data sets of 100 rows
#' the first one reached was below the highest on 24, by up to 2.65.
#' With a fixed `quantile` and a constant `sigma` the likelihood is
#' concave in a reparameterization, so the local maximum is the
#' highest, also in a box on `sigma` (`set_prior(lb =, ub =)`). With an
#' estimated constant `quantile`, `frm()` searches the quantile by
#' branch and bound and moves to the highest maximum; a box on the
#' quantile limits the search to the box. With a scale model of one
#' term on the log link (`sigma ~ z`), with a fixed or an estimated
#' constant `quantile`, `frm()` searches the slope of `z` the same way:
#' on 40 simulated data sets of 200 rows with an estimated quantile, the
#' first maximum reached was below the highest on 18, by up to 0.67, and
#' the search took up to 1.2 s (6 to 7 s at 5000 rows; a work cap,
#' `options(frmtmb.ald_scale_work = )`, stops it). With a quantile model
#' of one term on the logit link (`quantile ~ z`) and a constant
#' `sigma`, `frm()` searches the model's two coefficients over the whole
#' plane: on 40 simulated data sets of 200 rows, the first maximum
#' reached was below the highest on 17, by up to 1.89, and the search
#' took 0.83 to 1.3 s of CPU time (3.4 to 4.1 s at 1000 rows and 22 to
#' 25 s at 5000), and 0.96 to 5.69 s on skewed and heavy-tailed errors
#' and an outlying `z`. Where the
#' likelihood has no maximum (it still rises as the quantile of a
#' response goes to 0 or 1 at every value of the term), the fit warns
#' so and keeps the highest point the search found. The same work cap
#' stops the search after 34.4 s at 200 rows and 53.6 s at 20000 rows,
#' one fit at a time; the fit keeps the highest point found and warns
#' that it is local. Each [frm_bootstrap()]
#' replicate pays the search again. Proved fits get code 0 and no
#' convergence warning, also where a bound holds a parameter (the
#' highest maximum inside the box), and `fit$opt$ald_cert` keeps the
#' optimizer's own code. Several `asym_laplace()` responses that share
#' no parameter are searched one by one. A fit with a quantile model of
#' more terms or another link, a quantile model beside a scale model, a
#' bound on the quantile model, a scale model with more terms or another
#' link, or a bound on `sigma` with a searched quantile or slope, is
#' proved a local maximum only, keeps a nonzero code, and warns (class
#' `frmtmb_cert_short`). For a quantile regression, fix the quantile:
#' `bf(y ~ x, quantile = 0.5)`.
#'
#' @section Degrees of freedom that run off:
#' `student()` estimates `nu` on the `logm1` link, which holds it above
#' one but puts no ceiling on it. A student-t reaches `gaussian()` only
#' in the limit `nu -> Inf`, so on data with no heavy tails the
#' likelihood keeps rising as `nu` grows and the maximum is never
#' attained. The fit then reports whatever `nu` the optimizer last
#' reached, with a standard error to match: values of `1e9` and above
#' are ordinary, and two runs of the same model on the same data in a
#' different row order can differ by orders of magnitude in `nu` while
#' agreeing on every coefficient to the last bit.
#'
#' That is the model saying the data shows no heavy tails, not a
#' failure to converge. [diagnose()] names it under "Distributional
#' parameter at the end of its link". Read the fit as the gaussian one
#' it has become. If you want a number you can report, refit with
#' `gaussian()`, or hold `nu` somewhere finite with a prior (see
#' [set_prior()]); brms does the same with its default
#' `gamma(2, 0.1)`.
#'
#' `nu` runs off the OTHER end too, and there the reading is opposite.
#' On tails heavier than any identified `nu` can hold, Cauchy data for
#' instance, `nu` goes down to one instead: `log(nu - 1)` around -20,
#' a standard error in the thousands, and a natural-scale value that
#' prints as `1`. [diagnose()] names that under the same heading. The
#' remedy is not `gaussian()`, which is the worst fit available for
#' such data. There the data is the message; a prior is still the way
#' to hold `nu` finite.
#'
#' The likelihood itself stays accurate the whole way. The log density
#' is formed so that `log Gamma((nu + 1) / 2) - log Gamma(nu / 2)`
#' never cancels, which holds it to 7e-15 of a 300-bit reference for
#' every `nu` up to `1e50`.
#'
#' @section Robust regression:
#' `huber()` fits Huber's least-favorable distribution: gaussian within
#' `k` residual standard deviations of `mu` and Laplace outside, so a
#' far-out point pulls on the fit with a bounded influence instead of
#' its squared distance. It is a proper normalized density, not a
#' penalty, so this is ordinary maximum likelihood and `logLik()`,
#' `AIC()` and the likelihood-ratio machinery all mean what they say.
#'
#' `k` is a fixed constant of the family, `huber(k = 1.345)`, not a
#' distributional parameter. It states where the analyst draws the line
#' between a residual and an outlier, which is a modelling choice rather
#' than something the data identifies; `MASS::rlm()` treats it the same
#' way. Estimating it would let the likelihood buy fit by widening the
#' gaussian core, which is the opposite of the point. As `k` grows the
#' family collapses to `gaussian()`.
#'
#' Point estimates track `MASS::rlm(psi = psi.huber)` closely but not
#' exactly, and the difference is the scale: `rlm()` fixes the scale at
#' a MAD-type estimate and iterates the location, while `huber()`
#' estimates `sigma` by maximum likelihood jointly with `mu`. The
#' coefficients agree to about `1e-2` on well-behaved data; the
#' `sigma` estimates need not.
#'
#' `huber()` is a working likelihood, as `asym_laplace()` is. You
#' usually select it because you do not know the distribution of the
#' errors, so the data usually do not come from Huber's distribution.
#' Then the model is not correct for the data, and the Hessian does not
#' give the variance of the estimates. With symmetric errors the
#' location estimates stay consistent, but the standard errors of
#' `summary()`, `fixef()`, `vcov()` and `confint()` can be too large or
#' too small.
#'
#' [frm_bootstrap()] does not correct this. It simulates new data from
#' the fitted Huber distribution, so its intervals also hold only where
#' the data come from that distribution. For standard errors that do
#' not assume the family, use the sandwich covariance with one cluster
#' for each row. Add a column that numbers the rows, `dd$row <-
#' seq_len(nrow(dd))`, before the fit. Then make the covariance, `V <-
#' vcov_cluster(fit, ~ row, "CR0", full = TRUE)`, and give it to
#' `summary(fit, vcov = V)` and `confint(fit, vcov = V)`. A bootstrap
#' of the rows (refit `frm()` to rows sampled with replacement) is the
#' other choice.
#'
#' A coverage run shows the difference. The model was `y ~ x` on 200
#' rows with symmetric errors, 500 data sets for each error law. The
#' table gives the mean standard error of the slope divided by the Monte
#' Carlo standard deviation of the slope; 1 is correct.
#'
#' | Errors | Hessian | `frm_bootstrap()` | Row sandwich | Row bootstrap |
#' |:--|--:|--:|--:|--:|
#' | t, 3 df | 1.05 | 1.08 | 1.00 | 1.03 |
#' | 90% N(0, 1), 10% N(0, 10^2) | 1.33 | 1.42 | 1.00 | 1.05 |
#' | t, 3 df, scale `exp(0.6 x)` | 0.90 | 0.87 | 0.97 | 0.99 |
#'
#' The bootstraps had 200 refits on each of 20 data sets. The 95% Wald
#' intervals of the Hessian standard error covered the true slope in
#' 0.96, 0.99 and 0.91 of the data sets; those of the row sandwich in
#' 0.95, 0.95 and 0.93. These values come from simulation, and a
#' second set of seeds moved them by up to 0.08, so read each one to
#' about 0.05.
#'
#' `cens()` and `trunc()` are unavailable: the CDF is a three-piece
#' function of a parameter-dependent residual and has no branch-free
#' form for the tape.
#'
#' `rho` has a kink at `|u| = k`, so the objective is only piecewise
#' smooth and the optimizer often stops with a maximum absolute
#' gradient around `1e-4` and the accompanying false-convergence
#' warning. That is the kink, not a bad fit: the same thing happens to
#' `asym_laplace()`. The estimates satisfy Huber's own estimating
#' equations, `X' psi(u) = 0` with `psi(u) = min(max(u, -k), k)`, to
#' the same order. [frm_allfit()] confirms the fit when in doubt.
#'
#' @section Conway-Maxwell-Poisson counts:
#' frmtmb has two Conway-Maxwell-Poisson families. They have the same
#' set of distributions: the probability of a count `y` is proportional
#' to `lambda^y / (y!)^nu`. They put a different parameter on `mu`, so
#' a model with predictors on `mu` is a different model in each.
#'
#' | | `compois()` | `brmsfamily("com_poisson")` |
#' |---|---|---|
#' | Same as | glmmTMB's `compois()` | brms's `com_poisson()` (brms 2.24.0) |
#' | `mu` | the mean | a location near the mode |
#' | dispersion | `nu` | `shape` |
#' | mass of `y` proportional to | `lambda^y / (y!)^nu`, `lambda` set so the mean is `mu` | `(mu^y / y!)^shape` |
#' | parameterization of | TMB's `dcompois2()` | TMB's `dcompois()` |
#' | spelled | `compois()`, `family = "compois"` | `brmsfamily("com_poisson")`, `family = "com_poisson"`, a brms family object |
#'
#' - `compois()` is glmmTMB's `compois()`. glmmTMB reports the
#'   dispersion as `sigma = 1 / nu`, so its `dispformula` coefficients
#'   are those of `nu ~` with the sign changed. brms has no such family.
#'   Its `nu` is the same quantity as the `shape` of brms's
#'   `com_poisson()`, so frmtmb.sample gives it the default prior of
#'   brms's `shape`.
#' - `brmsfamily("com_poisson")` is brms's family, with brms's
#'   parameter names and links. As in brms, it has no constructor of its
#'   own: `compois()` never gives it. The mean is about
#'   `mu - (1 - 1 / shape) / 2` when `mu` is large. [fitted()] and the
#'   draws give the mean, as brms 2.24.0 calculates it.
#'
#' In both, a dispersion above 1 gives less variance than the Poisson,
#' and a dispersion below 1 more. At a dispersion of 1 both are the
#' Poisson with mean `mu`.
#'
#' Use `compois()` to match a glmmTMB model, or when a regression on the
#' mean count is the question. Use `brmsfamily("com_poisson")` to match
#' a brms model or its estimates. The two fits have the same maximum
#' only when `mu` and the dispersion each have an intercept and nothing
#' else.
#'
#' Both families compute the density, the CDF and the survivor as sums
#' over the counts, to rounding error. Each sum starts at its largest
#' term and stops where a geometric bound puts the rest below `2^-60` of
#' that term, so it has no fixed number of terms. The CDF and the
#' survivor are each summed over their own counts, so a small tail keeps
#' its digits. In the mean form, the rate that puts the mean at `mu` is
#' solved to the same precision. On a grid of 210 points over the plane
#' of `mu` and the dispersion, against a 128-bit sum:
#'
#' - `brmsfamily("com_poisson")`: the log normalizing constant within
#'   `1.4e-14`, relative, and the log mass, the log CDF and the log
#'   survivor within `2.5e-12`;
#' - `compois()`: the log mass, the log CDF and the log survivor within
#'   `3.5e-11`, where the dispersion is large and the mean near a whole
#'   number excepted (below).
#'
#' brms 2.24.0's normalizing constant is an asymptotic expansion where
#' `mu * shape >= 200` and `mu / shape >= 50`. Its log mass is up to
#' `1.1e-7` off, relative, at `mu` near `7.5e5` and a shape of 328,
#' where frmtmb's is within `4.4e-12`, so a `com_poisson` log-likelihood
#' agrees with brms's to brms's error.
#'
#' The price is time. R computes each sum on every evaluation, over about
#' 20 standard deviations of the distribution per row, so the cost grows
#' with the square root of the mean over the dispersion, and each row
#' adds about 0.1 milliseconds of R work besides. Measured on 400 counts
#' at a dispersion of 0.5 (fit times, against TMB's approximate constant
#' that frmtmb used before, one fit at a time):
#'
#' - counts near 20 without random effects: 1.7 to 6.8 times as long
#'   (`brmsfamily("com_poisson")` 1.8 to 6.8, `compois()` 1.7 to 2.6);
#' - counts near 20 with a random intercept of 20 levels:
#'   `brmsfamily("com_poisson")` 2.7 times as long, `compois()` half as
#'   long;
#' - a random intercept per observation, 500 or 1500 rows:
#'   `brmsfamily("com_poisson")` 7.2 to 7.7 times, `compois()` 1.3
#'   times;
#' - counts near 150 at a dispersion of 3, where TMB's constant was a
#'   Laplace approximation: 11 times (`compois()`) to 16 times
#'   (`brmsfamily("com_poisson")`);
#' - counts near 3000 without random effects: 0.6 to 2.2 times;
#' - counts near 3000 with a random intercept of 20 levels: 36 times
#'   (`compois()`, 4 seconds to 2.5 minutes) to 135 times
#'   (`brmsfamily("com_poisson")`, 0.3 seconds to 43 seconds), because
#'   the inner optimization evaluates the sums at every step.
#'
#' The log-likelihoods of these fits equal the earlier ones to `2e-9`,
#' except where TMB's constant was a Laplace approximation (near 150 and
#' near 3000), where they differ by its error: up to `1.8e-4` over 400
#' rows. That difference is the correction, not a new error. A model
#' with random effects has the Hessian sparsity it had with TMB's
#' constant.
#'
#' A row whose sum would need more than `2^24` terms (at a mode of 1e4, a
#' dispersion of `1e-7` is past it and `1e-6` is not, at 10 seconds a
#' row for the fourth derivatives), or whose mode is above `1e9`, has a
#' log-likelihood of `NaN`, with a warning that names the limit; counts
#' of 1e9 or more are refused before a fit.
#' Where the dispersion is large and the mean of `compois()` is near a
#' whole number, the mean hardly changes with the rate, so the rate, and
#' the mass of the counts away from the mean, are fixed only to the
#' precision of the mean, and the derivatives in the mean, which divide by
#' the variance, can overflow (a mean of 1 at a dispersion of 1000).
#'
#' @section Links:
#' Every constructor takes `link` for the mean and a `link_<dpar>` for
#' each of its other distributional parameters, following brms:
#' `student(link_sigma = "softplus")`, `zero_inflated_poisson(link_zi =
#' "identity")`. [frmtmb-links] lists the whole roster, what each link
#' maps, which families take it for the mean, and which set each
#' parameter admits.
#'
#' The four families 'stats' owns, `gaussian()`, `poisson()`,
#' `binomial()` and `Gamma()`, have no frmtmb constructor to carry
#' these. Reach their links through [brmsfamily()]:
#' `brmsfamily("gaussian", link_sigma = "softplus")`.
#'
#' The link for the mean may be unquoted, `student(identity)`, and is
#' refused by name when brms does not allow it for the family:
#' `bernoulli("sqrt")` is an error.
#'
#' An ordinal family's `link` is not a link on a mean. It names the
#' distribution function the thresholds are read through, so
#' all five ordinal families take `logit`, `probit`, `probit_approx`,
#' `cloglog` and `cauchit` (and `cumulative()`, `hurdle_cumulative()`
#' and `acat()` also take `softit`), and refuse anything else. Off the
#' logit, `acat()` reads its categories in brms's second form, a product
#' of distribution functions times a reversed product of survivals (see
#' [frmtmb-links]).
#'
#' `cumulative()` and `hurdle_cumulative()` keep their thresholds
#' increasing, because their category probabilities are differences of
#' the distribution function. A `cs()` term moves each threshold of a
#' row by its own amount, so it can make one row's thresholds cross;
#' brms fits that with a warning, and so does this package: such a
#' row's density and `fitted()` probabilities are `NaN`, and
#' `simulate()` gives `NA` there. The
#' thresholds of `sratio()`, `cratio()` and `acat()` are unconstrained,
#' as in brms: their category probabilities are positive for any
#' thresholds, so a fit may have two of them cross.
#'
#' @param link Link for `mu`. See [frmtmb-links].
#' @param link_sigma,link_shape,link_phi,link_kappa,link_ndt,link_beta,link_disc
#'   Link for a strictly positive parameter: one of `"log"` (the
#'   default), `"identity"`, `"softplus"` or `"squareplus"`.
#' @param threshold For the ordinal families: the threshold structure,
#'   as in brms. `"flexible"` (the default) estimates every threshold.
#'   `"equidistant"` estimates the first threshold and `delta`, the
#'   distance between neighboring thresholds. `"sum_to_zero"` holds
#'   the thresholds to a sum of zero. See Ordinal thresholds and
#'   discrimination.
#' @param link_nu Link for `nu`. `student()`'s degrees of freedom take
#'   `"logm1"` (the default) or `"identity"`, which keeps them above
#'   one. `compois()`'s dispersion is an ordinary positive parameter
#'   and takes `"log"` (the default), `"identity"`, `"softplus"` or
#'   `"squareplus"`.
#' @param link_zi,link_hu,link_quantile,link_zoi,link_coi Link for a
#'   parameter on the unit interval: `"logit"` (the default) or
#'   `"identity"`. In `zero_one_inflated_beta()`, `zoi` is the
#'   probability of an exact 0 or 1, and `coi` is the probability that
#'   such a value is 1.
#' @param link_alpha Link for `skew_normal()`'s skewness, which is
#'   signed: `"identity"` (the default), `"log"`, `"softplus"` or
#'   `"squareplus"`.
#' @return A `frmtmb_family` object.
#' @examples
#' set.seed(4)
#' n <- 120
#' dd <- data.frame(x = rnorm(n))
#'
#' # heavier tails than gaussian(), with an estimated df
#' dd$y <- 1 + 0.8 * dd$x + rt(n, df = 4)
#' fixef(frm(bf(y ~ x) + student(), data = dd))
#'
#' # counts with more spread than poisson() allows
#' dd$cnt <- rnbinom(n, mu = exp(0.5 + 0.4 * dd$x), size = 2)
#' fit <- frm(bf(cnt ~ x) + negbinomial(), data = dd)
#' fixef_by_dpar(fit)$mu
#'
#' # a zero-inflated count: the zi dpar gets its own predictor
#' dd$zi <- ifelse(runif(n) < 0.3, 0, dd$cnt)
#' frm(bf(zi ~ x, zi ~ 1) + zero_inflated_poisson(), data = dd)
#'
#' # an ordered response: level order is the category order
#' dd$grade <- cut(1 + 0.8 * dd$x + rlogis(n), 3,
#'                 labels = c("low", "mid", "high"), ordered_result = TRUE)
#' frm(bf(grade ~ x) + cumulative(), data = dd)
#'
#' # a proportion in (0, 1)
#' dd$p <- plogis(0.2 + 0.6 * dd$x + rnorm(n, 0, 0.3))
#' frm(bf(p ~ x) + Beta(), data = dd)
#'
#' # bounded influence: a few wild points barely move the slope
#' dd$rob <- 1 + 0.8 * dd$x + rnorm(n)
#' dd$rob[1:5] <- dd$rob[1:5] + 30
#' fixef_by_dpar(frm(bf(rob ~ x), family = huber(), data = dd))$mu
#' fixef_by_dpar(frm(bf(rob ~ x), family = gaussian(), data = dd))$mu
#'
#' # an unordered factor: one predictor per non-reference category,
#' # named after the level it belongs to
#' dd$pick <- factor(sample(c("ale", "stout", "lager"), n, TRUE))
#' cat_fit <- frm(bf(pick ~ x), family = categorical(), data = dd)
#' fixef(cat_fit)                     # mulager and mustout; ale is the
#'                                    # reference
#' head(fitted(cat_fit))              # n x K category probabilities
#'
#' # one category may take its own predictor
#' dd$w <- rnorm(n)
#' frm(bf(pick ~ x, mustout ~ w), family = categorical(), data = dd)
#'
#' # an angle: mu is the mean direction, kappa the concentration
#' dd$angle <- atan2(sin(0.5 + dd$x), cos(0.5 + dd$x))
#' vm_fit <- frm(bf(angle ~ x), family = von_mises(), data = dd)
#' head(fitted(vm_fit))               # the mean direction, in radians
#' @name frmtmb-families
NULL

#' @rdname frmtmb-families
#' @export
student <- function(link = "identity", link_sigma = "log", link_nu = "logm1") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["student"]], "identity")
  fam_student(link, link_sigma, link_nu)
}

#' @rdname frmtmb-families
#' @export
lognormal <- function(link = "identity", link_sigma = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["lognormal"]], "identity")
  fam_lognormal(link, link_sigma)
}

#' @rdname frmtmb-families
#' @export
negbinomial <- function(link = "log", link_shape = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["negbinomial"]], "log")
  fam_negbinomial(link, link_shape)
}

#' @rdname frmtmb-families
#' @export
nbinom1 <- function(link = "log", link_phi = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["nbinom1"]], "log")
  fam_nbinom1(link, link_phi)
}

#' @rdname frmtmb-families
#' @export
Beta <- function(link = "logit", link_phi = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["beta"]], "logit")
  fam_beta(link, link_phi)
}

#' @rdname frmtmb-families
#' @export
tweedie <- function(link = "log", link_phi = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["tweedie"]], "log")
  fam_tweedie(link, link_phi)
}

#' @rdname frmtmb-families
#' @export
compois <- function(link = "log", link_nu = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["compois"]], "log")
  fam_compois(link, link_nu)
}

#' @rdname frmtmb-families
#' @export
zero_inflated_poisson <- function(link = "log", link_zi = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["zero_inflated_poisson"]], "log")
  fam_zi_poisson(link, link_zi)
}

#' @rdname frmtmb-families
#' @export
zero_inflated_negbinomial <- function(link = "log", link_shape = "log",
                                      link_zi = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["zero_inflated_negbinomial"]], "log")
  fam_zi_negbinomial(link, link_shape, link_zi)
}

#' @rdname frmtmb-families
#' @export
hurdle_poisson <- function(link = "log", link_hu = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["hurdle_poisson"]], "log")
  fam_hurdle_poisson(link, link_hu)
}

#' @rdname frmtmb-families
#' @export
hurdle_negbinomial <- function(link = "log", link_shape = "log",
                               link_hu = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["hurdle_negbinomial"]], "log")
  fam_hurdle_negbinomial(link, link_shape, link_hu)
}

#' @rdname frmtmb-families
#' @param K For `multinomial()`, `dirichlet_multinomial()` and
#'   `categorical()`: the number of response categories, for a family
#'   built away from the data. The
#'   categories are then `1..K` and the dpars `mu2 ... muK`. Leave it
#'   `NULL` and [frm()] reads the categories off the response, as brms
#'   does: the columns of a multinomial count matrix, the levels of a
#'   categorical factor.
#' @export
multinomial <- function(link = "logit", refcat = NULL, K = NULL) {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["multinomial"]], "logit")
  fam_multinomial(link, refcat, K)
}

#' @rdname frmtmb-families
#' @export
dirichlet_multinomial <- function(link = "logit", link_phi = "log",
                                  refcat = NULL, K = NULL) {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["dirichlet_multinomial"]], "logit")
  fam_dirichlet_multinomial(link, link_phi, refcat, K)
}

#' @rdname frmtmb-families
#' @export
cumulative <- function(link = "logit", link_disc = "log",
                       threshold = "flexible") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["cumulative"]], "logit")
  fam_cumulative(link, link_disc, threshold)
}

#' @rdname frmtmb-families
#' @export
hurdle_cumulative <- function(link = "logit", link_hu = "logit",
                              link_disc = "log", threshold = "flexible") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["hurdle_cumulative"]], "logit")
  fam_hurdle_cumulative(link, link_hu, link_disc, threshold)
}

#' @rdname frmtmb-families
#' @export
beta_binomial <- function(link = "logit", link_phi = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["beta_binomial"]], "logit")
  fam_beta_binomial(link, link_phi)
}

#' @rdname frmtmb-families
#' @export
zero_inflated_beta_binomial <- function(link = "logit", link_phi = "log",
                                        link_zi = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["zero_inflated_beta_binomial"]],
                         "logit")
  fam_zi_beta_binomial(link, link_phi, link_zi)
}

#' @rdname frmtmb-families
#' @export
skew_normal <- function(link = "identity", link_sigma = "log",
                        link_alpha = "identity") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["skew_normal"]], "identity")
  fam_skew_normal(link, link_sigma, link_alpha)
}

#' @rdname frmtmb-families
#' @export
exgaussian <- function(link = "identity", link_sigma = "log",
                       link_beta = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["exgaussian"]], "identity")
  fam_exgaussian(link, link_sigma, link_beta)
}

#' @rdname frmtmb-families
#' @export
bernoulli <- function(link = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["bernoulli"]], "logit")
  fam_bernoulli(link)
}

#' @rdname frmtmb-families
#' @export
geometric <- function(link = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["geometric"]], "log")
  fam_geometric(link)
}

#' @rdname frmtmb-families
#' @export
exponential <- function(link = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["exponential"]], "log")
  fam_exponential(link)
}

#' @rdname frmtmb-families
#' @export
weibull <- function(link = "log", link_shape = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["weibull"]], "log")
  fam_weibull(link, link_shape)
}

#' @rdname frmtmb-families
#' @export
shifted_lognormal <- function(link = "identity", link_sigma = "log",
                              link_ndt = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["shifted_lognormal"]], "identity")
  fam_shifted_lognormal(link, link_sigma, link_ndt)
}

#' @rdname frmtmb-families
#' @export
hurdle_gamma <- function(link = "log", link_shape = "log", link_hu = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["hurdle_gamma"]], "log")
  fam_hurdle_gamma(link, link_shape, link_hu)
}

#' @rdname frmtmb-families
#' @export
hurdle_lognormal <- function(link = "identity", link_sigma = "log",
                             link_hu = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["hurdle_lognormal"]], "identity")
  fam_hurdle_lognormal(link, link_sigma, link_hu)
}

#' @rdname frmtmb-families
#' @export
zero_inflated_binomial <- function(link = "logit", link_zi = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["zero_inflated_binomial"]], "logit")
  fam_zi_binomial(link, link_zi)
}

#' @rdname frmtmb-families
#' @export
zero_inflated_beta <- function(link = "logit", link_phi = "log",
                               link_zi = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["zero_inflated_beta"]], "logit")
  fam_zi_beta(link, link_phi, link_zi)
}

#' @rdname frmtmb-families
#' @export
zero_one_inflated_beta <- function(link = "logit", link_phi = "log",
                                   link_zoi = "logit", link_coi = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["zero_one_inflated_beta"]], "logit")
  fam_zoi_beta(link, link_phi, link_zoi, link_coi)
}

#' @rdname frmtmb-families
#' @export
xbeta <- function(link = "logit", link_phi = "log", link_kappa = "log") {
  link <- link_arg_value(substitute(link), link, brms_mu_links[["xbeta"]],
                         "logit")
  fam_xbeta(link, link_phi, link_kappa)
}

#' @rdname frmtmb-families
#' @export
asym_laplace <- function(link = "identity", link_sigma = "log",
                         link_quantile = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["asym_laplace"]], "identity")
  fam_asym_laplace(link, link_sigma, link_quantile)
}

#' @rdname frmtmb-families
#' @export
zero_inflated_asym_laplace <- function(link = "identity", link_sigma = "log",
                                       link_quantile = "logit",
                                       link_zi = "logit") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["zero_inflated_asym_laplace"]],
                         "identity")
  fam_zi_asym_laplace(link, link_sigma, link_quantile, link_zi)
}

#' @rdname frmtmb-families
#' @param k For `huber()`: Huber's tuning constant, the residual size in
#'   units of `sigma` where the density stops being gaussian and becomes
#'   Laplace. It is FIXED, not estimated - the default 1.345 is
#'   `MASS::rlm()`'s, which gives 95% efficiency against a gaussian.
#' @details For `huber()` with group-level terms: the Laplace approximation
#'   of the marginal likelihood changes in steps where a residual crosses
#'   `k`, so the optimizer can stop on a lower piece of it, at code 0 and
#'   with no warning. On `y ~ x + (1 | g)` with 100 rows in 20 groups and
#'   heavy-tailed noise, 11 of 20 fits at each of two response scales
#'   stopped short of the best of 8 starts, by up to 0.188 and 0.272 in
#'   log-likelihood. Of these fits, 6 and 5 gave no warning.
#'
#'   `quadrature = TRUE` integrates the density itself. On the same 40
#'   fits it reached the maximum every time. It costs more: about 7 to 9
#'   times the Laplace fit on 100 rows in 20 groups, and 39 to 49 times on
#'   2000 rows in 100 groups. Use it for a scalar group-level term in the
#'   mean with the identity link. With a group-level term in `sigma`, such
#'   as `sigma ~ (1 | g)`, the fit stopped with "could not marginalize" on
#'   6 of 10 data sets at each of two scales; with `huber(link = "log")`
#'   and `(1 | g)`, on 4 of 5. On a fit with `quadrature = TRUE`,
#'   `predict()`, `fitted()`, `residuals()`, `frm_linpred(se.fit = TRUE)`
#'   and `marginaleffects::avg_slopes()` warn that they hold the group
#'   effects at their modes, and `vcov_cluster()` refuses the fit. Where
#'   quadrature does not apply, compare fits from several starts.
#' @export
huber <- function(link = "identity", k = 1.345, link_sigma = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["huber"]], "identity")
  fam_huber(link, k, link_sigma)
}

#' @rdname frmtmb-families
#' @export
sratio <- function(link = "logit", link_disc = "log",
                   threshold = "flexible") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["sratio"]], "logit")
  fam_sratio(link, link_disc, threshold)
}

#' @rdname frmtmb-families
#' @export
cratio <- function(link = "logit", link_disc = "log",
                   threshold = "flexible") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["cratio"]], "logit")
  fam_cratio(link, link_disc, threshold)
}

#' @rdname frmtmb-families
#' @export
acat <- function(link = "logit", link_disc = "log",
                 threshold = "flexible") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["acat"]], "logit")
  fam_acat(link, link_disc, threshold)
}

#' @rdname frmtmb-families
#' @export
von_mises <- function(link = "tan_half", link_kappa = "log") {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["von_mises"]], "tan_half")
  fam_von_mises(link, link_kappa)
}

#' @rdname frmtmb-families
#' @param levels For `categorical()`: the response's category labels, in
#'   the order that fixes the dpar names. Only needed when the family is
#'   built away from the data; [frm()] reads them off the response.
#' @export
categorical <- function(link = "logit", refcat = NULL, levels = NULL,
                        K = NULL) {
  link <- link_arg_value(substitute(link), link,
                         brms_mu_links[["categorical"]], "logit")
  categorical_link_check(link)
  refcat <- check_simplex_refcat(refcat, "categorical", allow_na = TRUE)
  if (!is.null(levels)) {
    levels <- as.character(levels)
    if (length(levels) < 2L || anyDuplicated(levels)) {
      frm_stop("categorical(levels =): needs at least two distinct category ",
               "labels", call. = FALSE)
    }
    return(fam_categorical_impl(levels, refcat, link))
  }
  if (!is.null(K)) {
    K <- check_ncat_arg(K, "categorical")
    fam <- fam_categorical_impl(as.character(seq_len(K)), refcat, link,
                                levels = NULL)
    # K builds the family away from the data; given data with K named
    # categories, the dpars take the categories' names, as brms (which
    # has no K) names them: muB, not mu2
    fam[["defer"]] <- k_defer(fam, K, function(formula, data) {
      lv <- tryCatch(categorical_levels(formula, data),
                     error = function(e) NULL)
      if (length(lv) == K) fam_categorical_impl(lv, refcat, link = link)
    })
    return(fam)
  }
  fam_categorical_deferred(link, refcat)
}

#' Check a `K =` argument of `categorical()` or `multinomial()`: one
#' whole number of at least two categories.
#'
#' @noRd
check_ncat_arg <- function(K, fname) {
  if (!is.numeric(K) || length(K) != 1L || is.na(K) || K < 2 ||
        K != round(K)) {
    frm_stop(fname, "(K =): needs at least two categories, given as one ",
             "whole number. Got ", arg_desc(K), call. = FALSE)
  }
  as.integer(K)
}

#' The links of one family, as `mu = identity; sigma = log`, in dpar
#' order.
#'
#' `summary()` and `print()` both show it. A coefficient is reported on
#' the LINK scale, and the family name alone does not say which scale
#' that is: every family in the roster now has more than one choice for
#' its mean, and most have one for each of their other parameters too.
#'
#' An ordinal family reports the distribution function its thresholds
#' are read through instead. Its `mu` really does carry an identity
#' link, so printing that would answer a question the reader did not
#' ask.
#'
#' @noRd
family_link_str <- function(fam, shown = character(0)) {
  ol <- fam[["ord_link"]]
  lk <- fam[["links"]]
  # a dpar the family holds at a default the user did not write, and
  # that brms does not name, unless a fit says it is modeled
  dp <- setdiff(fam[["dpars"]],
                setdiff(fam[["hidden_fixed_dpars"]] %||% character(0),
                        shown))
  if (!is.null(ol)) {
    # an ordinal mu's link is the identity; the cdf takes its place, and
    # a dpar beside mu (a hurdle's hu and disc) keeps its own
    rest <- setdiff(dp, "mu")
    more <- if (length(rest)) {
      paste0(rest, " = ", vapply(rest, function(d) {
        lk[[d]][["name"]] %||% "?"
      }, ""))
    }
    return(paste(c(paste0("cdf = ", ol[["name"]]), more), collapse = "; "))
  }
  if (!length(dp) || !length(lk)) return("")
  mx <- fam[["mix"]][["ord"]]
  nm <- vapply(dp, function(d) {
    # an ordinal mixture's mu<k> reports its component's cdf, as brms
    # reports mu1 = logit
    k <- if (!is.null(mx)) match(d, paste0("mu", seq_len(mx$K))) else NA
    if (!is.na(k)) return(mx$comps[[k]][["ord_link"]][["name"]] %||% "?")
    # a simplex family's category predictors report the joint link they
    # enter through, as brms reports mub = logit on a dirichlet fit
    if (!is.null(fam[["joint_link"]]) && d %in% fam[["primary_dpars"]]) {
      return(fam[["joint_link"]])
    }
    l <- lk[[d]]
    if (is.null(l)) NA_character_ else (l[["name"]] %||% NA_character_)
  }, character(1))
  keep <- !is.na(nm)
  if (!any(keep)) return("")
  paste(paste0(dp[keep], " = ", nm[keep]), collapse = "; ")
}

#' Print a family
#'
#' Prints the family, its link and each distributional parameter with
#' its link, in brms's layout: the first two lines are brms's, spacing
#' included, and a mixture opens with `Mixture` and names each
#' component with its own link.
#'
#' @param x A family.
#' @param links `TRUE` also prints brms's line per distributional
#'   parameter other than `mu`, "Link function of 'sigma' (if
#'   predicted): log"; a character vector prints those parameters only.
#' @param newline Print a blank line at the end, as brms does.
#' @param ... Unused; an argument given here is refused by name.
#' @return `x`, invisibly.
#' @examples
#' print(student(), links = TRUE)
#' print(mixture(gaussian(), exponential()))
#' @export
print.frmtmb_family <- function(x, links = FALSE, newline = TRUE, ...) {
  frm_check_dots(...)
  if (!(isTRUE(links) || isFALSE(links) ||
          (is.character(links) && !anyNA(links)))) {
    frm_stop("`links` must be TRUE, FALSE or the names of distributional ",
             "parameters, not ", arg_desc(links), call. = FALSE)
  }
  check_flag(newline, "newline")
  lk <- vapply(x[["links"]], function(l) {
    if (is.list(l)) l[["name"]] %||% "?" else as.character(l)
  }, "")
  comps <- x[["component_families"]]
  if (!is.null(comps)) {
    # brms's print.mixfamily: the word, then each component in turn
    cat("\nMixture\n")
    for (k in seq_along(comps)) {
      cat("\nFamily:", comps[[k]], "\n")
      cat("Link function:", lk[[paste0("mu", k)]], "\n")
    }
  } else {
    cat("\nFamily:", x[["family"]], "\n")
    cat("Link function:", x$link, "\n")
  }
  cat("Parameters: ", paste0(x[["dpars"]], " (", lk[x[["dpars"]]], ")",
                             collapse = ", "), "\n", sep = "")
  # a family over categories carries the reference it was given; a bare
  # placeholder's dpars do not show it yet
  if ("refcat" %in% names(x)) {
    cat("Reference category: ",
        if (is.na(x[["refcat"]])) "none (refcat = NA)" else x[["refcat"]],
        "\n", sep = "")
  }
  if (!isFALSE(links)) {
    dp <- setdiff(x[["dpars"]], "mu")
    if (is.character(links)) dp <- intersect(dp, links)
    for (d in dp) {
      cat("Link function of '", d, "' (if predicted): ", lk[[d]], "\n",
          sep = "")
    }
  }
  if (newline) cat("\n")
  invisible(x)
}

#' Validate `frmtmb_family(required_aterms =)`.
#'
#' Two spellings, because two things are being said. A character vector
#' is a conjunction: every value named must reach the density. A list
#' adds the disjunction: an element of length one is one required value,
#' and an element of length more than one is a set of spellings the
#' density reads ANY of. A family whose per-row datum arrives through
#' either of two addition terms needs the second form; without it the
#' refusal has to be hand-rolled inside `valid_y`, where it fires after
#' the frame is built and says nothing the framework can check.
#'
#' @noRd
check_required_aterms <- function(x) {
  ok <- function(z) {
    is.character(z) && length(z) >= 1L && !anyNA(z) && all(nzchar(z))
  }
  if (is.character(x)) {
    if (length(x) && !ok(x)) {
      frm_stop("frmtmb_family(required_aterms =) names addition-term ",
               "values, and one of the names it was given is missing or ",
               "empty.", call. = FALSE)
    }
    return(invisible(NULL))
  }
  # !is.object: a data frame is a list of character columns often
  # enough to be accepted by the test below and mean nothing here
  if (is.list(x) && !is.object(x) && all(vapply(x, ok, NA))) {
    return(invisible(NULL))
  }
  frm_stop("frmtmb_family(required_aterms =) names the addition terms the ",
           "density cannot do without: a character vector for the values it ",
           "needs ALL of, or a list whose length-one elements are required ",
           "and whose longer elements are alternatives, one of which must ",
           "be supplied. Got ", arg_desc(x), call. = FALSE)
}

#' Validate `frmtmb_family(accepts_aterms =)`.
#'
#' Membership is NOT checked against the addition-term registry: a
#' family may name a term its own package registers, and a package
#' registers from `.onLoad()` while a family object can be built in any
#' order. A name that no term ever carries costs nothing, while a name
#' checked too early would refuse a legitimate declaration.
#'
#' @noRd
check_accepts_aterms <- function(x) {
  if (is.null(x)) return(NULL)
  if (!is.character(x) || anyNA(x) || (length(x) && !all(nzchar(x)))) {
    frm_stop("frmtmb_family(accepts_aterms =) names the addition terms the ",
             "family takes, as a formula writes them and without ",
             "parentheses: c(\"weights\", \"trials\"). character(0) declares ",
             "a family that takes none, and NULL accepts every registered ",
             "term. Got ", arg_desc(x), call. = FALSE)
  }
  paren <- grepl("\\(", x, fixed = FALSE)
  if (any(paren)) {
    frm_stop("frmtmb_family(accepts_aterms =) names a term WITHOUT its ",
             "parentheses, because the name has to match the term however ",
             "many arguments it takes: write \"",
             sub("\\(.*$", "", x[paren][[1L]]),
             "\", not \"", x[paren][[1L]], "\"", call. = FALSE)
  }
  unique(x)
}

#' The addition terms a family takes, as a formula writes them: its
#' declared allow-list widened by what it requires, because a term the
#' density cannot do without is one it accepts.
#'
#' `NULL` means every term, which is what a family that declares no
#' allow-list keeps.
#'
#' @noRd
accepted_aterm_names <- function(fam) {
  acc <- fam[["accepts_aterms"]]
  if (is.null(acc)) return(NULL)
  req <- unlist(required_aterm_groups(fam[["required_aterms"]]),
                use.names = FALSE)
  sort(unique(c(acc, vapply(req %||% character(0), aterm_base, ""))))
}

#' Validate `frmtmb_family(se_dpar =)`: one dpar name, or `NA` for a
#' family whose whole scale is the known standard error.
#'
#' A location parameter is refused by name, because `se()` replaces the
#' residual SCALE and mapping out `mu` would delete the model.
#'
#' @noRd
check_se_dpar <- function(se_dpar, dpars, primary_dpars, family) {
  if (is.null(se_dpar)) return(NULL)
  if (length(se_dpar) != 1L ||
      !(is.character(se_dpar) || (is.logical(se_dpar) && is.na(se_dpar)))) {
    frm_stop("frmtmb_family(se_dpar =) names the ONE dpar that a known ",
             "standard error replaces, or is NA where it replaces none ",
             "because the whole scale is the known one; got ",
             arg_desc(se_dpar), call. = FALSE)
  }
  if (is.na(se_dpar)) return(NA_character_)
  if (!se_dpar %in% dpars) {
    frm_stop("frmtmb_family(se_dpar = \"", se_dpar, "\") names a dpar '",
             family, "' does not have (it has: ",
             paste(dpars, collapse = ", "),
             "). Name the scale se() replaces, or NA if it replaces none",
             call. = FALSE)
  }
  if (se_dpar %in% primary_dpars) {
    frm_stop("frmtmb_family(se_dpar = \"", se_dpar, "\") names a LOCATION ",
             "parameter of '", family, "'. se() carries a known standard ",
             "deviation, so it replaces a scale; mapping out the location ",
             "would leave the model with nothing to estimate", call. = FALSE)
  }
  se_dpar
}

#' The dpar a known `se()` replaces: the declaration if the family made
#' one, `NA_character_` where it declared that `se()` replaces nothing,
#' and NULL where it said nothing and has no `sigma` to fall back on.
#'
#' NULL is the case the parse-time guard refuses on, because an
#' undeclared family with a second free dpar cannot be told from one
#' whose second dpar is a shape the density reads.
#'
#' @noRd
family_se_dpar <- function(fam) {
  d <- fam[["se_dpar"]]
  if (!is.null(d)) return(d)
  if ("sigma" %in% fam[["dpars"]]) "sigma" else NULL
}

#' Whether a family EXPLICITLY declares that it reads an addition term.
#'
#' `accepted_aterm_names()` answers the allow-list's question - would
#' this term be IGNORED - and an undeclared family answers "no term is
#' ignored", which is why it returns NULL. This answers the opposite
#' question, and an undeclared family answers nothing: it is the test
#' for a term whose entire effect is inside the density, where the core
#' cannot act on the value by itself and reading it is the family's own
#' promise. `se()` is that term.
#'
#' @noRd
family_declares_aterm <- function(fam, term) {
  req <- unlist(required_aterm_groups(fam[["required_aterms"]]),
                use.names = FALSE)
  term %in% c(fam[["accepts_aterms"]] %||% character(0),
              vapply(req %||% character(0), aterm_base, ""))
}

#' Refuse an addition term the family does not declare.
#'
#' Runs at frame assembly, after every guard that can say something
#' specific about the pair, so a message here is the one nothing else
#' would have given.
#'
#' @noRd
check_accepted_aterms <- function(resp, av) {
  fam <- resp$family
  ok <- accepted_aterm_names(fam)
  if (is.null(ok)) return(invisible(NULL))
  # subset() and index() choose rows for every family and reach no
  # density, so no family declares them (R/subset.R)
  have <- setdiff(unique(c(names(resp$aterms), names(av))), row_aterms)
  bad <- setdiff(unique(vapply(have, aterm_base, "")), ok)
  if (!length(bad)) return(invisible(NULL))
  # cens() and trunc() reshape the likelihood when they are read, so
  # "would change nothing" is not their story: a family with a CDF that
  # leaves them out (bernoulli(), whose CDF only the one-step residuals
  # read) does not support them
  reshaping <- all(bad %in% c("cens", "trunc"))
  frm_stop(fam[["family"]], ": the addition term",
           if (length(bad) > 1L) "s " else " ",
           paste0("`", bad, "()`", collapse = ", "),
           if (reshaping) {
             paste0(if (length(bad) > 1L) " are" else " is",
                    " not supported for this family. ")
           } else {
             paste0(if (length(bad) > 1L) " are not ones" else " is not one",
                    " this family reads, so writing ",
                    if (length(bad) > 1L) "them" else "it",
                    " would change nothing about the fit. ")
           },
           if (length(ok)) {
             paste0("This family takes ",
                    paste0("`", ok, "()`", collapse = ", "), ".")
           } else {
             "This family takes no addition terms."
           },
           call. = FALSE,
           package = frm_family_package(fam))
}

#' `required_aterms` as the groups frame assembly checks: each element
#' is a set of addition-term values, at least one of which must reach
#' the density.
#'
#' A character vector is a conjunction, so each of its entries becomes a
#' group of one and the argument's original meaning is unchanged.
#'
#' @noRd
required_aterm_groups <- function(x) {
  if (is.null(x) || !length(x)) return(list())
  if (is.character(x)) return(as.list(x))
  lapply(x, as.character)
}

#' `exclusive_aterms` as the groups frame assembly checks: each element
#' is a set of addition-term VALUES that mean the same thing to the
#' density, at most one of which may be supplied.
#'
#' Spelled in values rather than in terms, so that it lines up with the
#' any-of groups of `required_aterms` it is usually the other half of:
#' `dec` and `vint1` are one datum under two spellings, while `vint2`
#' beside them is a second datum.
#'
#' A bare character vector is ONE set, which is the opposite of
#' `required_aterms`'s reading of the same shape. The two arguments say
#' different things about a list of names -- everything, versus at most
#' one thing -- so a shared convention would have made one of them
#' unwritable.
#'
#' @noRd
exclusive_aterm_groups <- function(x) {
  if (is.null(x) || !length(x)) return(list())
  if (is.character(x)) return(list(as.character(x)))
  lapply(x, as.character)
}

#' Validate `frmtmb_family(simplex_pars =)`.
#'
#' The name becomes a prior class, so a name frmtmb already gives
#' another meaning would let `set_prior(class = )` address two things
#' at once. `"sbhaz"` is allowed because it is brms's class for exactly
#' this, a family's baseline-hazard simplex. A dpar's name is refused for
#' the same reason: `set_prior(class = )` reads it as that dpar's.
#'
#' @noRd
check_simplex_pars <- function(x, extra_pars, dpars = character(0)) {
  if (is.null(x)) return(invisible(NULL))
  nm <- names(x)
  if (!is.character(x) || !length(x) || anyNA(x) || !all(nzchar(x)) ||
        is.null(nm) || anyNA(nm) || !all(nzchar(nm)) || anyDuplicated(nm)) {
    frm_stop("frmtmb_family(simplex_pars =) maps each simplex's brms name ",
             "to the extra parameter that holds its coordinates, as a named ",
             "character vector such as c(sbhaz = \"sbhaz_raw\"), with every ",
             "name given once. Got ", arg_desc(x), call. = FALSE)
  }
  taken <- intersect(nm, c(setdiff(frmtmb_prior_classes, "sbhaz"), dpars))
  if (length(taken)) {
    frm_stop("frmtmb_family(simplex_pars =): '", taken[[1L]], "' is a ",
             "prior class frmtmb already gives another meaning, so ",
             "set_prior(class = \"", taken[[1L]], "\") could not address ",
             "this simplex. Choose another name", call. = FALSE)
  }
  if (is.null(extra_pars)) {
    frm_stop("frmtmb_family(simplex_pars =) declares extra parameters as ",
             "simplexes, and this family has no extra_pars to declare",
             call. = FALSE)
  }
  invisible(NULL)
}

#' Check `simplex_pars` against what `extra_pars()` returns, at frame
#' assembly.
#'
#' `extra_pars` is a function of the data, so the names it gives exist
#' only once the response is in hand, and `frmtmb_family()` cannot check
#' them. A value that names none of them used to make a simplex of one
#' weight, which every simplex path then carried silently until a
#' contrasts error far from the cause.
#'
#' @noRd
check_simplex_extra <- function(fam, extras) {
  sp <- fam[["simplex_pars"]]
  if (is.null(sp)) return(invisible(NULL))
  for (nm in names(sp)) {
    par <- sp[[nm]]
    if (!par %in% names(extras)) {
      frm_stop("The ", fam[["family"]], " family declares simplex_pars = ",
               "c(", nm, " = \"", par, "\"), and its extra_pars() gives ",
               "no parameter called '", par, "'. It gives ",
               if (length(extras)) {
                 paste0("'", names(extras), "'", collapse = ", ")
               } else "none", call. = FALSE)
    }
    if (length(extras[[par]]) < 1L) {
      frm_stop("The ", fam[["family"]], " family declares '", par, "' a ",
               "simplex (simplex_pars = c(", nm, " = \"", par, "\")), and ",
               "extra_pars() gives it no coordinate: a simplex of D weights ",
               "has D - 1 coordinates, so it needs at least one",
               call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Validate `frmtmb_family(exclusive_aterms =)`.
#'
#' The cross-check against `required_aterms` is the one that earns its
#' place: a family whose conjunction demands two values and whose
#' exclusivity forbids them together has declared a model nobody can
#' fit, and every fit would then fail at frame assembly with a message
#' about the user's formula rather than about the family.
#'
#' Membership in the addition-term registry is NOT checked, for the
#' reason `check_accepts_aterms()` gives: a family may name a value from
#' a term its own package registers, and registration order is not
#' fixed.
#'
#' @noRd
check_exclusive_aterms <- function(x, required = character(0)) {
  bad <- function(why = NULL, set = NULL) {
    frm_stop("frmtmb_family(exclusive_aterms =) names sets of addition-term ",
             "VALUES that say the same thing to the density, so that at ",
             "most one of each set may be supplied: a character vector for ",
             "one set, or a list of them. Each set needs at least two ",
             "distinct values. ",
             if (is.null(why)) paste0("Got ", arg_desc(x)) else {
               paste0("Set ", set, " ", why)
             },
             call. = FALSE)
  }
  if (is.null(x) || (is.list(x) && !length(x)) ||
        (is.character(x) && !length(x))) {
    return(list())
  }
  if (is.object(x) || !(is.character(x) || is.list(x))) bad()
  # The RAW elements, before exclusive_aterm_groups() coerces them.
  # Validating the coerced value cannot fail for anything as.character()
  # accepts, so list(c(1, 2)) was taken and became c("1", "2"): a set
  # matching no addition-term value, and a rule that never fires. The
  # sibling required_aterms refuses that shape, and so must this.
  raw <- if (is.character(x)) list(x) else x
  for (i in seq_along(raw)) {
    z <- raw[[i]]
    if (!is.character(z)) {
      bad(paste0("is ", arg_desc(z),
                 ", and a set is a character vector of term values"), i)
    }
    if (anyNA(z) || !all(nzchar(z))) {
      bad("has a missing or empty value in it", i)
    }
    if (length(unique(z)) < 2L) {
      bad(paste0("has ", length(unique(z)),
                 " distinct value(s), and exclusivity needs two"), i)
    }
  }
  grps <- exclusive_aterm_groups(x)
  # A length-one required group is a value the density cannot do
  # without. Two of them inside one exclusive set is unsatisfiable.
  must <- unlist(Filter(function(g) length(g) == 1L,
                        required_aterm_groups(required)),
                 use.names = FALSE)
  for (g in grps) {
    clash <- intersect(g, must)
    if (length(clash) > 1L) {
      frm_stop("frmtmb_family(exclusive_aterms =) makes ",
               paste0("`", clash, "`", collapse = " and "),
               " mutually exclusive, and required_aterms demands both of ",
               "them, so no model could satisfy the family. Make them ",
               "alternatives instead: required_aterms = list(c(",
               paste0("\"", clash, "\"", collapse = ", "), ")).",
               call. = FALSE)
    }
  }
  grps
}

#' The exclusive sets a mixture keeps: the INTERSECTION of what its
#' components declare, not the sets they agree on exactly.
#'
#' The rule is that two spellings are interchangeable for the mixture
#' only if EVERY component treats them so, and set equality is stricter
#' than that in the direction that fails open. A component declaring
#' `c("dec", "vint1", "vint2")` beside one declaring `c("dec", "vint1")`
#' does treat `dec` and `vint1` as one datum; comparing whole sets found
#' them unequal, dropped the rule, and let the mixture take both
#' spellings together, which is the defect this argument exists to
#' close.
#'
#' Intersecting against EVERY set of each later component rather than
#' the best-matching one keeps a component that splits one set in two
#' from silently costing the mixture the half it still shares. Order
#' inside a kept set comes from the first component, so the refusal
#' names the spelling that component reads.
#'
#' @noRd
mixture_exclusive_aterms <- function(comps) {
  grps <- lapply(comps, function(f) {
    exclusive_aterm_groups(f[["exclusive_aterms"]])
  })
  if (!length(grps) || any(!lengths(grps))) return(list())
  keep <- grps[[1L]]
  for (gs in grps[-1L]) {
    nxt <- list()
    for (g in keep) {
      for (s in gs) {
        hit <- g[g %in% s]
        if (length(hit) >= 2L) nxt[[length(nxt) + 1L]] <- hit
      }
    }
    keep <- nxt
    if (!length(keep)) return(list())
  }
  # A set fully contained in another says nothing the larger one does
  # not, and two components can produce the same set by two routes.
  keep <- keep[!duplicated(lapply(keep, sort))]
  Filter(function(g) {
    !any(vapply(keep, function(h) {
      length(h) > length(g) && all(g %in% h)
    }, NA))
  }, keep)
}

#' `c("a", "b", "c")` as "a, b and c", for a message that has to list
#' an arbitrary number of names and still read as a sentence.
#'
#' @noRd
comma_and <- function(x) {
  if (length(x) < 2L) return(paste(x, collapse = ""))
  paste(paste(x[-length(x)], collapse = ", "), "and", x[[length(x)]])
}

#' Refuse two spellings of one datum supplied together.
#'
#' Runs immediately after the `required_aterms` check, because it is the
#' same declaration read the other way round: that one asks whether the
#' datum arrived at all, this one whether it arrived twice. Running it
#' here rather than with the allow-list keeps a family's own `valid_y`
#' from reporting on values the density was never going to read.
#'
#' @noRd
check_exclusive_aterms_supplied <- function(resp, av) {
  grps <- exclusive_aterm_groups(resp$family[["exclusive_aterms"]])
  if (!length(grps)) return(invisible(NULL))
  have <- unique(c(names(av), names(resp$aterms)))
  for (g in grps) {
    hit <- g[g %in% have]
    if (length(hit) < 2L) next
    # Group order is the declaration's own precedence, so the name kept
    # is the one the density actually reads.
    keep <- hit[[1L]]
    drop <- hit[-1L]
    frm_stop(resp$family[["family"]], ": ",
             comma_and(paste0("`", hit, "`")),
             " are spellings of the same datum for this family, and this ",
             "response supplies ",
             if (length(hit) > 2L) "all of them" else "both",
             ". The density reads `", keep, "` and would ignore ",
             comma_and(paste0("`", drop, "`")),
             ", so they could disagree with nothing to say so. Keep ",
             aterm_spelling(keep), " and drop ",
             comma_and(vapply(drop, aterm_spelling, "")),
             ".", call. = FALSE,
             package = frm_family_package(resp$family))
  }
  invisible(NULL)
}

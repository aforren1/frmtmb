# brms-style prior specification: the vocabulary (set_prior, prior,
# the prior_* constructors, brmsprior translation) and the fit-route
# machinery that resolves it for frm()'s MAP penalty, frm_simulate()
# and par_template(). The sampling-only side (default priors,
# non-centering, the tmbstan bridge) is in the frmtmb.sample package;
# the resolution machinery below is exported for it to reach.

#' Set up priors brms-style
#'
#' Builds prior specifications with brms spelling:
#' `set_prior("normal(0, 5)", class = "b")`. Combine several with `+` or
#' `c()`. Distributions: `normal(mu, sd)`, `student_t(df, mu, sd)`,
#' `cauchy(mu, sd)`, `exponential(rate)`, `logistic(mu, s)`,
#' `gamma(shape, rate)`, `inv_gamma(shape, scale)`, `beta(a, b)`,
#' `uniform(lb, ub)`, `lognormal(mu, sd)`, `lkj(eta)`, `dirichlet(alpha)`;
#' an empty string sets bounds only.
#'
#' Classes and their scales:
#' - `"b"`: population-level coefficients of `dpar` (default: the
#'   location parameters), excluding the intercept; narrow to one
#'   coefficient with `coef`. Link scale.
#' - `"Intercept"`: the intercept of `dpar`, at the MEAN of that
#'   sub-formula's predictors, which is the intercept brms's own
#'   `Intercept` prior constrains. Link scale. See Where an intercept
#'   prior lands. On an ordinal family the thresholds are the intercept,
#'   here as in brms, so this class addresses the whole threshold
#'   vector; see Ordinal thresholds.
#' - `"sd"`: random-effect standard deviations, on
#'   the NATURAL sd scale with the log-Jacobian applied, so
#'   `set_prior("exponential(1)", class = "sd")` means what it says;
#'   narrow with `group`, and to one coefficient's standard deviation
#'   with `group` and `coef` (`coef = "x"` for the `x` column of
#'   `(1 + x | g)`, as [default_prior()] lists it). See Group-level
#'   standard deviations. As in brms, `resp`, `dpar` and `nlpar` select
#'   the standard deviations of that response, distributional parameter
#'   and nonlinear parameter only, and leaving one empty selects the
#'   empty one: with no `dpar` the specification reaches the location
#'   parameter's blocks and not a `phi ~ (1 | g)` block, and in a
#'   multivariate model a specification with no `resp` reaches nothing
#'   and is refused. A block that spans several predictors,
#'   `(1 | q | g)` in both `mu` and `sigma`, is the one exception, as it
#'   is in brms: there a specification that leaves a field empty reaches
#'   every standard deviation of the block, and a more specific one
#'   takes over its own.
#' - `"cor"`: the CORRELATION of a random-effect block, as a whole.
#'   `lkj(eta)` only, and it addresses a BLOCK the way class `"sd"`
#'   does, by `group`; `set_prior("lkj(2)", class = "cor")` covers every
#'   correlated block of the model, which is brms's spelling. It takes
#'   no `dpar` and no `nlpar`, as in brms. See The LKJ prior below.
#' - `"ar"`, `"ma"`, `"cosy"`, `"cortime"`: the R-side residual
#'   correlation of an `ar()`, `ma()`, `arma()`, `cosy()` or `unstr()`
#'   term, under brms's own class names. `"ar"`, `"ma"` and `"cosy"`
#'   take an ordinary density on the NATURAL coefficient with that
#'   map's Jacobian applied, as class `"sd"` does; `"cortime"` takes
#'   `lkj(eta)` on an `unstr()` time correlation as a whole. Narrow to
#'   one response with `resp`. See Residual correlation below.
#' - `"rescor"`: the residual correlation BETWEEN responses of a
#'   multivariate model (`set_rescor(TRUE)`), as a whole. `lkj(eta)`
#'   only, as brms spells it, and no `resp`, `coef` or `group`.
#' - `"lncor"`: the correlation matrix of the log ratios of a
#'   [logistic_normal()] response with three or more categories, as a
#'   whole, brms's class of the same name. `lkj(eta)` only.
#' - `"delta"`: the distance between neighboring thresholds of an
#'   ordinal family with `threshold = "equidistant"`, brms's class of
#'   the same name, on its own scale; `group` selects the vector of one
#'   level of `thres(gr = )`. See Ordinal thresholds.
#' - `"simo"`: the simplex of one `mo()` term, `dirichlet(alpha)` only,
#'   addressed by brms's coef: the term's label with `1` appended
#'   (`"mox1"`, `"mox:fb1"`, as [get_prior()] lists them), and by `dpar`
#'   for a term outside the location parameter. `alpha` is one number
#'   or one per weight. On a MAP fit the density carries the Jacobian of
#'   the coordinates the simplex is held in, so the mode under
#'   `dirichlet(a)` is the mode of `dirichlet(a + 1/2)` on the weights,
#'   pulled further toward the uniform simplex; see "Monotonic effects"
#'   in [frm()].
#' - `"sbhaz"`: the baseline-hazard simplex of a `cox()` response
#'   (frmtmb.survival), or the simplex a family declares under that name
#'   (`frmtmb_family(simplex_pars =)`); `dirichlet(alpha)` only, brms's
#'   class of the same name; no `coef`.
#' - `"meanme"`, `"sdme"`, `"corme"`: the hyperparameters of the latent
#'   values of [me()][frmtmb-me] terms, brms's classes of the same
#'   names. `"meanme"` is a density on the latent mean, `"sdme"` one on
#'   the latent standard deviation itself, with the log-Jacobian of the
#'   log map, as class `"sd"`. `coef` names one `me()` variable as
#'   [default_prior()] lists it (`"mex"` for `me(x, sdx)`), and neither
#'   class takes a `group`. `"corme"` takes `lkj(eta)` on the
#'   correlation matrix of the `me()` terms that share a `gr =`, as a
#'   whole: `group` selects the `gr =` variable, and no `coef`. The
#'   three take no `resp`, `dpar` or `nlpar`, because one set of latent
#'   values serves the whole model.
#' - `"theta"`: the mixing weights of a [mixture()], as one simplex,
#'   brms's class of the same name. `dirichlet(alpha)` only, with
#'   `alpha` one number or one per component, and no `coef`, `group`,
#'   `dpar`, `nlpar`, `lb` or `ub`. It exists where no weight has a
#'   formula or a fixed value, as in brms. See Mixture weights.
#' - `"thetacov"`: frmtmb's own class, for the internal covariance
#'   parameters that no brms class names, on the internal scale: a
#'   `toep()` correlation, the parameter of a covariance structure an
#'   extension registers (a `car()` dependence), and a residual term's
#'   parameter without an interval. `coef` names one by its internal
#'   name (`"theta_12"`, `"thetaac_1"`), as [default_prior()] lists
#'   it; with no `coef` the class covers every random-effect parameter
#'   of that kind. A parameter that a class reaches has that class as
#'   its one slot, as in brms, which has no class for these parameters:
#'   a standard deviation (`"sd"`, `"sdgp"`), a `gp()` length scale
#'   (`"lscale"`), a correlation an LKJ density fits (`"cor"`), a
#'   residual correlation (`"rescor"`, `"ar"`, `"ma"`, `"cosy"`,
#'   `"cortime"`, frmtmb.spatial's `"lagsar"`), the SD of a latent
#'   residual (`"sderr"`). Its internal row is not listed, and a
#'   class `"thetacov"` prior on it is refused with the class to use.
#' - a DISTRIBUTIONAL parameter's own name (`"sigma"`, `"shape"`,
#'   `"phi"`, `"zi"`, `"nu"`, ...): a density on that parameter ITSELF,
#'   on its NATURAL scale, with the inverse link's log-Jacobian
#'   applied, so `set_prior("student_t(3, 0, 2.5)", class = "sigma")`
#'   means what it says. Available where the parameter has no predictor
#'   of its own; see A distributional parameter's own class.
#'
#' In a MULTIVARIATE model, every specification of class `"b"`,
#' `"Intercept"`, `"sd"`, `"ar"`, `"ma"`, `"cosy"` or `"cortime"`, and
#' every distributional parameter's own class, names its response with
#' `resp`, and so does class `"theta"`. A specification without `resp`
#' is refused, as brms refuses it: write one specification per
#' response. Classes `"rescor"`, `"cor"` and `"thetacov"` take no
#' `resp`: brms keys a correlation prior by `group` alone and refuses
#' `"cor"` with `resp`, and so does frmtmb. On a model with ONE
#' response, `resp` is refused, as in brms.
#'
#' One spelling is frmtmb's own, and brms refuses it:
#' `"Intercept"` with `nlpar`, which is stored as brms's slot of the same
#' parameter, class `"b"` with `coef = "Intercept"` and that `nlpar`
#' (see Nonlinear parameters). A centered intercept has one slot, class
#' `"Intercept"`: class `"b"` with `coef = "Intercept"` there is
#' refused, as brms refuses it. A class `"b"`
#' specification that reaches no coefficient, because the predictor it
#' names has no population-level slope (`y ~ 1`), is refused, as in
#' brms. In the same way, a class
#' `"b"` or `"Intercept"` specification on a NONLINEAR location names
#' its nonlinear parameter with `nlpar`; see Nonlinear parameters.
#' And where a family's location is SEVERAL distributional parameters,
#' as in [categorical()], [multinomial()] and [mixture()], a class
#' `"b"`, `"Intercept"` or `"sd"` specification names one of them with
#' `dpar` (`"mub"`, `"mu1"`), and [default_prior()] lists the rows that
#' way, as brms does.
#'
#' Two specifications for the same slot (the same class, coef, group,
#' resp, dpar and nlpar) are refused wherever a prior is passed in, as
#' brms refuses them; that includes a density followed by a bounds-only
#' specification, so write the density and its bounds in one call.
#' When specifications for DIFFERENT slots reach the same parameter,
#' the more specific one applies whatever order they are written in, as
#' in brms: a `coef` specification over its class, and a `group`
#' specification over a class-wide `"sd"` or `"cor"` one. No
#' parameter has two classes: each is reached by one class, and the
#' other spelling is refused, so the order between classes decides
#' nothing.
#' `lb`/`ub` become hard bounds. See Hard bounds.
#'
#' @section Group-level standard deviations:
#' `set_prior(class = "sd", group = "g", coef = "x")` puts the density
#' on one standard deviation: that of the `x` column of the `g` block.
#' brms puts the same prior on `sd_g__x`. The other standard deviations
#' of the block keep the prior of the group or of the class. A `coef`
#' without a `group` is refused, because brms has no such row.
#'
#' The density is on the standard deviation itself, with the
#' log-Jacobian of the log map. frmtmb holds a correlated block as log
#' standard deviations and separate correlation parameters. It does not
#' hold a Cholesky factor. So each standard deviation is one parameter,
#' and the prior on it is exact. The prior does not change the
#' correlations. A class `"cor"` prior addresses those. In a Student-t
#' block (`gr(g, dist = "student")`), the parameter is the scale. That
#' is also what brms's `sd` is in that term.
#'
#' Some structures give their columns one shared standard deviation,
#' for example `homdiag()`, `ar1()` and `homcs()`. They have no standard
#' deviation per coefficient. A `coef` that names one of their columns
#' is refused by name. Drop the `coef` to put the prior on the shared
#' standard deviation. A block of another response, distributional
#' parameter or nonlinear parameter does not cause this refusal.
#'
#' The group labels are brms's. A nested `(1 | g1/g2)` has the groups
#' `g1` and `g1:g2`. A multi-membership `(1 | mm(m1, m2))` has the group
#' `mmm1m2`. [default_prior()] lists them so.
#'
#' @section Where an intercept prior lands:
#' brms centers its design matrix and constrains the intercept at the
#' MEAN of the predictors, recovering the reported one as
#' `b_Intercept = Intercept - dot_product(means_X, b)`. frmtmb
#' parameterizes by the intercept at zero and evaluates a class
#' `"Intercept"` density at `b0 + means_X'b`, so the two packages
#' constrain the same quantity. The map between the two
#' parameterizations is unit triangular and carries no Jacobian.
#'
#' This matters whenever a predictor is not centered. On
#' `Reaction ~ Days`, where `mean(Days)` is 4.5, the intercept at zero
#' is strongly correlated with the slope and the intercept at the mean
#' is orthogonal to it, so a prior on the first biases the slope and a
#' prior on the second does not. Earlier releases used the intercept
#' at zero, and `brms::get_prior()`'s own default there moved the slope
#' by 0.068 standard errors; it now moves it by 0.00003.
#'
#' Every sub-formula with an intercept is centered separately, as brms
#' does (`means_X`, `means_X_sigma`, ...). A NONLINEAR parameter's
#' sub-formula is not centered on either side, and neither are a
#' smooth's unpenalized columns or a `mo()` term, which sit outside
#' brms's `Xc` as well. To put a density on the intercept at zero, name
#' it as a coefficient instead: `class = "b", coef = "Intercept"`.
#' A formula written `0 + Intercept + x`, or `bf(center = FALSE)`, makes
#' that the intercept's only prior slot, as brms does: the intercept is
#' then class `"b"` and a class `"b"` prior without a coef reaches it
#' too, while class `"Intercept"` has no slot and is refused.
#'
#' @section Ordinal thresholds:
#' `cumulative()`, `sratio()`, `cratio()` and `acat()` have no intercept
#' column: the thresholds replace it. brms priors them as its
#' `Intercept` class and so does frmtmb, so
#' `set_prior("student_t(3, 0, 2.5)", class = "Intercept")` on an
#' ordinal model addresses the whole threshold vector. It addresses the
#' THRESHOLDS, at the mean of the predictors (at zero under
#' `bf(center = FALSE)`, as in brms), with the log-Jacobian of
#' the map from frmtmb's internal storage. `cumulative()` holds
#' `(tau_1, log increments)`, which is the same map Stan's `ordered`
#' type applies to brms's ordered thresholds. `sratio()`, `cratio()` and
#' `acat()` hold the thresholds themselves, which brms declares as an
#' unconstrained vector, so there is no Jacobian. `lb`/`ub` are refused
#' there, because one number cannot box a whole vector of thresholds.
#'
#' One threshold is addressed by its number, as brms lists it:
#' `set_prior("normal(0, 1)", class = "Intercept", coef = "2")` is a
#' density on the second threshold, and it replaces a class-wide
#' density there and only there. The vector stays one entry, so the
#' log-Jacobian of `cumulative()`'s map enters once. Under
#' `thres(gr = )` a threshold is named by its level and its number,
#' `group = "a", coef = "2"`. brms has no per-threshold parameter
#' under `threshold = "equidistant"`, and the row is refused there, as
#' in brms.
#'
#' The threshold structure changes what class `"Intercept"` addresses,
#' as it does in brms. Under `threshold = "equidistant"` it is the
#' first threshold alone, at the mean of the predictors, and class
#' `"delta"` is the distance between thresholds: on `delta` itself,
#' with the log-Jacobian of the log that `cumulative()` and
#' `hurdle_cumulative()` hold it on, since brms bounds it below by 0
#' there. Under `threshold = "sum_to_zero"` class `"Intercept"` is
#' refused: brms's prior there is on thresholds it declares before
#' centering them, whose common location only that prior places, and
#' frmtmb estimates the centered thresholds directly, so the parameter
#' does not exist.
#'
#' @section Hard bounds:
#' `lb`/`ub` are how a box constraint is written. A specification may
#' carry bounds alone (`prior = ""`), a distribution alone, or both. A
#' bounds-only specification for a slot another specification already
#' gives a density is refused as a duplicate, as in brms; a bound on a
#' coefficient beside a class-wide density is a different slot and
#' boxes that coefficient under the class density.
#'
#' A bound is addressed exactly like the distribution beside it, so
#' `set_prior("", nlpar = "guess", lb = 0, ub = 1)` bounds the nonlinear
#' parameter `guess`, and `dpar`, `resp`, `group` and `coef` narrow a
#' bound the same way they narrow a density. As with a distribution,
#' class `"b"` with `nlpar` covers EVERY coefficient of that parameter;
#' `coef` picks out one.
#'
#' A bound on one coefficient is frmtmb's own on [frm()], a box on the
#' maximum-likelihood fit. brms refuses it ("Prior argument 'coef' may
#' not be specified when using boundaries."), and so does
#' `frmtmb.sample::frm_sample()`, which samples brms's model: there a
#' bound goes on the class row.
#'
#' A density with a bounded support that is positive at the end of it
#' (`uniform()`, `exponential()` at 0) and no bound of its own is boxed
#' to that support, because the density is zero outside it. This covers
#' a slope (class `"b"`), an intercept that is not centered, and a
#' distributional parameter's own class (`class = "sigma"`), each on
#' the scale of its density; it does not cover a centered intercept
#' (class `"Intercept"`, of `mu` or of a distributional parameter's
#' formula), whose density is about the intercept at the predictor
#' means. brms warns about such a prior and asks for `lb` and `ub`;
#' frmtmb gives the same warning and the fit those bounds give. A
#' density that is zero or infinite at the end (`beta(2, 2)`,
#' `lognormal()`, `gamma(0.5, 1)`) is not boxed. A bound of your own at
#' such an end works as follows. [frm()] fits in the closed box first,
#' so a maximum inside the box is the one the box gives. Where that run
#' stops on such an end, or fails beside it, frm() runs again in the
#' coordinate `u` with the coefficient `lb + exp(u)` (`ub - exp(u)` for
#' an upper bound, a logit between two), where the end is out of reach.
#' The objective is not changed, so there is no Jacobian, as in brms's
#' optimizing. Where the density is zero at the end, as `lognormal()`
#' with `lb = 0`, the posterior is zero there, and this run stops at the
#' mode. Where the density is infinite at the end, as `gamma(0.5, 1)`
#' with `lb = 0`, frm() evaluates the log posterior toward that end.
#' Where the fit ends beside the end and the log posterior rises at
#' every point down to the nearest double, past the best fit found, the
#' posterior has no maximum, and frm() refuses the fit; where it rises
#' without that proof, the best point found is returned at code 1 with
#' a warning. Where the fit ends inside and the log posterior at the
#' nearest double past the end is higher, the fit is a local mode, and
#' a warning of class `frmtmb_prior_unbounded_local` says so. A fit that
#' stops where the objective is not finite is reported as not converged.
#'
#' A bound that goes through a link (`lb` on `class = "sigma"` under its
#' log link) is moved inside until the inverse link takes it inside the
#' bound, so that the parameter at the bound is inside the density's
#' support: `plogis(qlogis(0.3))` is 0.30000000000000004. A bound that
#' no value maps inside is refused by name.
#'
#' `lb`/`ub` on class `"Intercept"` is refused where that intercept is
#' centered, that is, where its formula has predictors whose means are
#' not zero. brms bounds the intercept at the predictor means, and so
#' would the class's density (see Where an intercept prior lands), but
#' frm() holds the intercept at zero, and a box on it would bound a
#' different number. Center the predictors, or bound the intercept at
#' zero with `bf(..., center = FALSE)` and `class = "b"`,
#' `coef = "Intercept"`.
#'
#' The scale is the parameter's own: class `"sd"` bounds a standard
#' deviation on the sd scale (frmtmb stores its log), classes `"ar"`,
#' `"ma"` and `"cosy"` bound the natural coefficient of a residual
#' structure, and class `"thetacov"` bounds an internal covariance
#' parameter itself, one position at a time with `coef = "theta_12"`,
#' where no class reaches that parameter (see class `"thetacov"` above).
#' A correlation takes no bound, as in brms: a correlation matrix's
#' entries are not free of one another, and brms writes a Stan program
#' that does not parse for `lb` on class `"cor"`. Everything else is
#' bounded on the
#' internal (link) scale, so a bound on a log-linked dispersion is a
#' bound on its logarithm.
#'
#' In [frm()] a bound is a box constraint handed to the optimizer; in
#' `frmtmb.sample::frm_sample()` it becomes one of Stan's constrained
#' transforms. Both take this spelling and no other: the `lower`/`upper`
#' arguments of releases before 0.49 are gone rather than aliased, and a
#' call still using them fails as an unused argument. Every outer
#' parameter they could reach has a class here, down to a single
#' internal covariance parameter.
#'
#' Where the two spellings differed, this one broadcasts: a bound
#' carried by `nlpar =` covers every coefficient of that parameter, the
#' way a prior does, and `coef` narrows it to one. When a class-wide
#' and a coefficient-specific specification both bound a parameter, the
#' coefficient-specific one applies.
#'
#' @section Residual correlation:
#' On a family with no residual `y - mu` these terms are brms's latent
#' residuals ([frmtmb-autocor]), and class `"sderr"` is the standard
#' deviation of the latents, written and carried as class `"sd"` is. Their
#' coefficients take the classes below, on brms's intervals: (-1, 1) on `ar`
#' and `ma`, each entry on its own under `cov = FALSE`, and (0, 1) on `cosy`.
#'
#' frmtmb holds an `ar()`, `ma()`, `arma()`, `cosy()` or `unstr()`
#' residual block in one unconstrained vector, chosen so the optimizer
#' cannot step outside the stationary and invertible region. A prior is
#' still written about the parameter brms names, and carried onto that
#' vector with the log Jacobian of the map, exactly as class `"sd"`
#' carries a density on a standard deviation onto its logarithm. So
#' `set_prior("normal(0, 0.5)", class = "ar")` is a density on the AR
#' coefficient itself, and `summary()` reports the parameter the prior
#' was written about.
#'
#' Bounds behave the same way where the map allows it. A first-order
#' `ar`, `ma` or `cosy` coefficient is a monotone function of one
#' internal parameter, so `lb`/`ub` map exactly onto a box. At order two
#' and above they do not: `ar[1]` is a function of every internal
#' parameter of the block at once, so no box in internal space is the
#' box asked for, and `lb`/`ub` are refused rather than approximated.
#' Little is lost, because the parameterization already guarantees
#' stationarity and invertibility, which is what such a bound is usually
#' for, and brms's `cov = TRUE` form is of order one only. Under
#' `cov = FALSE` the coefficients are unconstrained and are the internal
#' parameters, so `lb`/`ub` apply at any order, as in brms. A bound at
#' an end of the parameter's own interval, such as brms's `lb = -1` on a
#' first-order `ar`, bounds nothing and is accepted, so a
#' [default_prior()] table can be passed back as `prior =`.
#'
#' `cosy` is bounded below at `-1/(d - 1)` for `d` time points, where a
#' compound-symmetric matrix stops being positive definite, and a bound
#' outside that window is refused rather than clamped. brms bounds
#' `cosy` on `[0, 1]` instead, so a negative estimate here has no brms
#' counterpart. `frmtmb.sample::frm_sample()` samples `cosy` on brms's
#' `[0, 1]`: its default prior there is brms's flat one, and a `cosy`
#' prior that sets no `lb` keeps `lb = 0`, as brms keeps the bound it
#' declares. `default_prior(route = "sample")` lists that interval, and
#' the default route lists frm()'s window.
#'
#' Under a `cov = TRUE` `ar()`, `ma()` or `arma()`, `sigma` is the
#' innovation sd, as in brms ([frmtmb-autocor]). So a prior on class
#' `"sigma"`, its `lb` and `ub`, and under `sigma ~ x` a prior on the
#' intercept of `sigma` (`class = "Intercept", dpar = "sigma"`, the log
#' innovation sd), are brms's priors on the same parameter.
#'
#' @section Mixture weights:
#' A [mixture()] with no formula and no fixed value on any of its
#' weights `theta1 ... thetaK` has one simplex of weights, as in brms.
#' Class `"theta"` puts a Dirichlet density on that simplex:
#' `set_prior("dirichlet(2)", class = "theta")`, or one concentration
#' per component in component order, `"dirichlet(c(5, 1, 1))"`. In a
#' multivariate model, `resp` names the response. [default_prior()]
#' lists the row, with brms's `dirichlet(1)` on `route = "sample"`.
#'
#' frmtmb holds the weights as `K - 1` log ratios against one
#' reference component. In [frm()], the density is the density of
#' these log ratios: the Dirichlet on the weights times the Jacobian of
#' the softmax, which is the product of the weights. Up to a constant,
#' it is `sum(alpha_k * log(w_k))`. That is also the density that
#' frmtmb.sample's `frm_sample()` samples, so the MAP fit is the mode of
#' the posterior the sampler draws from. Thus the MAP fit under
#' `dirichlet(alpha)` maximizes the likelihood times
#' `dirichlet(alpha + 1)` on the weights, and `dirichlet(1)` pulls the
#' weights toward equal values.
#' Every concentration above 0 gives a maximum. Without a class
#' `"theta"` prior, frm() applies no density to the weights, and the
#' row of `route = "fit"` shows `(flat)`.
#'
#' A weight with a formula of its own (`theta1 ~ x`) or a fixed value
#' (`theta1 = 0.3`) removes the simplex, and class `"theta"` is then
#' refused, as in brms. One weight is never a class: `class = "theta1"`
#' is refused where the weights are a simplex, as brms refuses it. A
#' weight with a formula takes a prior on its linear predictor, as
#' class `"Intercept"` or `"b"` with `dpar = "theta1"`.
#'
#' @section The LKJ prior:
#' `lkj(eta)` is the density `det(C)^(eta - 1)` over a block's
#' correlation matrix `C`, normalized: `eta = 1` is uniform over
#' correlation matrices, larger `eta` concentrates toward the identity.
#' frmtmb holds a correlation as an unconstrained row-normalized
#' Cholesky parameter rather than as `C`, so the density is carried onto
#' those parameters with the exact Jacobian of that map (the derivation
#' is in the source of `R/priors.R`; `tests/testthat/test-lkj.R` checks
#' the sampled correlations against the closed-form LKJ marginals). The
#' prior a FLAT correlation parameter carries instead is
#' `(1 - rho^2)^(-3/2)`, which is improper.
#'
#' It fits `us()` and `gr(cov = )` blocks of two or more terms, which
#' hold a whole correlation matrix, and the one-parameter structures
#' `cs()`, `ar1()` and `hetar1()`, whose single bounded correlation
#' takes the LKJ marginal `(1 - rho^2)^(eta - 1)` with that structure's
#' own Jacobian. A `cs()` correlation is bounded below at `-1/(d - 1)`,
#' where a compound-symmetric matrix stops being positive definite, and
#' the density is renormalized over that window. `toep()` is refused:
#' its parameterization is not positive definite everywhere, so it has
#' no correlation matrix to put a density on.
#'
#' @section Nonlinear parameters:
#' `nlpar` addresses one parameter of an `nl = TRUE` formula, brms's
#' spelling: `set_prior("normal(5000, 1000)", nlpar = "ult")`, or
#' `prior(normal(5000, 1000), nlpar = "ult")`. Class `"b"` there covers
#' EVERY coefficient of that parameter, its intercept included, because
#' a nonlinear parameter's sub-formula is not centered and brms holds
#' its intercept in the same coefficient vector as its slopes. That is
#' why the vignette spelling above lands on `ult_(Intercept)` rather
#' than on nothing. Narrow to one column with `coef` (`"Intercept"` and
#' `"(Intercept)"` both name the intercept), or write
#' `class = "Intercept", nlpar = "ult"`, which frmtmb stores as that
#' same slot, class `"b"` with `coef = "Intercept"`, so the two
#' spellings are one slot; brms does not take the second. `nlpar` narrows
#' class `"sd"` to the random-effect blocks of that parameter as well.
#' Class `"cor"` takes no `nlpar` and no `dpar`, as in brms: a
#' correlation prior is keyed by `group` alone.
#'
#' A class `"b"` or `"Intercept"` specification without `nlpar` does not
#' reach a nonlinear parameter. On a model whose location is nonlinear,
#' such a specification addresses no parameter, and it is refused, as
#' in brms. A distributional parameter keeps its own spelling there:
#' `set_prior("student_t(3, 0, 2.5)", class = "sigma")` needs no
#' `nlpar`.
#'
#' A prior with a location places [frm()]'s `start` for a nonlinear
#' parameter. `normal()`, `student_t()` and `cauchy()` all carry one,
#' and where `start` does not set a nonlinear coefficient, that
#' coefficient begins at the prior's location, reported in a message.
#' Other parameters keep their usual starts: a prior is a penalty, not
#' a claim about where to begin. Without a located prior a nonlinear
#' model still needs `start`, because `frm()` evaluates the objective
#' AT the starting values; [par_template()] names them.
#'
#' `resp` picks one response of a multivariate model, and a nonlinear
#' parameter of one response is addressed with both `resp` and
#' `nlpar`.
#'
#' @section Translating a brms prior:
#' `frm(prior = )` takes a `brmsprior` object directly, whether it came
#' from `brms::set_prior()`, `brms::prior()` or `brms::get_prior()`. A
#' row applies whatever its `prior` string says, which is brms's own
#' rule; an empty string is brms's flat default and applies nothing.
#' The `source` column is not read. Earlier releases dropped rows marked
#' `source == "default"` were dropped, which lost a prior the user had
#' edited into a `get_prior()` table in place, because brms does not
#' update `source` after that edit.
#'
#' **A specification means here what the same words mean in brms.**
#' Every class brms writes that frmtmb can honor is a class
#' `set_prior()` takes under the same name and with the same meaning,
#' so a table and a hand-written specification reach one code path:
#' - `b`, `Intercept`, `sd`, `cor`, `ar`, `ma`, `cosy`, `cortime` and
#'   `rescor` are frmtmb's own class names and keep their meaning.
#' - a DISTRIBUTIONAL parameter's own class (`sigma`, `shape`, `phi`,
#'   `nu`, `kappa`, `sigma1`, ...) is a density on that parameter
#'   ITSELF, through the dpar's inverse link with that map's
#'   log-Jacobian, which is the change of variables class `"sd"`
#'   performs. A bound travels with it, so `lb = 0` on a log-linked
#'   dispersion becomes no constraint rather than a floor of 1.
#' - `simo`, `sbhaz` and `theta` keep their meaning too: a `dirichlet()`
#'   on a `mo()` simplex, on a `cox()` baseline and on a mixture's
#'   weights. So do `meanme`, `sdme`
#'   and `corme`, the hyperparameters of a `me()` term, brms's `lkj(1)`
#'   default on `corme` included.
#' - `sds` is the standard deviation of a smooth's penalized part, brms's
#'   class of the same name. `coef` names one smooth term as
#'   [default_prior()] lists it (`"s(x)"`, `"t2(x, z)"`,
#'   `"s(x, by = f)"`), and a term with several standard deviations
#'   (a `t2()` or a by-smooth) takes the density on each of them, as in
#'   brms. Class `"sd"` does not reach a smooth.
#' - `theta1`/`theta2`, `sdcar` and `car` are refused by
#'   name, each saying where frmtmb keeps that quantity instead. A
#'   refusal is deliberate: translating one of them would produce a
#'   different model rather than no model.
#' - a `coef` on a `sd` or `cor` row is refused for the same reason.
#'   brms narrows such a row to one coefficient of a block; frmtmb
#'   resolves those classes per BLOCK, so applying the row without its
#'   `coef` would put the density on every standard deviation of the
#'   block, which is a wider prior than the one written. `coef` on
#'   class `"b"` narrows as it does in brms and is unaffected.
#'
#' Every refused row of a table is named in ONE message, because a table
#' is edited as a whole and stopping at the first bad row costs a round
#' trip per bad row.
#'
#' brms's `tag` and `check` have no counterpart: `tag` names a prior
#' for reuse inside a Stan program, and `check` passes an unchecked
#' string through to one. frmtmb compiles no Stan program, so both are
#' omitted rather than accepted and ignored.
#'
#' @section A distributional parameter's own class:
#' A distributional parameter has TWO spellings, and which one applies
#' is decided by the model rather than by taste. They are brms's own
#' two, and brms accepts each only on the model the other does not:
#'
#' \describe{
#'   \item{`class = "sigma"`}{a density on sigma ITSELF, on its natural
#'     scale. Available when sigma has no predictor of its own, which
#'     is the model where sigma is a single number.}
#'   \item{`class = "Intercept", dpar = "sigma"`}{a density on the
#'     LINK-scale intercept of sigma's linear predictor. Available when
#'     the model gives sigma a formula, `sigma ~ 1` included.}
#' }
#'
#' Writing a formula for a parameter is what replaces the parameter
#' with a linear predictor, so `bf(y ~ x, sigma ~ 1)` has no `sigma` to
#' put a density on, and `bf(y ~ x)` has no `Intercept_sigma`. Each
#' spelling is refused by name on the other's model, naming the one
#' that applies, because a silently retargeted prior is a different
#' model rather than no model.
#'
#' `class = "b", dpar = "sigma"` addresses that predictor's SLOPES and
#' is on the link scale, in both packages. It needs slopes to exist: on
#' `sigma ~ 1` the predictor is an intercept only, so the row addresses
#' nothing, and it is refused rather than accepted as a silent no-op.
#' brms refuses it there too.
#'
#' A distributional class names ONE parameter, so it takes `resp` and
#' neither `coef` nor `group`; both are refused rather than dropped.
#' On a multivariate model it needs `resp`, as it does in brms: without
#' it, the specification is refused.
#'
#' [get_prior()] lists whichever of the two spellings a model offers.
#' Where a parameter has NEITHER, because frmtmb refuses its class by
#' name, the table leaves it out rather than advertising a slot nothing
#' can fill: a mixture proportion with no predictor of its own is one,
#' and `?set_prior`'s refusal says where that quantity lives.
#'
#' @param prior Distribution string, e.g. `"normal(0, 5)"`, or a
#'   [prior_normal()]/[prior_t()]/[prior_lkj()] object, or `""` for
#'   bounds only.
#' @param class `"b"`, `"Intercept"`, `"sd"`, `"sds"`, `"cor"`,
#'   `"thetacov"`, one
#'   of the residual-structure classes `"ar"`, `"ma"`, `"cosy"`,
#'   `"cortime"` and `"rescor"`, the simplex classes `"simo"`, `"sbhaz"`
#'   and `"theta"` (a mixture's weights), the `me()` classes `"meanme"`,
#'   `"sdme"` and `"corme"`,
#'   or a distributional parameter's own
#'   name (`"sigma"`, `"shape"`, ...). See A distributional parameter's
#'   own class.
#' @param coef Restrict to one coefficient (classes `"b"`/`"Intercept"`),
#'   to the standard deviation of one coefficient (class `"sd"`, with
#'   `group`), to one smooth term (class `"sds"`), name the simplex of
#'   class `"simo"`, name one `me()`
#'   variable of class `"meanme"` or `"sdme"`, or name one internal
#'   parameter of class `"thetacov"`. A coefficient is
#'   named as brms names it and as [default_prior()] lists it: `logxp`
#'   for the column of `log(xp)`, `IxE2` for `I(x^2)`. The name of the
#'   design column, `log(xp)`, also works.
#' @param group Restrict class `"sd"` or `"cor"` to one grouping factor,
#'   or class `"corme"` to the `me()` terms of one `gr =` variable.
#' @param resp Response of a multivariate model. Required there for
#'   every class except `"cor"`, `"rescor"`, `"thetacov"` and the
#'   `me()` classes; refused on a model with one response and on classes
#'   `"cor"`, `"rescor"`, `"meanme"`, `"sdme"` and `"corme"`.
#' @param dpar Distributional parameter (default: the location
#'   parameters).
#' @param nlpar Nonlinear parameter of an `nl = TRUE` formula. See
#'   Nonlinear parameters.
#' @param lb,ub Optional hard bounds, on the scale described in Hard
#'   bounds.
#' @return A `frmtmb_priorlist`.
#'
#' @srrstats {G2.0,G2.1} `prior` is asserted to be a length-one character
#'   vector before it is parsed, and the parsed distribution's arguments
#'   are asserted to have the arity that distribution requires (two for
#'   `normal`, three for `student_t`, one for `exponential`). A call that
#'   supplies neither a distribution nor bounds errors instead of
#'   producing an empty prior.
#' @srrstats {G2.3a} `class` is checked in two stages, because half of
#'   the vocabulary is a property of the model rather than of the
#'   package: a name that is neither one of frmtmb's own classes nor a
#'   usable parameter name errors here and lists the permitted values,
#'   a name frmtmb refuses on principle (`sdcar`, `car`, ...)
#'   errors here saying where that quantity lives, and any other name
#'   is read as a distributional parameter's and checked against the
#'   model's own parameters when the prior is resolved, which is where
#'   they can be listed. The two distributions that belong to some classes
#'   only, `lkj()` and `dirichlet()`, are checked against them in both
#'   directions.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), z = rnorm(100),
#'                  g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#'
#' # `+` combines specifications; the class-wide one goes first so the
#' # coefficient-specific one can override it
#' pr <- set_prior("normal(0, 1)", class = "b") +
#'   set_prior("normal(0, 0.2)", class = "b", coef = "z") +
#'   set_prior("exponential(1)", class = "sd", group = "g")
#' pr
#'
#' # the priors penalize the likelihood: the fit is a MAP estimate
#' fit <- frm(bf(y ~ x + z + (1 | g)) + gaussian(), data = dd, prior = pr)
#' fixef_by_dpar(fit)$mu
#' # the tight prior on z shrinks it toward zero
#' fixef_by_dpar(frm(bf(y ~ x + z + (1 | g)) + gaussian(), data = dd))$mu
#'
#' # an empty distribution string sets a hard bound only
#' set_prior("", class = "b", coef = "x", lb = 0)
#'
#' # a distributional parameter's own class is a density on the
#' # parameter itself, on its own scale, where the model gives that
#' # parameter no predictor. This model does not, so this is the
#' # spelling it offers, and get_prior() lists it
#' fit_s <- frm(bf(y ~ x + z) + gaussian(), data = dd,
#'              prior = set_prior("student_t(3, 0, 2.5)",
#'                                class = "sigma"))
#' sigma(fit_s)
#' # with sigma ~ 1 the model has a log-scale intercept instead, and
#' # that is the slot the prior addresses. brms draws the same line
#' set_prior("student_t(3, 0, 2.5)", class = "Intercept",
#'           dpar = "sigma")
#'
#' # bounds address a nonlinear parameter the way a distribution does,
#' # so a guessing rate is held in [0, 1]
#' set_prior("", nlpar = "guess", lb = 0, ub = 1)
#'
#' # the residual-correlation classes are brms's own names
#' set_prior("normal(0, 0.5)", class = "ar")
#' set_prior("lkj(2)", class = "rescor")
#' # and one internal covariance parameter that no class names, such
#' # as a toep() correlation, by its name as get_prior() lists it
#' set_prior("", class = "thetacov", coef = "theta_12", lb = -2, ub = 2)
#' # a mixture's weights are one simplex, brms's class "theta"
#' set_prior("dirichlet(2)", class = "theta")
#'
#' # class "cor" addresses a correlated block as a whole, brms's
#' # spelling; eta > 1 pulls the correlation toward zero
#' dd$z <- rnorm(100)
#' dd$y2 <- dd$y + rnorm(10, 0, 0.6)[dd$g] * dd$z
#' fitc <- frm(bf(y2 ~ x + z + (z | g)) + gaussian(), data = dd,
#'             prior = set_prior("lkj(4)", class = "cor"))
#' VarCorr(fitc)
#'
#' # get_prior() shows which rows a design offers
#' get_prior(bf(y ~ x + z + (1 | g)) + gaussian(), data = dd)
#'
#' # prior() quotes its first argument, brms's spelling, and reaches
#' # the same machinery
#' prior(normal(0, 1), class = "b")
#' @export
set_prior <- function(prior = "", class = "b", coef = "", group = "",
                      resp = "", dpar = "", nlpar = "", lb = NA,
                      ub = NA) {
  # brms reads every argument as a column and builds one row per
  # element, so class = c("b", "sd") is two specifications. As in brms
  # 2.24.0, the arguments pair element by element: a length-1 argument
  # is recycled, and any other length must be the common one, because a
  # length that only divides the longest (2 against 4) would pair
  # elements the caller did not pair. A prior object is one value even
  # though it is a list
  args <- list(prior = if (inherits(prior, "frmtmb_prior")) list(prior)
                       else prior,
               class = class, coef = coef, group = group, resp = resp,
               dpar = dpar, nlpar = nlpar, lb = lb, ub = ub)
  n <- lengths(args)
  if (any(n == 0L) || any(n != 1L & n != max(n))) {
    frm_stop("Arguments of set_prior() must have length 1 or the same ",
             "length; got ", paste0(names(n), " = ", n, collapse = ", "),
             call. = FALSE)
  }
  rows <- lapply(seq_len(max(n)), function(i) {
    a <- lapply(args, function(v) v[[(i - 1L) %% length(v) + 1L]])
    unclass(set_prior_one(a$prior, a$class, a$coef, a$group, a$resp,
                          a$dpar, a$nlpar, a$lb, a$ub))[[1L]]
  })
  structure(rows, class = "frmtmb_priorlist")
}

#' The bounds a class has of its own, brms 2.23.0's: `lb = 0` on the
#' standard deviations and length scales, the bounds of `dpar_bounds()`
#' on a distributional parameter's own class, none on a coefficient, an
#' intercept or frmtmb's internal `thetacov`.
#'
#' @noRd
prior_class_bounds <- function(s) {
  if (isTRUE(s$natural)) {
    dc <- sub("[0-9]+$", "", s$dpar %||% "")
    # a logistic_normal() category's sigma<k> is brms's class sigma
    if (startsWith(dc, "sigma")) dc <- "sigma"
    return(switch(dc,
      sigma = , shape = , phi = , kappa = , beta = , bs = , disc = ,
      nu = c(lb = TRUE, ub = FALSE),
      zi = , hu = , zoi = , coi = , bias = , quantile = ,
      ndt = c(lb = TRUE, ub = TRUE),
      c(lb = FALSE, ub = FALSE)))
  }
  switch(s$class,
    sd = , sds = , sdgp = , lscale = , delta = ,
    sdme = c(lb = TRUE, ub = FALSE),
    cosy = c(lb = TRUE, ub = TRUE),
    c(lb = FALSE, ub = FALSE))
}

#' brms's `check_prior_content()` warnings: a density with a lower bound
#' (or both bounds) on a parameter that has no such bound of its own,
#' with no `lb` (`ub`) given. The parameter is then not constrained, and
#' the density is a wall a sampler meets rather than a support it is
#' transformed onto: brms warns, and so does this, in brms's words
#' (dev/sampleprior-brmsunif.R).
#'
#' It reads the WHOLE prior a call is given, as brms reads its combined
#' prior frame: a coefficient's or a group's row is bounded by the
#' bounds of the class row above it (same class, dpar, nlpar and resp,
#' no coef or group), which frmtmb applies to it too. So it runs where
#' the prior is used (check_prior_slots()), not in each set_prior()
#' call, and the defaults, which never pass through there, are not
#' checked: brms checks a user's rows only.
#'
#' @noRd
prior_bound_warning <- function(rows) {
  lb_kind <- c("lognormal", "exponential", "gamma", "inv_gamma")
  ulb_kind <- c("beta", "uniform")
  lb_msg <- ub_msg <- character(0)
  cls_key <- function(s) {
    paste(s$class, s$dpar %||% "", s$nlpar %||% "", s$resp %||% "",
          sep = "|")
  }
  top <- Filter(function(s) {
    !nzchar(s$coef %||% "") && !nzchar(s$group %||% "")
  }, rows)
  top_lb <- vapply(top, function(s) !is.na(s$lb), NA)
  top_ub <- vapply(top, function(s) !is.na(s$ub), NA)
  top_key <- vapply(top, cls_key, "")
  for (s in rows) {
    k <- s$dist$kind %||% ""
    if (!k %in% c(lb_kind, ulb_kind)) next
    own <- prior_class_bounds(s)
    up <- top_key == cls_key(s)
    if (any(top_lb[up])) own[["lb"]] <- TRUE
    if (any(top_ub[up])) own[["ub"]] <- TRUE
    sp <- spec_spelling(s)
    lab <- paste0(sp$class, if (nzchar(sp$dpar)) paste0("_", sp$dpar),
                  if (nzchar(s$coef %||% "")) paste0("_", s$coef), " ~ ",
                  s$prior %||% "")
    if (!own[["lb"]] && is.na(s$lb)) lb_msg <- c(lb_msg, lab)
    if (k %in% ulb_kind && !own[["ub"]] && is.na(s$ub)) {
      ub_msg <- c(ub_msg, lab)
    }
  }
  if (length(lb_msg)) {
    frm_warning("It appears as if you have specified a lower bounded ",
                "prior on a parameter that has no natural lower bound.\n",
                "If this is really what you want, please specify ",
                "argument 'lb' of 'set_prior' appropriately.\n",
                "Warning occurred for prior \n",
                paste(lb_msg, collapse = "\n"), call. = FALSE,
                class = "frmtmb_prior_unbounded")
  }
  if (length(ub_msg)) {
    frm_warning("It appears as if you have specified an upper bounded ",
                "prior on a parameter that has no natural upper bound.\n",
                "If this is really what you want, please specify ",
                "argument 'ub' of 'set_prior' appropriately.\n",
                "Warning occurred for prior \n",
                paste(ub_msg, collapse = "\n"), call. = FALSE,
                class = "frmtmb_prior_unbounded")
  }
  invisible(NULL)
}

#' One row of [set_prior()]: every argument is a scalar here.
#'
#' @noRd
set_prior_one <- function(prior, class, coef, group, resp, dpar, nlpar,
                          lb, ub) {
  for (nm in c("coef", "group", "resp", "dpar", "nlpar")) {
    v <- get(nm)
    if (!is.character(v) || length(v) != 1L || is.na(v)) {
      frm_stop("`", nm, "` must be a string, not ", arg_desc(v),
               call. = FALSE)
    }
  }
  dist <- parse_prior_dist(prior)
  # brms carries lb/ub as STRINGS (its prior frame is all character),
  # and prior() deparses everything it is given, so a bound arrives
  # here as "0" as often as 0. Normalizing once means the comparisons
  # downstream are numeric, where `"0" > 0` would have been a string
  # comparison that quietly answered FALSE
  lb <- parse_prior_bound(lb, "lb")
  ub <- parse_prior_bound(ub, "ub")
  if (!is.character(class) || length(class) != 1L || is.na(class) ||
      !nzchar(class)) {
    frm_stop("`class` must be non-empty strings", call. = FALSE)
  }
  natural <- !class %in% frmtmb_prior_classes
  if (natural) check_dpar_prior_class(class)
  # lkj is a density over a whole correlation matrix, so it has no
  # meaning on a single coefficient or standard deviation, and the
  # matrix-valued classes have no meaning without it: neither mistake
  # can produce a silently different model
  lkj_classes <- c("cor", "cortime", "rescor", "lncor",
                   "corme")
  is_lkj <- identical(dist$kind, "lkj")
  if (is_lkj && !class %in% lkj_classes) {
    frm_stop("lkj() is a density over a whole correlation matrix; it ",
             "belongs to class = ",
             paste(paste0("\"", lkj_classes, "\""), collapse = ", "),
             " (got class = \"", class, "\")", call. = FALSE)
  }
  # "" is brms's (flat) on the matrix, which frmtmb.sample reads as flat
  # on its Cholesky factor
  if (class %in% lkj_classes && !is_lkj && !is.null(dist)) {
    frm_stop("class = \"", class, "\" takes an lkj() prior, e.g. ",
             "set_prior(\"lkj(2)\", class = \"", class, "\"): it addresses ",
             "a whole correlation matrix, which no per-parameter ",
             "distribution describes", call. = FALSE)
  }
  if (class %in% lkj_classes && (!is.na(lb) || !is.na(ub))) {
    # a bound belongs to ONE parameter, and these classes each name a
    # whole correlation matrix whose entries are not free of one
    # another; accepting it here would silently drop it. Each
    # correlation has one prior slot, its class, as in brms
    # (autocor_class_coefs(), cov_class_coefs()), so class "thetacov"
    # is no route for a bound on one either
    frm_stop("class = \"", class, "\" takes no lb/ub: the bound would apply ",
             "to a whole correlation matrix. brms applies none either; ",
             "a correlation has one prior slot, this class, and lkj() is ",
             "its density", call. = FALSE)
  }
  # brms's rules for a simplex, with its words: the Dirichlet and the
  # simplex classes go together, a simo row names one simplex, and a
  # simplex takes no bound (dev/moparity-brms-simo.R). sbhaz is a cox()
  # baseline, one per response, so it takes no coef. A class that is
  # not frmtmb's own may name a simplex a family declares
  # (frmtmb_family(simplex_pars =)), which only the fit can tell, so
  # the same rules are applied to it there (prior_simplex_check()).
  # A dirichlet() on a class that is no simplex is refused there too,
  # for every class: `class = "sigma"` can be told from a declared
  # simplex only by the model, and refusing its other spelling,
  # `class = "Intercept", dpar = "sigma"`, here gave one prior two
  # refusal points
  is_dir <- identical(dist$kind, "dirichlet")
  simplex_classes <- c("simo", "sbhaz", "theta")
  # the covariance class's spelling through 0.82.0: its coef names an
  # internal parameter, which no mixture weight is
  if (identical(class, "theta") &&
        grepl("^theta(ac|r)?_[0-9]+$", coef)) {
    frm_stop("class = \"theta\" is a mixture's weights, and coef = \"",
             coef, "\" names an internal covariance parameter. Write ",
             "class = \"thetacov\", coef = \"", coef, "\", the class ",
             "default_prior() lists it under", call. = FALSE)
  }
  if (class %in% simplex_classes) {
    if (!is_dir && !is.null(dist)) {
      frm_stop("Currently 'dirichlet' is the only valid prior for simplex ",
               "parameters: class = \"", class, "\" takes dirichlet(alpha), ",
               "e.g. set_prior(\"dirichlet(c(2, 1, 1))\", class = \"",
               class, "\"", if (identical(class, "simo")) {
                 ", coef = \"mox1\""
               }, ")", if (identical(class, "theta")) {
                 paste0(". Class \"theta\" is a mixture's weights; an ",
                        "internal covariance parameter is class ",
                        "\"thetacov\"")
               }, call. = FALSE)
    }
    if (!is.na(lb) || !is.na(ub)) {
      frm_stop("class = \"", class, "\" takes no lb/ub: a simplex is ",
               "bounded by its own constraint", call. = FALSE)
    }
    if (identical(class, "sbhaz") && (nzchar(coef) || nzchar(group))) {
      frm_stop("class = \"sbhaz\" is the whole baseline simplex of a cox() ",
               "response (frmtmb.survival), so coef and group name nothing ",
               "it can narrow to", call. = FALSE)
    }
    # brms 2.23.0 names the parameter such a row would need and refuses
    # it ("theta_a", "theta_theta1"; dev/priors2-brms.R, M14 to M17, M30)
    narrow <- c(dpar = dpar, nlpar = nlpar, coef = coef, group = group)
    narrow <- narrow[nzchar(narrow)]
    if (identical(class, "theta") && length(narrow)) {
      frm_stop("The following priors do not correspond to any model ",
               "parameter: theta_", narrow[[1L]], " ~ ",
               if (is.null(dist)) "(flat)" else if (is.character(prior)) {
                 prior
               } else prior_dist_string(dist),
               ". ",
               "class = \"theta\" is the whole simplex of a mixture's ",
               "weights, one per response, so ", names(narrow)[1L],
               " = \"", narrow[[1L]], "\" names nothing it can narrow to. ",
               "A weight with a formula of its own takes class = ",
               "\"Intercept\" or \"b\" with dpar = \"theta1\"",
               call. = FALSE)
    }
  }
  if (identical(class, "simo")) {
    if (!nzchar(coef)) {
      frm_stop("class = \"simo\" addresses one simplex, named by its coef ",
               "as get_prior() lists it (\"mox1\" for mo(x), \"mox:z1\" ",
               "for mo(x):z); brms refuses a row without one too",
               call. = FALSE)
    }
  }
  # a nonlinear parameter is addressed by nlpar and a distributional
  # one by dpar; frmtmb's frame gives each its own linear predictor, so
  # naming both at once says one thing twice and could say two
  # different things, which is a question about intent rather than a
  # setting to resolve
  if (nzchar(nlpar) && nzchar(dpar)) {
    frm_stop("set_prior() takes `dpar` or `nlpar`, not both: each ",
             "nonlinear parameter has its own linear predictor here, so ",
             "nlpar = \"", nlpar, "\" already names one slot", call. = FALSE)
  }
  ch <- unhonored_coef_refusal(class, coef, group)
  if (!is.null(ch)) frm_stop(ch, call. = FALSE)
  # a me() term's latent values are one set for the whole model, shared
  # by every predictor and response that uses the call (brms's
  # get_uni_me()), so brms keys their rows by none of these
  me_cls <- c("meanme", "sdme", "corme")
  if (class %in% me_cls && (nzchar(resp) || nzchar(dpar) || nzchar(nlpar))) {
    arg <- c(resp = resp, dpar = dpar, nlpar = nlpar)
    arg <- arg[nzchar(arg)][1L]
    frm_stop("class = \"", class, "\" takes no ", names(arg), ": a me() ",
             "term's latent values are one set for the whole model, shared ",
             "by every predictor and response that uses the call, and ",
             "brms's ", class, " rows carry no ", names(arg), ". Drop ",
             names(arg), " = \"", arg, "\"", call. = FALSE)
  }
  if (natural) {
    # the class IS the parameter, so `dpar` would name it twice and
    # `nlpar` would name something else entirely
    if (nzchar(dpar) && !identical(dpar, class)) {
      frm_stop("class = \"", class, "\" already names the distributional ",
               "parameter this prior is about, so dpar = \"", dpar,
               "\" names a second one. Write one or the other",
               call. = FALSE)
    }
    if (nzchar(nlpar)) {
      frm_stop("class = \"", class, "\" names a distributional parameter ",
               "and nlpar = \"", nlpar, "\" names a nonlinear one. A ",
               "nonlinear parameter's coefficients are class = \"b\" with ",
               "nlpar =, as they are in brms", call. = FALSE)
    }
    dpar <- class
    class <- "Intercept"
  }
  # class "Intercept" with nlpar is frmtmb's own spelling of brms's
  # class "b", coef = "Intercept" of that nonlinear parameter (brms
  # refuses the first). A nonlinear sub-formula is not centered, so the
  # two name one parameter, and held as two slots the one written later
  # replaced the other. Stored as brms's slot, they are one
  written <- NULL
  if (identical(class, "Intercept") && nzchar(nlpar) && !nzchar(coef)) {
    class <- "b"
    coef <- "Intercept"
    written <- paste0("class=Intercept, nlpar=", nlpar)
  }
  # the string as written is kept beside the parsed density, because
  # brms prints and returns it verbatim: "normal(0,1)" stays
  # "normal(0,1)", and "cauchy(0, 1)" does not come back as the
  # student_t it parses into
  spec <- list(dist = dist, class = class, coef = coef, dpar = dpar,
               group = group, resp = resp, nlpar = nlpar, lb = lb,
               ub = ub,
               prior = if (is.character(prior)) prior else
                 prior_dist_string(dist))
  # written only when TRUE. The link-scale spelling carries no such
  # field at all, and frmtmb.sample's test-sample-direct.R reads its
  # absence, so a default of FALSE would itself be a visible change
  if (natural) spec$natural <- TRUE
  # the spelling written, where it is stored as another (a refusal names
  # what the user wrote)
  if (!is.null(written)) spec$written <- written
  structure(list(spec), class = "frmtmb_priorlist")
}

#' The class names that are frmtmb's own, in the order `?set_prior`
#' documents them. Everything else `set_prior()` accepts is the name of
#' a distributional parameter, which is a class in brms too.
#'
#' @noRd
frmtmb_prior_classes <- c("b", "Intercept", "sd", "sds", "sdgp", "lscale",
                          "cor",
                          "thetacov",
                          "ar", "ma", "cosy", "cortime", "rescor",
                          "delta", "simo", "sbhaz",
                          "theta",
                          "lncor",
                          "meanme", "sdme", "corme",
                          "sderr")

#' Refuse a class name that is neither frmtmb's own nor usable as a
#' distributional parameter's name.
#'
#' There is no model here, so the name cannot be checked against the
#' dpars the model actually has: `resolve_priorlist()` does that, where
#' it can list them. What CAN be checked is the vocabulary brms and
#' frmtmb disagree about, and it is checked with the same messages the
#' translated route uses, so `set_prior(class = "car")` and a brms
#' `car` row now say the same thing.
#'
#' @noRd
check_dpar_prior_class <- function(cls) {
  hint <- brms_prior_class_refusal(cls)
  if (!is.null(hint)) {
    frm_stop("class = \"", cls, "\" has no faithful frmtmb spelling. ",
             hint, call. = FALSE)
  }
  if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", cls)) {
    frm_stop("class = \"", cls, "\" is neither one of frmtmb's classes (",
             paste(frmtmb_prior_classes, collapse = ", "),
             ") nor the name of a distributional parameter", call. = FALSE)
  }
  invisible(cls)
}

#' A hard bound as one number or `NA`, from the number, the string
#' brms's prior frame stores, or the deparsed constant [prior()]
#' produces.
#'
#' @noRd
parse_prior_bound <- function(x, arg) {
  if (is.null(x) || length(x) == 0L) return(NA_real_)
  ok <- length(x) == 1L && (is.character(x) || is.numeric(x) ||
                              is.logical(x))
  if (!ok) {
    frm_stop("`", arg, "` must be a single number or NA, not ", arg_desc(x),
             ": a bound here is a hard box constraint on one parameter, ",
             "not a Stan expression", call. = FALSE)
  }
  if (is.na(x)) return(NA_real_)
  if (is.character(x)) {
    if (!nzchar(x)) return(NA_real_)
    v <- suppressWarnings(as.numeric(x))
    if (is.na(v)) {
      frm_stop("`", arg, "` = ", encodeString(x, quote = "\""),
               " is not a number: a bound here is a hard box constraint ",
               "on one parameter, and only a constant can be one",
               call. = FALSE)
    }
    return(v)
  }
  as.numeric(x)
}

#' Set up priors with brms's quoting spelling
#'
#' `prior()` is [set_prior()] with the distribution given UNQUOTED, as
#' brms's `prior()` takes it: `prior(normal(5000, 1000), nlpar = "ult")`
#' is `set_prior("normal(5000, 1000)", nlpar = "ult")`. Every argument
#' is deparsed rather than evaluated, so `class = b` and `class = "b"`
#' mean the same thing, and a variable holding a distribution is
#' deparsed to its NAME rather than its value: use [prior_string()] to
#' build a prior from strings computed at run time.
#'
#' `prior_()` takes one-sided formulas, calls, names or constants
#' (`prior_(~normal(0, 10), class = ~b)`) and `prior_string()` takes
#' plain strings; both exist so that priors can be built
#' programmatically, and both are brms's.
#'
#' A frmtmb prior and a brms prior are different objects, and with brms
#' attached after frmtmb its `prior()` masks this one. Nothing breaks:
#' [frm()] and `frmtmb.sample::frm_sample()` accept a `brmsprior` object
#' and translate its rows, so `c(prior(...), prior(...))` copied out of a
#' brms script
#' works whichever `prior()` was in scope.
#'
#' @inheritParams set_prior
#' @param ... Any of [set_prior()]'s remaining arguments: `class`,
#'   `coef`, `group`, `resp`, `dpar`, `nlpar`, `lb`, `ub`.
#' @return A `frmtmb_priorlist`.
#' @examples
#' # the brms nonlinear vignette's spelling
#' prior(normal(5000, 1000), nlpar = "ult")
#'
#' # combine with c() or `+`, as with set_prior()
#' c(prior(normal(1, 2), nlpar = "omega"),
#'   prior(normal(45, 10), nlpar = "theta"))
#'
#' # the programmatic spellings
#' prior_(~normal(0, 10), class = ~b)
#' prior_string(paste0("normal(0, ", 2 * 5, ")"), class = "b")
#' @export
prior <- function(prior, ...) {
  cl <- as.list(match.call()[-1L])
  do.call(set_prior, lapply(cl, deparse_prior_arg),
          envir = parent.frame())
}

#' @rdname prior
#' @export
prior_ <- function(prior, ...) {
  cl <- c(list(prior = prior), list(...))
  do.call(set_prior, lapply(cl, deparse_prior_value))
}

#' @rdname prior
#' @export
prior_string <- function(prior, ...) set_prior(prior, ...)

#' brms's `deparse_no_string()`: a character argument is already the
#' string `set_prior()` wants, and anything else is the user's
#' unevaluated code, which is deparsed rather than evaluated.
#'
#' @noRd
deparse_prior_arg <- function(x) {
  if (is.character(x)) x else paste(deparse(x), collapse = "")
}

#' The `prior_()` variant, which reads VALUES rather than unevaluated
#' arguments: a one-sided formula gives up its right-hand side, and a
#' call, name or constant is deparsed as it stands.
#'
#' @noRd
deparse_prior_value <- function(x) {
  if (inherits(x, "formula") && length(x) == 2L) {
    return(paste(deparse(x[[2L]]), collapse = ""))
  }
  if (is.character(x)) return(x)
  if (is.call(x) || is.name(x) || is.atomic(x)) {
    return(paste(deparse(x), collapse = ""))
  }
  frm_stop("prior_() takes one-sided formulas, calls, names or constants; ",
           "got ", arg_desc(x), ". prior_string() takes plain strings",
           call. = FALSE)
}

#' Whatever a `prior =` argument turned out to be, as
#' something the resolver understands.
#'
#' A brms `brmsprior` is a data frame of prior/class/coef/group/resp/
#' dpar/nlpar/lb/ub strings, which is exactly `set_prior()`'s vocabulary
#' written down, so it is TRANSLATED rather than refused: with brms
#' attached its `prior()` masks frmtmb's, and a ported script's
#' `c(prior(...), prior(...))` then arrives here as a brms object
#' through no fault of the caller. The `"flat"` string passes through
#' untouched.
#'
#' A row applies whatever its `prior` string says, which is brms's own
#' rule, and an empty string is brms's flat default and applies nothing.
#' The `source` column is NOT read: it records who BUILT the row, not
#' who wrote the density in it, and brms does not update it when a user
#' edits the `prior` cell of a `get_prior()` table in place. Keying the
#' drop on it lost the user's own prior and reported it as one brms had
#' filled in.
#'
#' @noRd
as_priorlist <- function(x) {
  # a default_prior() or validate_prior() table is already in this
  # package's vocabulary, so it is read as written rather than
  # translated; brms passes its own table back to brm() the same way
  if (inherits(x, "frmtmb_prior_rows")) {
    check_table_slot_columns(x)
    return(with_prior_route(
      priorlist_from_rows(as.data.frame(x), what = "the prior table",
                          mark = TRUE),
      attr(x, "route")))
  }
  if (is.null(x) || inherits(x, "frmtmb_priorlist")) return(x)
  if (!inherits(x, "brmsprior")) frm_stop(prior_input_refusal(x),
                                           call. = FALSE)
  rows <- as.data.frame(x, stringsAsFactors = FALSE)
  chr <- function(nm, i) {
    v <- if (nm %in% names(rows)) rows[[nm]][i] else ""
    if (is.na(v)) "" else as.character(v)
  }
  bnd <- function(nm, i) {
    if (!nm %in% names(rows)) return(NA)
    v <- rows[[nm]][i]
    # brms's frame is all character, and an unset bound is spelled as
    # the empty string in some rows and as NA in others
    if (is.na(v) || (is.character(v) && !nzchar(v))) NA else v
  }
  out <- list()
  # Every refusal in the table is collected and reported together. A
  # table is edited as a whole, so stopping at the first bad row costs
  # one round trip per bad row: y ~ gp(x) carries both an `lscale` row
  # and an `sdgp` row, and naming only the first made it two edits.
  acc <- new.env(parent = emptyenv())
  acc$bad <- character(0)
  refuse <- function(i, dist, cls, why) {
    acc$bad[[length(acc$bad) + 1L]] <-
      paste0("row ", i, " (",
             if (nzchar(dist)) dist else "bounds only",
             ", class = \"", cls, "\"): ", why)
  }
  for (i in seq_len(nrow(rows))) {
    dist <- chr("prior", i)
    lb <- bnd("lb", i)
    ub <- bnd("ub", i)
    cls <- chr("class", i)
    # get_prior()/default_prior() rows with an empty `prior` are
    # "this slot exists and is flat", not a prior to apply. brms echoes
    # the parameter's DECLARED bounds onto those rows as well, so a
    # bound on a flat row is brms restating the model rather than the
    # caller asking for a box; it is carried only where frmtmb can name
    # the class at all, which keeps a flat sds/sdgp/simo row out of a
    # refusal it did not ask for
    if (!nzchar(dist)) {
      if (!is.null(brms_prior_class_refusal(cls))) next
      # with no bound it is brms's (flat) on the slot: frm() applies
      # nothing there, and frm_sample() reads it as brms's (flat) in place
      # of its default. A row frmtmb cannot spell is left out, as before
      if (is.na(lb) && is.na(ub)) {
        rt0 <- brms_prior_route(cls, dist)
        one <- tryCatch(
          set_prior("", class = rt0$class, coef = chr("coef", i),
                    group = chr("group", i), resp = chr("resp", i),
                    dpar = rt0$dpar %||% chr("dpar", i),
                    nlpar = chr("nlpar", i)),
          error = function(e) NULL)
        if (!is.null(one)) out[[length(out) + 1L]] <- unclass(one)[[1L]]
        next
      }
    }
    if (nzchar(chr("tag", i))) {
      refuse(i, dist, cls,
             paste0("tag = \"", chr("tag", i), "\" names a prior for ",
                    "reuse inside a Stan program, which frmtmb does ",
                    "not build. Drop the tag. "))
      next
    }
    hint <- brms_prior_class_refusal(cls)
    if (!is.null(hint)) {
      refuse(i, dist, cls, hint)
      next
    }
    rt <- brms_prior_route(cls, dist)
    ch <- unhonored_coef_refusal(rt$class, chr("coef", i),
                                 chr("group", i))
    if (!is.null(ch)) {
      refuse(i, dist, cls, ch)
      next
    }
    one <- tryCatch(
      set_prior(dist, class = rt$class, coef = chr("coef", i),
                group = chr("group", i), resp = chr("resp", i),
                dpar = rt$dpar %||% chr("dpar", i),
                nlpar = chr("nlpar", i),
                lb = lb, ub = ub),
      error = function(e) {
        refuse(i, dist, cls, paste0(conditionMessage(e), ". "))
        NULL
      })
    if (is.null(one)) next
    # `natural` is set by set_prior(), which read the same class this
    # row carries: the translation is now a pass-through rather than a
    # second rule that could drift from the first
    one <- unclass(one)[[1L]]
    # a bound on a flat row of brms's own table is brms restating the
    # declared interval (priorlist_from_rows())
    if (!nzchar(dist) && identical(chr("source", i), "default")) {
      one$from_table <- TRUE
    }
    out[[length(out) + 1L]] <- one
  }
  bad <- acc$bad
  if (length(bad)) {
    frm_stop("A brms prior table has ", length(bad),
             if (length(bad) == 1L) " row" else " rows",
             " with no faithful frmtmb spelling:\n",
             paste0("  ", bad, collapse = "\n"),
             "\nWrite the prior you mean with set_prior() directly",
             call. = FALSE)
  }
  if (!length(out)) return(NULL)
  structure(out, class = "frmtmb_priorlist")
}

#' Refuse a [default_prior()] or [validate_prior()] table whose column
#' selection dropped a column that names the slot of its rows.
#'
#' Read as written, a missing column takes `set_prior()`'s default, so
#' `pe[, "prior", drop = FALSE]` read every row as class `"b"` and was
#' refused as a duplicated slot, a cause the user never wrote. A plain
#' data frame keeps those defaults (`as.brmsprior()`'s documented
#' reading); a table from this package always has the six columns, so
#' one without them has lost what its rows mean.
#'
#' @noRd
check_table_slot_columns <- function(x) {
  slot_cols <- c("class", "coef", "group", "resp", "dpar", "nlpar")
  gone <- setdiff(slot_cols, names(x))
  if (!length(gone)) return(invisible(x))
  frm_stop("prior = got a default_prior() table without the column",
           if (length(gone) > 1L) "s", " ",
           paste0("`", gone, "`", collapse = ", "), ", so its rows name ",
           "no slot: a row is addressed by its class, coef, group, resp, ",
           "dpar and nlpar. Select rows rather than columns, as in ",
           "pe[pe$class == \"b\", ], and keep every column of the table",
           call. = FALSE)
}

#' The specifications that name a slot and apply nothing on frm()'s
#' route (no density, no bound), dropped; `NULL` when none is left.
#' Attributes that `update()` sets travel with the rest.
#'
#' @noRd
drop_flat_slots <- function(prior) {
  if (!inherits(prior, "frmtmb_priorlist")) return(prior)
  # the table's route has been read; the fit's own prior carries none
  attr(prior, "route") <- NULL
  keep <- vapply(unclass(prior), function(s) {
    !is.null(s$dist) || !is.na(s$lb %||% NA) || !is.na(s$ub %||% NA)
  }, NA)
  if (all(keep)) return(prior)
  if (!any(keep)) return(NULL)
  at <- attributes(prior)
  out <- unclass(prior)[keep]
  st <- at[["update_strict"]]
  if (length(st) == length(keep)) at[["update_strict"]] <- st[keep]
  at$names <- NULL
  attributes(out) <- at
  out
}

#' The bounds-only specifications that box nothing on this model,
#' dropped as [drop_flat_slots()] drops the flat ones; `NULL` when none
#' is left.
#'
#' A prior table restates each parameter's interval in `lb` and `ub`
#' (`lb = 0` on `sd` and `sigma`, as brms prints it), and a bound at an
#' end of the parameter's own support maps to an infinite bound on the
#' internal one (`internal_bound()`). Kept, such a row made a table
#' passed back as `prior =` turn an ML fit into a penalized one by
#' label: `prior_summary()` listed it, and `vcov_cluster()` refused the
#' fit. Only a row a table restated (`from_table`, set where a table is
#' read) is dropped: each is resolved alone, and one that writes a finite
#' bound, or that does not resolve alone, is kept. A specification the
#' user wrote is never dropped.
#'
#' @noRd
drop_unbounding_slots <- function(prior, spec, frame) {
  if (!inherits(prior, "frmtmb_priorlist")) return(prior)
  design <- list(spec = spec, frame = frame)
  keep <- vapply(unclass(prior), function(s) {
    # a specification the user wrote is kept whatever it boxes: brms
    # reads set_prior("", class = "sd", lb = 0) as (flat) on that slot,
    # and frm_sample(fit) stacks fit$prior over its defaults
    if (!isTRUE(s$from_table) || !is.null(s$dist)) return(TRUE)
    one <- structure(list(s), class = "frmtmb_priorlist")
    ri <- tryCatch(resolve_priorlist(design, one), error = function(e) NULL)
    if (is.null(ri)) return(TRUE)
    any(is.finite(c(ri$lower, ri$upper)))
  }, NA)
  if (all(keep)) return(prior)
  if (!any(keep)) return(NULL)
  at <- attributes(prior)
  out <- unclass(prior)[keep]
  st <- at[["update_strict"]]
  if (length(st) == length(keep)) at[["update_strict"]] <- st[keep]
  at$names <- NULL
  attributes(out) <- at
  out
}

#' Why `prior =` cannot be read, for an input that is neither a
#' specification, a brms prior nor a prior table.
#'
#' @noRd
prior_input_refusal <- function(x) {
  if (is.data.frame(x)) {
    return(paste0(
      "prior = got a plain data frame. brms refuses one too (\"Argument ",
      "'prior' must be a 'brmsprior' object\"); turn it into a prior ",
      "with as.brmsprior(), which reads brms's columns (prior, class, ",
      "coef, group, resp, dpar, nlpar, lb, ub). A default_prior() table ",
      "is passed as it is, since as.data.frame() drops its route; for ",
      "frmtmb.sample::frm_sample(), take it with route = \"sample\""))
  }
  if (inherits(x, "frmtmb_prior")) {
    return(paste0(
      "a density object alone names no parameter; put it on a class ",
      "with set_prior(), e.g. set_prior(prior_normal(0, 5), class = ",
      "\"b\")"))
  }
  dens <- if (is.list(x) && length(x)) {
    vapply(x, inherits, NA, "frmtmb_prior")
  } else logical(0)
  nm <- names(x) %||% rep("", length(dens))
  if (any(dens & nzchar(nm))) {
    return(paste0(
      "prior = list(", paste0(nm[dens & nzchar(nm)], " = ",
                               collapse = ", "),
      ") put densities on internal parameters by name, which gave a ",
      "parameter a second prior slot beside its class; brms has no such ",
      "spelling, and frmtmb no longer takes it. Write each density with ",
      "set_prior() on its class, e.g. set_prior(prior_normal(0, 5), ",
      "class = \"b\"); default_prior() lists the classes this model ",
      "has"))
  }
  if (is.list(x) && length(x) && !is.data.frame(x) &&
        all(vapply(x, inherits, NA, "frmtmb_priorlist"))) {
    if (length(x) == 1L) {
      return(paste0(
        "prior = got a list holding one set_prior() specification, which ",
        "frmtmb does not read as a prior; brms refuses it too (\"Argument ",
        "'prior' must be a 'brmsprior' object\"). Pass the specification ",
        "itself, prior = sp1, not list(sp1)"))
    }
    return(paste0(
      "prior = got a list of ", length(x), " set_prior() specifications, ",
      "which frmtmb does not read as one prior. Combine them with + or ",
      "c(), as in brms: sp1 + sp2, or c(sp1, sp2)"))
  }
  if (is.list(x) && !length(x) && !is.data.frame(x)) {
    return(paste0(
      "prior = got an empty list. For no prior, leave prior = out (frm() ",
      "is maximum likelihood) or pass empty_prior(); for priors, pass ",
      "set_prior() specifications combined with + or c()"))
  }
  # frm_sample()'s spelling of brms's (flat) in every slot; frm() is
  # maximum likelihood and is flat in every slot already
  is_flat <- function(v) is.character(v) && length(v) == 1L && !is.na(v) &&
    identical(v, "flat")
  if (is_flat(x) || (is.list(x) && length(x) == 1L && is_flat(x[[1L]]))) {
    return(paste0(
      "prior = \"flat\" is frmtmb.sample::frm_sample()'s spelling of brms's ",
      "(flat) in every slot. frm() is maximum likelihood, which is flat in ",
      "every slot until a prior is set, so leave prior = out for that fit"))
  }
  if (is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)) {
    return(paste0(
      "`prior` must be a set_prior() specification, a brms prior or a ",
      "default_prior() table, not the string \"", x, "\". A density string ",
      "names no parameter; put it on a class with set_prior(), e.g. ",
      "set_prior(\"", x, "\", class = \"b\")"))
  }
  paste0("`prior` must be a set_prior() specification, a brms prior or a ",
         "default_prior() table, not ", arg_desc(x))
}

#' Why a `coef` or `group` on a row cannot be honored, or `NULL`.
#'
#' Class `"cor"` reads no `coef`: a correlation is not per-coefficient
#' at all. A class `"sd"` row narrowed to one coefficient is honored
#' (`sd_spec_reach()`), as brms honors it.
#'
#' A distributional parameter's own class is one parameter, so it reads
#' neither: it has no coefficients to narrow to and belongs to no
#' random-effect block. brms refuses the same rows, naming a parameter
#' that does not exist (`sigma_x`). This is called with the class the
#' user WROTE, before a natural class is rewritten to its storage pair,
#' which is the only point where that word is still visible.
#'
#' @noRd
unhonored_coef_refusal <- function(cls, coef, group = "") {
  nat <- !cls %in% frmtmb_prior_classes
  if (nat && (nzchar(coef) || nzchar(group))) {
    arg <- if (nzchar(coef)) {
      paste0("coef = \"", coef, "\"")
    } else {
      paste0("group = \"", group, "\"")
    }
    return(paste0("class = \"", cls, "\" is a density on ", cls,
                  " itself, which is one parameter, so ", arg,
                  " names nothing it can narrow to and would be ",
                  "dropped. Drop it; `resp` is the only narrowing a ",
                  "distributional class takes, and `dpar` predictors ",
                  "are addressed with class = \"b\" or ",
                  "class = \"Intercept\". "))
  }
  if (identical(cls, "sds") && nzchar(group)) {
    return(paste0("class = \"sds\" has no group: a smooth is not a ",
                  "grouping term, and brms's rows for it carry none. ",
                  "`coef` names the term, as get_prior() lists it ",
                  "(\"s(x)\", \"s(x, by = f)\"). "))
  }
  if (cls %in% c("sdgp", "lscale") && nzchar(group)) {
    return(paste0("class = \"", cls, "\" has no group: a gp() term is not ",
                  "a grouping term, and brms's rows for it carry none. ",
                  "`coef` names the term, as get_prior() lists it. "))
  }
  # brms lists meanme and sdme per me() variable (coef "mex") and has no
  # group row for them; a corme row is one correlation matrix per gr =,
  # which group selects and no coef narrows (brms: "Lme_mex" names no
  # parameter, dev/meme-out/brms.txt)
  if (cls %in% c("meanme", "sdme") && nzchar(group)) {
    return(paste0("class = \"", cls, "\" has no group: it is one ",
                  "parameter per me() variable, named by coef as ",
                  "get_prior() lists it (\"mex\" for me(x, sdx)), ",
                  "whatever its gr =. brms's rows carry no group. "))
  }
  if (identical(cls, "corme") && nzchar(coef)) {
    return(paste0("class = \"corme\" addresses the whole correlation ",
                  "matrix of the me() terms that share a gr =, so ",
                  "coef = \"", coef, "\" names nothing it can narrow to. ",
                  "Drop the coef; `group` selects the gr = variable. "))
  }
  if (!nzchar(coef) || !identical(cls, "cor")) return(NULL)
  paste0("class = \"cor\" addresses a whole correlation ",
         "matrix, so coef = \"", coef, "\" names nothing it ",
         "can narrow to. Drop the coef; `group` selects the ",
         "block. ")
}

#' brms class names frmtmb spells with the same word and the same
#' meaning, so a translated row keeps its class untouched.
#'
#' @noRd
brms_direct_prior_classes <- c("b", "Intercept", "sd", "sds", "sdgp",
                               "lscale", "cor", "ar", "ma", "cosy", "cortime",
                               "rescor", "delta", "simo", "sbhaz", "lncor",
                               "meanme", "sdme", "corme",
                               "sderr",
                               "theta")

#' Why a brms class cannot be carried over, or `NULL` when it can.
#'
#' Each of these names a structure frmtmb holds differently, or does not
#' hold at all. Translating one would produce a DIFFERENT model rather
#' than no model, which is why the refusal is by name and says where the
#' quantity actually lives.
#'
#' @noRd
brms_prior_class_refusal <- function(cls) {
  # brms spells one mixture proportion theta1, theta2, ...: a class only
  # where it is the reference of predicted weights, whose row applies
  # nothing in brms (dev/priors2-brms.R, M3), and no parameter where the
  # weights are the simplex class "theta" (M12, M13)
  if (grepl("^theta[0-9]+$", cls)) {
    return(paste0("brms's \"", cls, "\" is one mixture proportion. Where ",
                  "no proportion has a formula or a fixed value, the ",
                  "proportions are one simplex, class = \"theta\" with a ",
                  "dirichlet() prior, as in brms. A mixture proportion ",
                  "that has its OWN predictor is addressed as ",
                  "class = \"Intercept\" with dpar = that proportion's ",
                  "name, on the link scale where brms puts it too, and ",
                  "get_prior() lists the ones this model has. The ",
                  "proportion brms holds as the reference component is a ",
                  "parameter on neither side, and its row applies nothing ",
                  "in brms either. "))
  }
  # the internal covariance vector's class was "theta" through 0.82.0;
  # any other word on that stem names neither it nor a weight
  if (startsWith(cls, "theta") && !cls %in% c("theta", "thetacov")) {
    return(paste0("\"", cls, "\" is no class. A mixture's weights are ",
                  "class = \"theta\", and an internal covariance ",
                  "parameter that no brms class names is class = ",
                  "\"thetacov\" with the coef default_prior() lists. "))
  }
  switch(cls,
    sdcar = paste0(
      "brms's \"sdcar\" is the standard deviation of a car() term. ",
      "frmtmb holds a car() as a random-effect block, so its frmtmb ",
      "spelling is class = \"sd\" with group = the term's grouping ",
      "variable; get_prior() lists the label this model has. "),
    car = paste0(
      "brms's \"car\" is the spatial dependence parameter of a car() ",
      "term, which frmtmb keeps in the raw internal covariance vector ",
      "rather than in a class of its own. Address it as ",
      "class = \"thetacov\" with the coef default_prior() lists under ",
      "class \"thetacov\" for the term (its standard deviation is class ",
      "\"sd\"), remembering that a thetacov prior is on the INTERNAL ",
      "scale. "),
    NULL)
}

#' Where one brms prior row lands: the frmtmb class and the dpar it
#' needs.
#'
#' Every class brms writes that frmtmb can honor is now a class
#' `set_prior()` takes under the same name, so a translated row keeps
#' its class and `set_prior()` decides the placement. That is the whole
#' point of the flip: there is one rule, written once, and the two
#' routes cannot drift apart. Everything `brms_prior_class_refusal()`
#' names is refused instead.
#'
#' @noRd
brms_prior_route <- function(cls, dist) {
  if (cls %in% brms_direct_prior_classes) {
    return(list(class = cls, dpar = NULL, natural = FALSE))
  }
  hint <- brms_prior_class_refusal(cls)
  if (is.null(hint)) {
    return(list(class = cls, dpar = NULL, natural = TRUE))
  }
  frm_stop("A brms prior with class = \"", cls, "\" (", dist, ") has no ",
           "faithful frmtmb spelling. ", hint,
           "Write the prior you mean with set_prior() directly",
           call. = FALSE)
}

#' The gate on its own, for callers that only want the verdict.
#'
#' @noRd
check_brms_prior_class <- function(cls, dist) {
  invisible(brms_prior_route(cls, dist)$class)
}

#' Turn a brms-style prior string such as `"normal(0, 5)"` into a
#' `frmtmb_prior` object, or `NULL` for the empty string. It errors on an
#' unparsable string, on non-numeric arguments, and on the wrong number
#' of arguments for the named distribution.
#'
#' @noRd
parse_prior_dist <- function(prior) {
  if (inherits(prior, "frmtmb_prior")) return(prior)
  if (!is.character(prior) || length(prior) != 1L || is.na(prior)) {
    frm_stop("A prior must be one string such as \"normal(0, 5)\" or a ",
             "prior object, not ", arg_desc(prior), call. = FALSE)
  }
  if (prior == "") return(NULL)
  # brms's Dirichlet takes a vector, dirichlet(c(2, 1, 1)), whose
  # parentheses the one-call pattern below cannot read
  if (grepl("^\\s*dirichlet\\s*[(]", prior)) {
    return(prior_dirichlet(parse_dirichlet_arg(prior)))
  }
  # the NAME is matched case-insensitively and may carry digits, so that
  # brms's shrinkage priors reach the unsupported-density message below
  # rather than the generic parse failure. R2D2() is the one that needs
  # both: an upper-case name and an empty argument list
  m <- regmatches(
    prior,
    regexec("^\\s*([A-Za-z_][A-Za-z_0-9]*)\\s*\\(([^)]*)\\)\\s*$",
            prior))[[1]]
  if (length(m) != 3) {
    frm_stop("Cannot parse prior '", prior,
             "'; expected e.g. \"normal(0, 5)\"", call. = FALSE)
  }
  kind <- m[2]
  pars <- as.numeric(strsplit(m[3], ",", fixed = TRUE)[[1]])
  if (anyNA(pars)) {
    frm_stop("Non-numeric arguments in prior '", prior, "'", call. = FALSE)
  }
  # one arity per density, checked before the switch so that every
  # density refuses the same way and names its own parameters
  takes <- prior_dist_params[[kind]]
  if (!is.null(takes) && length(pars) != length(takes)) {
    frm_stop("Prior '", prior, "' gives ", length(pars), " argument",
             if (length(pars) != 1L) "s", "; ", kind, "() takes ",
             length(takes), ": ", kind, "(", paste(takes, collapse = ", "),
             ")", call. = FALSE)
  }
  switch(kind,
    normal = prior_normal(pars[1], pars[2]),
    student_t = prior_t(pars[1], pars[2], pars[3]),
    cauchy = prior_t(1, pars[1], pars[2]),
    exponential = {
      if (!(pars[1] > 0)) {
        frm_stop("Prior '", prior, "': the rate of exponential() must ",
                 "be positive, not ", pars[1], call. = FALSE)
      }
      structure(list(kind = "exponential", rate = pars[1]),
                class = "frmtmb_prior")
    },
    lkj = prior_lkj(pars[1]),
    logistic = prior_logistic(pars[1], pars[2]),
    gamma = prior_gamma(pars[1], pars[2]),
    inv_gamma = prior_inv_gamma(pars[1], pars[2]),
    beta = prior_beta(pars[1], pars[2]),
    # brms's default on a non-decision time without a formula is
    # uniform(0, min_Y), and on an ordinal discrimination under the
    # identity link lognormal(0, 1)
    uniform = {
      if (!all(is.finite(pars)) || !(pars[1] < pars[2])) {
        frm_stop("Prior '", prior, "': uniform(lb, ub) needs finite ",
                 "bounds with lb < ub", call. = FALSE)
      }
      structure(list(kind = "uniform", lower = pars[1], upper = pars[2]),
                class = "frmtmb_prior")
    },
    lognormal = {
      if (!(pars[2] > 0)) {
        frm_stop("Prior '", prior, "': the scale of lognormal() must be ",
                 "positive, not ", pars[2], call. = FALSE)
      }
      structure(list(kind = "lognormal", location = pars[1],
                     scale = pars[2]), class = "frmtmb_prior")
    },
    frm_stop("Unsupported prior distribution '", kind,
             "' (supported: normal, student_t, cauchy, exponential, ",
             "logistic, gamma, inv_gamma, beta, uniform, lognormal, lkj, ",
             "dirichlet)", call. = FALSE)
  )
}

#' The parameters each prior density string takes, in order, for the
#' arity refusal of parse_prior_dist(). The names are brms's.
#'
#' @noRd
prior_dist_params <- list(
  normal = c("mu", "sigma"), student_t = c("nu", "mu", "sigma"),
  cauchy = c("mu", "sigma"), exponential = "beta", lkj = "eta",
  logistic = c("mu", "sigma"), gamma = c("alpha", "beta"),
  inv_gamma = c("alpha", "beta"), beta = c("alpha", "beta"),
  uniform = c("alpha", "beta"), lognormal = c("mu", "sigma"))

#' The location of a prior distribution, or `NA` where it has none.
#' `normal` and `student_t` (which `cauchy` parses into) carry one;
#' `exponential` and `lkj` do not. Read by the nonlinear start
#' placement in R/par-template.R.
#'
#' @noRd
prior_dist_location <- function(dist) {
  loc <- switch(dist$kind %||% "", normal = , t = , logistic = dist$location,
                NULL)
  if (is.null(loc) || length(loc) != 1L || !is.finite(loc)) {
    return(NA_real_)
  }
  as.numeric(loc)
}

#' @export
"+.frmtmb_priorlist" <- function(e1, e2) {
  # a default_prior() or validate_prior() table is read as c() reads it,
  # its route kept: brms's `+` of a prior table and a brmsprior combines
  # the rows in either order
  as_rows <- function(e) {
    if (inherits(e, "frmtmb_prior_rows")) as.brmsprior(e) else e
  }
  e1 <- as_rows(e1)
  e2 <- as_rows(e2)
  for (e in list(e1, e2)) {
    if (!inherits(e, "frmtmb_priorlist")) {
      frm_stop("`+` combines prior specifications made by set_prior(), ",
               "as in set_prior(\"normal(0, 1)\") + set_prior(\"normal(0, ",
               "2)\", class = \"sd\"); one side is ", arg_desc(e),
               call. = FALSE)
    }
  }
  with_prior_route(structure(c(unclass(e1), unclass(e2)),
                             class = "frmtmb_priorlist"),
                   combined_prior_route(list(e1, e2)))
}

# The SAME function object on the table's class. R's group dispatch
# takes a `+` method from each operand's class and, where the two
# differ, warns "Incompatible methods" and adds the operands as
# numbers; a table carries Ops.data.frame, so table + set_prior() failed
# that way. Two identical methods dispatch.
#' @method + frmtmb_prior_rows
#' @export
"+.frmtmb_prior_rows" <- `+.frmtmb_priorlist`

#' @export
c.frmtmb_priorlist <- function(...) {
  # a default_prior() or validate_prior() table, or a brms prior, is read
  # as as.brmsprior() reads it, its route kept: brms's c() of a brmsprior
  # and a prior table combines the rows
  parts <- lapply(list(...), function(p) {
    if (inherits(p, c("frmtmb_prior_rows", "brmsprior"))) {
      as.brmsprior(p)
    } else p
  })
  for (p in parts) {
    # a bare density or a named list of them names no slot; c() used to
    # take it in and frm() stopped later on an internal error
    if (!is.null(p) && !inherits(p, "frmtmb_priorlist")) {
      frm_stop("c() combines prior specifications made by set_prior(); ",
               prior_input_refusal(p), call. = FALSE)
    }
  }
  with_prior_route(structure(do.call(c, lapply(parts, unclass)),
                             class = "frmtmb_priorlist"),
                   combined_prior_route(parts))
}

#' @export
c.frmtmb_prior_rows <- function(...) {
  # a table first in c(): the same combination, as brms's c() of a prior
  # table and a brmsprior gives
  do.call(c.frmtmb_priorlist, list(...))
}

#' Print a prior specification
#'
#' brms's layout: one specification prints as the parameter it
#' addresses followed by its density, `b_x ~ normal(0, 1)`, with any
#' bounds in front as `<lower=0>`; several print as a table with one row
#' each, the table `as.data.frame()` returns, where a row with no density
#' of its own shows its class row's density as `"(vectorized)"`. An
#' empty prior prints nothing, as in brms.
#'
#' @param x A `frmtmb_priorlist`.
#' @param show_df Print as a table (`TRUE`) or as one line per
#'   specification (`FALSE`). `NULL`, the default, prints a table when
#'   there is more than one specification, as brms does.
#' @param ... Must be empty.
#' @return `x`, invisibly.
#' @examples
#' set_prior("normal(0,1)", coef = "x")
#' set_prior("cauchy(0,1)", class = "sd", group = "g")
#' set_prior("normal(0, 2)", class = c("b", "sd"))
#' @export
print.frmtmb_priorlist <- function(x, show_df = NULL, ...) {
  frm_check_dots(...)
  n <- length(unclass(x))
  if (is.null(show_df)) show_df <- n != 1L
  check_flag(show_df, "show_df")
  df <- as.data.frame(x)
  if (!n) {
    # brms prints nothing for an empty prior, not an empty table
  } else if (show_df) {
    shown <- df
    # a row with no density of its own shows the density of the class
    # row it sits under, marked "(vectorized)", as brms prints it
    for (i in which(!nzchar(shown$prior))) {
      up <- setdiff(which(df$class == df$class[i] &
                            df$resp == df$resp[i] & df$dpar == df$dpar[i] &
                            df$nlpar == df$nlpar[i] & !nzchar(df$coef) &
                            !nzchar(df$group)), i)
      if (length(up)) shown$source[i] <- "(vectorized)"
      shown$prior[i] <- if (length(up) && nzchar(df$prior[up[1L]])) {
        df$prior[up[1L]]
      } else {
        "(flat)"
      }
    }
    print.data.frame(shown, row.names = FALSE)
  } else {
    cat(prior_row_lines(df), sep = "\n")
  }
  invisible(x)
}

#' One line per row in brms's `.print_prior()` layout: bounds, then
#' the parameter name built from class, group, resp, dpar, nlpar and
#' coef, then the density.
#'
#' @noRd
prior_row_lines <- function(df) {
  usc <- function(v) ifelse(nzchar(v), paste0("_", v), "")
  group <- usc(df$group)
  deeper <- nzchar(df$resp) | nzchar(df$dpar) | nzchar(df$nlpar) |
    nzchar(df$coef)
  group <- ifelse(deeper & nzchar(group), paste0(group, "_"), group)
  lb <- ifelse(is.na(df$lb), "", paste0("lower=", df$lb))
  ub <- ifelse(is.na(df$ub), "", paste0("upper=", df$ub))
  bound <- ifelse(nzchar(lb) & nzchar(ub), paste0("<", lb, ",", ub, "> "),
                  ifelse(nzchar(lb), paste0("<", lb, "> "),
                         ifelse(nzchar(ub), paste0("<", ub, "> "), "")))
  prior <- ifelse(nzchar(df$prior), df$prior, "(flat)")
  paste0(bound, df$class, group, usc(df$resp), usc(df$dpar),
         usc(df$nlpar), usc(df$coef), " ~ ", prior)
}

#' The string a parsed density is written as, for a specification built
#' from a prior object rather than a string. It parses back to the same
#' object.
#'
#' @noRd
prior_dist_string <- function(dist) {
  # brms's (flat) is written "", as a bounds-only specification is
  if (is.null(dist) || identical(dist$kind, "flat")) return("")
  if (identical(dist$kind, "dirichlet")) {
    a <- dist$alpha
    return(paste0("dirichlet(", if (length(a) == 1L) format(a) else {
      paste0("c(", paste(format(a), collapse = ", "), ")")
    }, ")"))
  }
  kind <- if (identical(dist$kind, "t")) "student_t" else dist$kind
  paste0(kind, "(", paste(unlist(dist[-1L]), collapse = ", "), ")")
}

#' @export
as.data.frame.frmtmb_priorlist <- function(x, row.names = NULL,
                                           optional = FALSE, ...) {
  frm_check_dots(...)
  specs <- unclass(x)
  chr <- function(f) {
    vapply(specs, function(s) {
      v <- s[[f]]
      if (is.null(v) || is.na(v)) "" else as.character(v)
    }, "")
  }
  bnd <- function(f) {
    vapply(specs, function(s) {
      v <- s[[f]]
      if (is.null(v) || is.na(v)) NA_character_ else as.character(v)
    }, "")
  }
  # the spelling a specification is WRITTEN with, so a density on a
  # distributional parameter itself reads as that parameter's class
  sp <- lapply(specs, spec_spelling)
  data.frame(
    prior = vapply(specs, function(s) {
      s[["prior"]] %||% prior_dist_string(s[["dist"]])
    }, ""),
    class = vapply(sp, `[[`, "", "class"),
    coef = chr("coef"), group = chr("group"), resp = chr("resp"),
    dpar = vapply(sp, `[[`, "", "dpar"),
    nlpar = chr("nlpar"), lb = bnd("lb"), ub = bnd("ub"),
    source = rep("user", length(specs)),
    row.names = row.names, stringsAsFactors = FALSE
  )
}

#' Column access on a prior specification
#'
#' A `frmtmb_priorlist` holds parsed specifications, and brms's prior
#' object is a data frame of strings. `$` reads the columns brms's
#' object has, from the table `as.data.frame()` builds, so
#' `set_prior("normal(0, 2)", class = c("b", "sd"))$class` is
#' `c("b", "sd")` in both packages. The name must match a column
#' exactly; anything else is `NULL`, as it is on a data frame.
#' Assigning a column rebuilds every specification from the edited
#' table with [set_prior()], so an edit is checked as a new call would
#' be.
#'
#' @param x A `frmtmb_priorlist`.
#' @param name A column: `prior`, `class`, `coef`, `group`, `resp`,
#'   `dpar`, `nlpar`, `lb`, `ub` or `source`.
#' @param value The new column, recycled as a data frame column is.
#' @return For `$`, a character vector with one element per
#'   specification. For `$<-`, the rebuilt `frmtmb_priorlist`.
#' @examples
#' pr <- set_prior("normal(0, 2)", class = c("b", "sd"))
#' pr$class
#' pr$prior[2] <- "exponential(1)"
#' pr
#' @name frmtmb_priorlist-columns
#' @export
`$.frmtmb_priorlist` <- function(x, name) {
  as.data.frame(x)[[name, exact = TRUE]]
}

#' @rdname frmtmb_priorlist-columns
#' @export
`$<-.frmtmb_priorlist` <- function(x, name, value) {
  df <- as.data.frame(x)
  cols <- setdiff(names(df), "source")
  if (!name %in% cols) {
    frm_stop("A prior specification has no column '", name, "' to assign. ",
             "The columns are ", paste(cols, collapse = ", "), call. = FALSE)
  }
  df[[name]] <- value
  out <- priorlist_from_rows(df, what = "the edited prior specification") %||%
    empty_prior()
  with_prior_route(out, attr(x, "route"))
}

#' An empty prior specification
#'
#' brms's `empty_prior()`: a prior object with no specifications, to add
#' specifications to with `+` or `c()`. [frm()] given it applies no
#' prior.
#'
#' @return A `frmtmb_priorlist` of length zero.
#' @examples
#' pr <- empty_prior()
#' pr <- pr + set_prior("normal(0, 1)", class = "b")
#' pr
#' @export
empty_prior <- function() {
  structure(list(), class = "frmtmb_priorlist")
}

#' Transform an object into a prior specification
#'
#' brms's `as.brmsprior()`. A data frame (or anything
#' `as.data.frame()` accepts) with a `prior` column becomes the object
#' [set_prior()] returns, one specification per row. Missing columns
#' take `set_prior()`'s defaults (`class = "b"`, empty `coef`, `group`,
#' `resp`, `dpar` and `nlpar`, no bounds) and columns `set_prior()` does
#' not take are dropped.
#'
#' The name is brms's, and so is the job: turn a table into the prior
#' object this package fits with. That object is a `frmtmb_priorlist`
#' rather than a `brmsprior`, because this package parses a density
#' when it is written rather than when the model is compiled. A
#' `brmsprior` built by brms is translated row by row, as [frm()]
#' translates one, and a table from [default_prior()] or
#' [validate_prior()] is read as written.
#'
#' A row whose `prior` is empty or `"(flat)"` and that carries no bound
#' is brms's `(flat)` on its slot, `set_prior("", ...)`: [frm()] applies
#' nothing there, and `frmtmb.sample::frm_sample()` reads it as `(flat)`
#' in place of its default, as brms does. A row whose `source` is
#' `"(vectorized)"`, which repeats the density of the class row above
#' it, is left out.
#'
#' @param x A data frame with a `prior` column, a `brmsprior`, a
#'   [default_prior()] table or a `frmtmb_priorlist`.
#' @return A `frmtmb_priorlist`.
#' @examples
#' as.brmsprior(data.frame(prior = "normal(0,1)", coef = c("a", "b")))
#' @export
as.brmsprior <- function(x) {
  if (inherits(x, "frmtmb_priorlist")) return(x)
  if (inherits(x, "brmsprior")) {
    return(as_priorlist(x) %||% empty_prior())
  }
  route <- if (inherits(x, "frmtmb_prior_rows")) attr(x, "route")
  if (inherits(x, "frmtmb_prior_rows")) check_table_slot_columns(x)
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!"prior" %in% names(x)) {
    frm_stop("as.brmsprior() needs a `prior` column", call. = FALSE)
  }
  # frmtmb's own table, coerced: its route is gone, and its (flat) rows
  # may be frm()'s defaults. brms's tables store "" there, not
  # "(flat)", so frmtmb's printed spelling marks the table whatever its
  # `source` column says, or if it has none
  if (is.null(route) && any(x[["prior"]] %in% "(flat)")) {
    route <- "table"
  }
  with_prior_route(priorlist_from_rows(x, what = "the table",
                                       mark = TRUE) %||% empty_prior(),
                   route)
}

#' A priorlist marked with the route of the default_prior() table it was
#' read from. A route = "fit" table's (flat) rows are frm()'s defaults,
#' not a user's choice, and frmtmb.sample refuses it rather than read
#' them as brms's (flat) (`sample_resolve_priors()`); the mark travels
#' through `+`, `c()`, a column edit, and a row or column selection or
#' `subset()` (`[.frmtmb_prior_rows`). The mark "table" is a plain
#' data frame holding frmtmb's printed `(flat)`, whose route
#' as.data.frame() dropped:
#' frmtmb.sample refuses it where its (flat) rows replace a proper brms
#' default, which only a route = "fit" table's rows do.
#'
#' @noRd
with_prior_route <- function(pl, route) {
  if (!is.null(pl) && length(route) == 1L && route %in% c("fit", "table")) {
    attr(pl, "route") <- route
  }
  pl
}

#' The route mark of several priorlists combined: "fit" when any of them
#' carries it, else "table" when any carries that.
#'
#' @noRd
combined_prior_route <- function(parts) {
  r <- vapply(parts, function(p) attr(p, "route") %||% "", "")
  if (any(r == "fit")) "fit" else if (any(r == "table")) "table"
}

#' Build a `frmtmb_priorlist` from a table in `set_prior()`'s own
#' vocabulary, one call per row. Every refused row is named in one
#' message, as `as_priorlist()` does for a brms table, because a table is
#' edited as a whole.
#'
#' With `mark = TRUE` (a table read as a prior, not a column edit of a
#' specification) each specification records where it came from:
#' `from_table` on a row with no density whose `source` is `"default"`,
#' whose bounds are the table restating the parameter's interval
#' (`drop_unbounding_slots()`; a row with no `source`, written by hand,
#' and one marked `"user"` are the user's and kept), and
#' `printed_flat` on a row that holds frmtmb's printed `"(flat)"`, which
#' brms never writes, whatever its `source` says (a coerced `route = "fit"`
#' table relabelled `"user"` is still frm()'s defaults); frmtmb.sample
#' checks these rows of a coerced table.
#'
#' @noRd
priorlist_from_rows <- function(x, what, mark = FALSE) {
  defaults <- list(class = "b", coef = "", group = "", resp = "",
                   dpar = "", nlpar = "", lb = NA, ub = NA)
  cell <- function(nm, i) {
    if (!nm %in% names(x)) return(defaults[[nm]])
    v <- x[[nm]][[i]]
    if (nm %in% c("lb", "ub")) return(v)
    if (is.na(v)) "" else as.character(v)
  }
  unset <- function(v) {
    is.null(v) || is.na(v) || (is.character(v) && !nzchar(v))
  }
  if ("tag" %in% names(x) && any(nzchar(x[["tag"]][!is.na(x[["tag"]])]))) {
    frm_stop("A tag names a prior for reuse inside a Stan program, which ",
             "frmtmb does not build. Drop the `tag` column", call. = FALSE)
  }
  out <- list()
  bad <- character(0)
  for (i in seq_len(nrow(x))) {
    if ("source" %in% names(x) &&
          identical(as.character(x[["source"]][[i]]), "(vectorized)")) {
      next
    }
    pr <- cell("prior", i)
    printed <- identical(pr, "(flat)")
    if (printed) pr <- ""
    lb <- cell("lb", i)
    ub <- cell("ub", i)
    src <- if ("source" %in% names(x)) as.character(x[["source"]][[i]])
    restated <- mark && !nzchar(pr) && identical(src, "default")
    mark_spec <- function(one) {
      if (is.null(one)) return(NULL)
      one <- unclass(one)
      if (mark && printed) {
        one[[1L]]$printed_flat <- TRUE
      }
      if (restated) one[[1L]]$from_table <- TRUE
      one
    }
    # a (flat) row with no bound is brms's (flat) on its slot: frm()
    # applies nothing there and frm_sample() reads it as brms's (flat) in
    # place of its default. A row set_prior() cannot spell is left out
    if (!nzchar(pr) && unset(lb) && unset(ub)) {
      one <- tryCatch(
        set_prior("", class = cell("class", i), coef = cell("coef", i),
                  group = cell("group", i), resp = cell("resp", i),
                  dpar = cell("dpar", i), nlpar = cell("nlpar", i)),
        error = function(e) NULL)
      if (!is.null(one)) out <- c(out, mark_spec(one))
      next
    }
    one <- tryCatch(
      set_prior(pr, class = cell("class", i), coef = cell("coef", i),
                group = cell("group", i), resp = cell("resp", i),
                dpar = cell("dpar", i), nlpar = cell("nlpar", i),
                lb = if (unset(lb)) NA else lb,
                ub = if (unset(ub)) NA else ub),
      error = function(e) e)
    if (inherits(one, "error")) {
      bad[[length(bad) + 1L]] <- paste0("row ", i, ": ",
                                        conditionMessage(one))
      one <- NULL
    }
    if (!is.null(one)) out <- c(out, mark_spec(one))
  }
  if (length(bad)) {
    frm_stop("Cannot read ", length(bad),
             if (length(bad) == 1L) " row" else " rows", " of ", what, ":\n",
             paste0("  ", bad, collapse = "\n"), call. = FALSE)
  }
  if (!length(out)) return(NULL)
  structure(out, class = "frmtmb_priorlist")
}

#' Default priors: the slots a prior can target
#'
#' brms's `default_prior()`, and `get_prior()`, which brms has kept as
#' its alias since 2.20.14: one row per slot a prior can target, with
#' the class/coef/dpar/group values to pass to [set_prior()]. Class
#' `"sd"` is targeted by `group` and `nlpar`, and lists a row per
#' coefficient of each group, as brms does; class `"cor"` has one row
#' per grouping factor, targeted by `group` alone, as in brms; the
#' residual-correlation classes (`"ar"`, `"ma"`, `"cosy"`, `"cortime"`)
#' by `resp`, with `lb` and `ub` where the parameter lives on an
#' interval (brms's -1 and 1 on a first-order `cov = TRUE` `ar` or `ma`;
#' for `cosy`, frm()'s window `-1/(d - 1)` to 1 on the default route and
#' brms's 0 to 1 on `route = "sample"`); class `"rescor"` has one row
#' and takes no `resp`; class `"theta"` has one row per mixture
#' response whose weights are a simplex, as in brms; and class
#' `"thetacov"` rows name the internal
#' covariance parameters that no brms class reaches (a `toep()`
#' correlation, a registered structure's own parameter), on the
#' internal scale. A parameter that a class reaches (a standard
#' deviation, an LKJ correlation, `rescor`, a residual-correlation
#' parameter) has that class as its one row, as in brms. Where the location
#' is several distributional parameters (a categorical or mixture
#' model), each one's `b`, `Intercept` and `sd` rows carry its `dpar`,
#' as in brms.
#'
#' A nonlinear parameter's coefficients are listed under class `"b"`
#' with its name in the `nlpar` column, the intercept among them, which
#' is how brms lists them and what [set_prior()] addresses (see its
#' Nonlinear parameters section).
#'
#' A distributional parameter is listed under whichever of its two
#' spellings the model offers: its OWN class where the model gives it
#' no predictor, and class `"Intercept"` with its name in the `dpar`
#' column where the model gives it a formula. brms lists the same two,
#' the same way round. See A distributional parameter's own class in
#' [set_prior()].
#'
#' An ordinal family has no intercept column, so its class `"Intercept"`
#' row names the THRESHOLD vector, which is what the same row means in
#' brms. See the Ordinal thresholds section of [set_prior()].
#'
#' @section Where the table differs from brms's:
#' The class `"thetacov"` rows are frmtmb's own. They name the internal
#' covariance parameters that no brms class names, such as a `car()`
#' dependence parameter or a `toep()` correlation, and appear only for
#' a model that has one. brms has no such class, and has none of those
#' parameters either.
#'
#' A covariance structure brms does not have, and whose columns share
#' one standard deviation (`homdiag()`, `ar1()`, ...), has no class
#' `"sd"` row per coefficient. Every other block has one per column,
#' as in brms (`sd_patient__Intercept`).
#'
#' A flat slot reads `"(flat)"` in the `prior` column, where brms stores
#' an empty string and prints `(flat)`.
#'
#' A mixture's `theta` row and a `mo()` term's `simo` row read
#' `"(flat)"` on the default route, where brms prints `dirichlet(1)`:
#' [frm()] applies no density to a simplex unless a row of yours gives
#' one. `route = "sample"` lists brms's `dirichlet(1)`.
#'
#' The `lb` and `ub` of a distributional parameter's own class row are
#' the ends brms declares where frmtmb's link holds the parameter (a log
#' link gives `lb = 0`, student()'s `nu` `lb = 1`, a logit link 0 and
#' 1). The values are frmtmb's, so a row passed back as `prior =` boxes
#' nothing on [frm()]'s route; a link that leaves the parameter
#' unbounded, such as an identity link on `sigma`, leaves the column
#' `NA`. A response is listed by its Stan name (`Ya` for `Y_a`), as in
#' brms.
#'
#' @section Which route the defaults describe:
#' Every column but `prior` is a property of the design, and the design
#' does not change with what is attached. The `prior` column is a
#' property of a ROUTE, and frmtmb has two of them with different
#' defaults: [frm()] is maximum likelihood and is flat in every slot
#' until a prior is set, while `frmtmb.sample::frm_sample()` applies
#' brms's weakly-informative defaults on both of its routes. `route`
#' makes the caller say which one is being asked about, so that the
#' answer is a property of the question rather than of the search path.
#'
#' `route = "fit"`, the default, reads no registry at all. Its table is
#' identical whatever extension packages are loaded.
#'
#' `route = "sample"` reads the defaults `frm_sample()` would apply,
#' which only frmtmb.sample can state. Without that package loaded the
#' call is refused rather than answered `(flat)`, because a flat table
#' would be a wrong answer about the sampling route and not a missing
#' one.
#'
#' brms's `default_prior()` describes what `brm()` would use, so the
#' brms reading of this function is `route = "sample"`. `route = "fit"`
#' has no brms counterpart: it describes `frm()`.
#'
#' The `route = "sample"` table describes the density `frm_sample()`
#' samples. Passed to [frm()] as `prior =`, it is read on frm()'s route,
#' where a `(flat)` row with `lb` and `ub` is a box with no density, as
#' every bounds-only specification is there. So the first-order
#' `cov = TRUE` `ar` or `ma`, `cosy` and `lagsar` rows, which print
#' brms's `(flat)` with the interval as `lb` and `ub`, give [frm()] the
#' constrained maximum on those parameters, not the mode of the sampled
#' density: `set_prior("uniform(-1, 1)", class = "ar")` and
#' `set_prior("", class = "ar", lb = -1, ub = 1)` give different
#' [frm()] fits. The prior object `prior_summary()` returns for a
#' `frm_sample()` run carries the densities, and passed to [frm()] gives
#' that mode.
#'
#' With frmtmb.sample attached, the example below with
#' `route = "sample"` added returns the same rows as the example below with brms's densities in
#' the `prior` column instead of `(flat)`: a Student-t on the intercept
#' centered on the response, a half-Student-t on `sigma` and on each
#' standard deviation, and `lkj(1)` on each correlation. Population-level
#' slopes stay `(flat)`, as they are in brms.
#'
#' @param object A `bf()` formula (with family), a plain formula, or
#'   an already fitted `frmtmb_fit`.
#' @param formula The same as `object`, under the name brms's
#'   `get_prior()` gives it.
#' @param data A data frame of model data (ignored when `object` is a
#'   fit).
#' @param family Family, when `object` does not carry one.
#' @param data2 Structural objects, as in [frm()] (ignored when
#'   `object` is a fit, which carries its own).
#' @param route Which route's defaults the `prior` column reports.
#'   `"fit"` (the default) reports the defaults [frm()] applies, which
#'   are flat in every slot; it consults no registry, so its answer
#'   does not depend on which packages are attached. `"sample"` reports
#'   the defaults `frmtmb.sample::frm_sample()` applies, and refuses
#'   when no package has registered any. The returned object records
#'   the route and `print()` names it on its first line.
#' @param ... For `get_prior()`, the arguments of `default_prior()`.
#' @return A data frame of class `frmtmb_prior_rows` with brms's columns
#'   `prior`, `class`, `coef`, `group`, `resp`, `dpar`, `nlpar`, `lb`,
#'   `ub` and `source`, and a `route` attribute. `source` is
#'   `"default"` on every row; [validate_prior()] marks the rows a user
#'   set.
#' @seealso [validate_prior()] for the table with a prior filled in.
#' @examples
#' dd <- data.frame(y = rnorm(60), x = rnorm(60),
#'                  g = factor(rep(1:6, 10)))
#' # what frm() applies: flat, whatever else is loaded. For what
#' # frm_sample() applies, see "Which route the defaults describe"
#' default_prior(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' # the same table under brms's older name
#' get_prior(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' @export
default_prior <- function(object, data = NULL, family = NULL,
                          data2 = list(), route = c("fit", "sample")) {
  route <- frm_match_arg(route)
  # refused before the frame is assembled: a route nothing can answer is
  # unanswerable for every model, so the work would be thrown away
  if (identical(route, "sample")) require_prior_defaults()
  # check_response = FALSE because brms's default_prior() never reads
  # the response: it answers for a binomial model written without
  # trials() and for a response the family refuses; frm() refuses both
  design <- prior_design(object, data, family, data2,
                         check_response = FALSE)
  prior_table(design$spec, design$frame, route)
}

#' @rdname default_prior
#' @export
get_prior <- function(formula, ...) {
  default_prior(formula, ...)
}

#' The spec and frame a prior table and a prior check are read from.
#'
#' @noRd
prior_design <- function(object, data, family, data2,
                         check_response = TRUE) {
  if (inherits(object, "frmtmb_fit")) {
    return(list(spec = object$spec, frame = object$frame))
  }
  bform <- expand_dot_bform(as_bform(object, family), data)
  bform <- resolve_deferred_families(bform, data)
  spec <- parse_spec(bform)
  frame <- assemble_frame(spec, data, data2 = data2,
                         check_response = check_response)
  # the table is built from the spec's primary_dpars and nlpars, so
  # it needs the finalized families: a family that derived its dpars
  # from the response would otherwise be tabled under the vocabulary
  # it was written with, and the fit route would disagree with the
  # formula route. No in-repo family does that today.
  spec <- carry_finalized_responses(spec, frame)
  list(spec = spec, frame = frame)
}

#' Check a prior against a model
#'
#' brms's `validate_prior()`: resolve a prior specification against the
#' model it is meant for, refuse it if any part of it addresses nothing
#' the model has, and return the whole [default_prior()] table with the
#' prior filled in. Fitting runs the same check, so a prior this
#' function accepts is one [frm()] accepts, and a prior it refuses is
#' refused here with the message the fit would give, before any fitting
#' work.
#'
#' A row the prior sets reads `source = "user"`. A row that takes its
#' density from a class row above it, the coefficients under a class
#' `"b"` prior or the blocks under a class `"sd"` prior, reads
#' `source = "(vectorized)"` and repeats that density, as brms prints
#' it. Every other row keeps its default.
#'
#' Two specifications for the same slot are refused, as [frm()] and
#' brms refuse them. Where specifications for different slots reach one
#' parameter, the table shows the more specific one, which is the one
#' [frm()] applies; see [set_prior()].
#'
#' The table can be passed back as `prior =`: [frm()] reads a
#' `frmtmb_prior_rows` table the way [as.brmsprior()] does, applying the
#' rows with a density or a bound and skipping the flat and
#' vectorized ones.
#'
#' @inheritParams default_prior
#' @param prior A `frmtmb_priorlist` from [set_prior()], a `brmsprior`,
#'   or `NULL` for none.
#' @param formula A `bf()` formula (with family) or a plain formula.
#' @return A `frmtmb_prior_rows` table, as [default_prior()] returns.
#' @examples
#' dd <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60),
#'                  g = factor(rep(1:6, 10)))
#' validate_prior(prior(normal(0, 10), class = b) +
#'                  prior(cauchy(0, 2), class = sd),
#'                y ~ x + z + (1 | g), data = dd)
#' # a prior on a coefficient the model does not have is refused
#' try(validate_prior(prior(normal(0, 1), coef = w), y ~ x, data = dd))
#' @export
validate_prior <- function(prior, formula, data, family = NULL,
                           data2 = list(), route = c("fit", "sample")) {
  route <- frm_match_arg(route)
  if (identical(route, "sample")) require_prior_defaults()
  pl <- as_priorlist(prior) %||% empty_prior()
  if (!inherits(pl, "frmtmb_priorlist")) {
    frm_stop("validate_prior() takes a prior built by set_prior() or ",
             "prior(), or a brms prior table; got ", arg_desc(prior),
             call. = FALSE)
  }
  check_prior_slots(pl)
  # brms's validate_prior() never reads the response either, so it
  # answers the models default_prior() answers
  design <- prior_design(formula, data, family, data2,
                         check_response = FALSE)
  # the fit's own resolution, so every refusal is the one frm() gives
  resolve_priorlist(design, pl)
  tab <- prior_table(design$spec, design$frame, route)
  fill_prior_table(tab, pl)
}

#' Write a prior specification into a [default_prior()] table: the
#' rows it addresses by name first, in the order the resolver applies
#' them so the more specific one wins, and then the rows below a class
#' row it set. Reading the table must never show a density the fit does
#' not apply.
#'
#' @noRd
fill_prior_table <- function(tab, pl) {
  cols <- c("class", "coef", "group", "resp", "dpar", "nlpar")
  # both sides in brms's spelling: the table writes sx_1 where a prior
  # written against it before may say s(x).fx1
  bare <- function(v) par_name_bare(prior_coef_brms(v))
  # which rows a specification's resp, dpar and nlpar reach, read the
  # way the resolver reads them. No resp means every response; in a
  # multivariate model only a class with no response key gets that far,
  # because resp_missing_refusal() stops the others. A
  # class cor specification with no dpar or nlpar reaches the blocks of
  # every predictor. A class sd one reaches its own prefix only, as in
  # brms (sd_spec_reach())
  covers <- function(resp, dpar, nlpar, class, rows) {
    wide <- identical(class, "cor")
    sd <- class %in% c("sd", "sds")
    (rows$resp == resp | (!sd & !nzchar(resp))) &
      (rows$dpar == dpar | (wide & !nzchar(dpar))) &
      (rows$nlpar == nlpar | (wide & !nzchar(nlpar)))
  }
  user <- as.data.frame(structure(prior_specificity_order(pl),
                                  class = "frmtmb_priorlist"))
  for (i in seq_len(nrow(user))) {
    u <- user[i, ]
    # the table lists a response by its Stan name (Ya for Y_a), and a
    # specification may use either
    if (nzchar(u$resp)) u$resp <- brms_stan_name(u$resp)
    hit <- tab$class == u$class & tab$group == u$group &
      covers(u$resp, u$dpar, u$nlpar, u$class, tab) &
      (tab$coef == u$coef | bare(tab$coef) == bare(u$coef))
    if (!any(hit)) {
      # the resolver accepted it, so it addresses something: a slot the
      # table lists under a wider row, such as a response of a
      # multivariate model. It is appended rather than lost
      extra <- tab[rep(1L, 1L), , drop = FALSE]
      extra[1L, cols] <- u[cols]
      extra$prior <- "(flat)"
      extra$lb <- NA_real_
      extra$ub <- NA_real_
      tab <- rbind(tab, extra)
      hit <- c(logical(nrow(tab) - 1L), TRUE)
    }
    if (nzchar(u$prior)) {
      tab$prior[hit] <- u$prior
      tab$source[hit] <- "user"
    }
    if (!is.na(u$lb)) {
      tab$lb[hit] <- as.numeric(u$lb)
      tab$source[hit] <- "user"
    }
    if (!is.na(u$ub)) {
      tab$ub[hit] <- as.numeric(u$ub)
      tab$source[hit] <- "user"
    }
  }
  # a row the prior did not name takes its density from the user row
  # the resolver applies over it: of the class rows that reach it, the
  # most specific, as prior_specificity_order() ranks them. Parents are
  # looked for anywhere in the table, because a dpar- or resp-specific
  # class row the prior names may have been appended at its end
  nz <- function(v) as.integer(nzchar(v))
  rank <- 10L * nz(tab$group) + nz(tab$resp) + nz(tab$dpar) + nz(tab$nlpar)
  is_user <- tab$source == "user" & tab$prior != "(flat)"
  for (i in seq_len(nrow(tab))) {
    if (!identical(tab$source[i], "default") ||
        !identical(tab$prior[i], "(flat)")) {
      next
    }
    if (!nzchar(tab$coef[i]) && !nzchar(tab$group[i]) &&
        !nzchar(tab$dpar[i]) && !nzchar(tab$resp[i]) &&
        !nzchar(tab$nlpar[i])) {
      next
    }
    parent <- vapply(seq_len(nrow(tab)), function(j) {
      covers(tab$resp[j], tab$dpar[j], tab$nlpar[j], tab$class[j],
             tab[i, ])
    }, TRUE)
    up <- which(tab$class == tab$class[i] & parent & is_user &
                  !nzchar(tab$coef) &
                  (if (nzchar(tab$coef[i])) {
                    tab$group == tab$group[i] | !nzchar(tab$group)
                  } else if (nzchar(tab$group[i])) {
                    !nzchar(tab$group)
                  } else {
                    !nzchar(tab$group)
                  }) &
                  seq_len(nrow(tab)) != i)
    if (!length(up)) next
    best <- up[rank[up] == max(rank[up])]
    tab$prior[i] <- tab$prior[best[length(best)]]
    tab$source[i] <- "(vectorized)"
  }
  tab <- prior_rows_sd_order(tab)
  rownames(tab) <- NULL
  tab
}

#' The rows of a filled table in brms's order.
#' brms's validate_prior() and prior_summary() order the rows by
#' `order(class, group, resp, dpar, nlpar, coef)`, not by default_prior()'s
#' `order(resp, dpar, ...)`: class by class, and within class `"sd"`
#' every class-wide row first, then group by group, the responses inside
#' each (dev/prilabel-rev-log/brmsfit.txt, dev/brmsnames-1024-order.R).
#' frmtmb's own class `"thetacov"`, which brms does not have, stays
#' last.
#'
#' @noRd
prior_rows_sd_order <- function(tab) {
  if (nrow(tab) < 2L) return(tab)
  keep <- which(tab$class != "thetacov")
  s <- as.data.frame(tab)[keep, , drop = FALSE]
  idx <- c(keep[with(s, order(class, group, resp, dpar, nlpar, coef))],
           which(tab$class == "thetacov"))
  # assigned in place, so the table keeps its class and attributes
  tab[seq_len(nrow(tab)), ] <- tab[idx, , drop = FALSE]
  tab
}

#' brms's spelling of a coefficient in the prior table.
#'
#' A design column is named by `model.matrix()`, and brms renames it
#' (`rename()`, `brms_rename()` here): `(Intercept)` is `Intercept`,
#' `log(xp)` is `logxp`, `I(x^2)` is `IxE2` and `poly(x, 2)1` is
#' `polyx21`, the names `variables()` gives after `b_`. The unpenalized
#' column of a smooth, `s(x).fx1`, is brms's `sx_1`. The resolver takes
#' either spelling (`prior_coef_match()`), so a prior written against
#' the design column still lands.
#'
#' @noRd
prior_coef_brms <- function(cn) {
  out <- brms_rename(cn)
  fx <- grepl("[.]fx[0-9]+$", cn)
  if (any(fx)) {
    lab <- brms_rename(sub("[.]fx[0-9]+$", "", cn[fx]))
    out[fx] <- paste0(lab, "_", sub("^.*[.]fx([0-9]+)$", "\\1", cn[fx]))
  }
  out
}

#' A block's coefficient rows in brms's spelling and brms's order.
#'
#' brms sorts its prior table by coefficient within a class
#' (`.default_prior()`, `order(..., class, group, coef)`), so a slope
#' named `z` follows a smooth's `sx_1` whatever order the formula put
#' them in. `order()` is brms's own call here, locale and all.
#'
#' @noRd
prior_coef_rows <- function(cn) {
  out <- prior_coef_brms(cn)
  out[order(out)]
}

#' Which design columns a written `coef` names: the column name, the same
#' with parentheses dropped (`Intercept`), or brms's spelling of it.
#'
#' @noRd
prior_coef_match <- function(cn, coef) {
  cn == coef | par_name_bare(cn) == par_name_bare(coef) |
    prior_coef_brms(cn) == coef
}

#' Which of brms's coefficient names `bn` (a block's standard deviations,
#' a `cs()` term's coef) a written `coef` names: brms's name itself, or
#' the design column it renames, so `coef = "I(x^2)"` reaches `IxE2`
#' here as it does for class `"b"` (`prior_coef_match()`).
#'
#' @noRd
prior_coef_match_brms <- function(bn, coef) {
  !is.na(bn) & (bn == coef | bn == par_name_bare(coef) |
                  bn == brms_rename(coef))
}

#' The [default_prior()] table for an assembled model.
#'
#' @noRd
prior_table <- function(spec, frame, route) {
  multi <- length(spec$responses) > 1L
  acc <- new.env(parent = emptyenv())
  acc$rows <- list()
  # The fit route reads no registry, deliberately. It once did, and a
  # loaded sampling package then changed the answer of a call that had
  # asked about frm(): same call, same fit, a different table depending
  # on what was attached. Asking the caller which route they mean is
  # what makes the answer theirs rather than the search path's.
  defs <- if (identical(route, "sample")) {
    registered_prior_defaults(spec, frame)
  } else {
    list()
  }
  add <- function(class, coef = "", group = "", dpar = "", nlpar = "",
                  resp = "", lb = NA_real_, dflt = NULL, ub = NA_real_) {
    # a default speaks for a CLASS, not for one coefficient of it: brms
    # reports the class row and leaves the per-coefficient rows flat, and
    # a per-coefficient row here would claim a default nothing applies.
    # A default on cor is written class-wide, as brms's cor rows carry no
    # prefix; one on sd is written per prefix, as brms's sd rows are
    # The exception is a default WRITTEN per coefficient, which a gp()
    # length scale's is: brms tunes its inv_gamma to each sub-GP's own
    # distances and lists it on that sub-GP's row
    slot <- prior_slot_key(class, if (identical(class, "cor")) "" else dpar,
                           nlpar, resp)
    # a group row inherits the class row's density, and brms prints it
    # "" (dev/meme-out/fix-brms-grp.txt): sd, cor and corme groups, a
    # level of thres(gr = ). Printing the inherited default there made
    # it an explicit prior when the table was passed back, so an edited
    # class row never reached the groups. No default is written per group
    d <- if (nzchar(coef)) {
      defs[[paste0(slot, "|", coef)]]
    } else if (!nzchar(group)) {
      defs[[slot]]
    }
    # brms's column order, so a table read by position lines up with
    # the one brms returns. A response is listed by its Stan name, Ya for
    # Y_a, as brms lists it; set_prior(resp =) takes either
    acc$rows[[length(acc$rows) + 1L]] <- data.frame(
      prior = as.vector(d %||% dflt %||% "(flat)"), class = class,
      coef = coef,
      group = group,
      resp = if (nzchar(resp)) brms_stan_name(resp) else "",
      dpar = dpar, nlpar = nlpar, lb = lb,
      ub = ub, source = "default"
    )
  }

  # the threshold rows of an ordinal location, its body's as well as its
  # design's: a nonlinear location has thresholds all the same
  add_thres_rows <- function(ob, resp_lab) {
    # an ordinal family has no intercept column: the thresholds
    # replace it, and class "Intercept" is what addresses them here as
    # it does in brms. Under sum_to_zero brms's Intercept is a vector
    # frmtmb does not have (ordinal_threshold_entry()), and under
    # equidistant the distance between thresholds is class "delta",
    # listed once for the model and once per level of thres(gr = ).
    # An ordinal mixture's component k lists its own under dpar
    # "mu<k>"; the vector an order = "mu" mixture shares is listed
    # once, with no dpar, as brms lists its fixed_Intercept
    th <- ob$fam[["thres"]]
    type <- th[["type"]] %||% "flexible"
    grouped <- isTRUE(th[["grouped"]])
    tdp <- ob$prior_dpar
    if (identical(type, "equidistant")) {
      # brms bounds delta below by 0 where the thresholds are ordered,
      # and says so in its table
      lb_d <- if (ob$ordered) 0 else NA_real_
      add("delta", dpar = tdp, resp = resp_lab, lb = lb_d)
      if (grouped) {
        for (g in th[["groups"]]) {
          add("delta", group = g, dpar = tdp, resp = resp_lab, lb = lb_d)
        }
      }
    }
    if (!identical(type, "sum_to_zero")) {
      add("Intercept", dpar = tdp, resp = resp_lab)
      # under flexible thresholds brms lists one row per threshold,
      # coef = "1", "2", ..., under each level of thres(gr = ) when
      # they are grouped; equidistant thresholds have none. The count
      # is the block's own component: in a mixture the plain
      # "tau_raw" component does not exist, and each row carries the
      # block's dpar, "mu<k>" under order = "none" and none for the
      # vector an order = "mu" mixture shares, as brms lists them
      flex <- identical(type, "flexible")
      if (!grouped && flex) {
        K1 <- length(frame[["par_template"]][[ob$comp]])
        for (k in seq_len(K1)) {
          add("Intercept", coef = as.character(k), dpar = tdp,
              resp = resp_lab)
        }
      }
      # one row per level of thres(gr = ), each a threshold vector of
      # its own that group = addresses, as brms lists them
      if (grouped) {
        for (gi in seq_along(th[["groups"]])) {
          g <- th[["groups"]][gi]
          add("Intercept", group = g, dpar = tdp, resp = resp_lab)
          if (flex) {
            for (k in seq_len(th[["nthres"]][gi])) {
              add("Intercept", coef = as.character(k), group = g,
                  dpar = tdp, resp = resp_lab)
            }
          }
        }
      }
    }
  }

  simo_rows <- list()
  for (lp in frame[["linpreds"]]) {
    if (!is.null(lp[["nl_body"]]) &&
          !is.null(ob <- ord_lp_block(frame, spec, lp)) &&
          (!ob$shared || identical(ob$k, 1L)) &&
          length(frame[["par_template"]][[ob$comp]] %||% numeric(0))) {
      add_thres_rows(ob, if (multi && !isTRUE(lp[["shared"]])) lp[["resp"]]
                     else "")
    }
    # an equated dpar has no parameter of its own; its target's row is
    # the one brms lists
    if (!is.null(lp[["constant"]]) || !is.null(lp[["nl_body"]]) ||
          !is.null(lp[["equate"]])) next
    rspec <- spec$responses[[lp[["resp"]]]]
    # location dpars are the default target (dpar = ""), matching
    # set_prior()'s resolution
    dpar_lab <- lp_prior_dpar(rspec, lp[["dpar"]])
    # the shared nu of a Student-t rescor model has no response
    resp_lab <- if (multi && !isTRUE(lp[["shared"]])) lp[["resp"]] else ""
    nl_lab <- if (lp[["dpar"]] %in% (rspec$nlpars %||% character(0))) {
      lp[["dpar"]]
    } else {
      ""
    }
    # one simo row per mo() simplex, as brms lists them; added after the
    # other classes, where brms's table puts them
    for (mi in lp[["mo"]] %||% list()) {
      simo_rows[[length(simo_rows) + 1L]] <- list(
        coef = paste0(mi$label, "1"),
        dpar = if (nzchar(nl_lab)) "" else dpar_lab, nlpar = nl_lab,
        resp = resp_lab)
    }
    cn <- colnames(lp[["X"]])
    # a nonlinear parameter's sub-formula is not centered, so its whole
    # coefficient vector including the intercept is class "b" - brms's
    # own listing, and what set_prior(nlpar =) addresses
    if (nzchar(nl_lab)) {
      if (length(cn)) {
        add("b", dpar = dpar_lab, nlpar = nl_lab, resp = resp_lab)
        for (co in prior_coef_rows(cn)) {
          add("b", coef = co, dpar = dpar_lab, nlpar = nl_lab,
              resp = resp_lab)
        }
      }
      next
    }
    # a distributional parameter with no predictor of its own is
    # addressed by its own class, on its own scale: brms lists the same
    # row, and set_prior() refuses the link-scale spelling there
    if (nzchar(dpar_lab) && !lp[["dpar"]] %in% rspec$primary_dpars &&
          !dpar_has_predictor(spec, lp)) {
      # unless the class is one this package refuses BY NAME. A mixture
      # proportion is a predictor-free dpar that is no class of its own:
      # the weights together are the simplex class "theta", listed
      # below, as brms lists them. Advertising a slot nothing can fill
      # is worse than leaving it out
      if (!is.null(brms_prior_class_refusal(lp[["dpar"]]))) next
      if (length(cn)) {
        # brms prints the parameter's declared interval here (sigma
        # lb = 0, zi 0 to 1). The interval is the route's: the support
        # frm()'s link gives the parameter, and on the sampling route
        # any bound the default adds to it (brms's nu above 1 under a
        # log link), so a table passed back as prior = keeps the model
        bd <- dpar_row_bounds(lp[["dpar"]], lp[["link"]], route,
                              defs[[prior_slot_key(lp[["dpar"]], "", "",
                                                   resp_lab)]])
        add(lp[["dpar"]], resp = resp_lab, lb = bd[[1L]], ub = bd[[2L]])
      }
      next
    }
    icpt_b <- isFALSE(lp[["center"]])
    if ("(Intercept)" %in% cn && !icpt_b) {
      add("Intercept", dpar = dpar_lab, resp = resp_lab)
    } else if (!is.null(ob <- ord_lp_block(frame, spec, lp)) &&
                 (!ob$shared || identical(ob$k, 1L)) &&
                 length(frame[["par_template"]][[ob$comp]] %||%
                          numeric(0))) {
      add_thres_rows(ob, resp_lab)
    }
    # cs() terms are class "b" rows under their own coef, as brms lists
    # them; the resolver reaches them through the same class
    # brms spells the uncentered intercept's coef "Intercept"
    others <- c(if (icpt_b) sub("^[(]Intercept[)]$", "Intercept", cn) else
                  setdiff(cn, "(Intercept)"),
                vapply(lp[["cs"]] %||% list(), cs_term_coef, ""))
    if (length(others)) {
      add("b", dpar = dpar_lab, resp = resp_lab)
      for (co in prior_coef_rows(others)) {
        add("b", coef = co, dpar = dpar_lab, resp = resp_lab)
      }
    }
  }

  sd_rows <- list()
  cor_rows <- list()
  gp_rows <- list()
  sm_rows <- list()
  for (bk in frame[["re_blocks"]]) {
    # a latent residual's rows come with the autocorrelation terms, below
    if (identical(bk[["covstruct"]], "latres")) next
    key <- list(group = bk[["group_name"]], nlpar = block_nlpar(spec, frame,
                                                                bk),
                dpar = block_dpar(spec, frame, bk),
                resp = if (multi) block_resp(frame, bk) else "")
    if (bk[["covstruct"]] %in% c("gp", "hsgp")) {
      # brms's classes sdgp and lscale, keyed by the prefix class "sd"
      # uses, coef the sub-GP (frame_gp()'s sfx1 and sfx2)
      sp <- unique(block_sd_prefix(spec, frame, bk)[, c("resp", "dpar",
                                                        "nlpar")])
      for (i in seq_len(nrow(sp))) {
        gp_rows[[length(gp_rows) + 1L]] <- list(
          nlpar = sp$nlpar[i], dpar = sp$dpar[i], resp = sp$resp[i],
          sfx1 = bk[["gp_brms"]][["sfx1"]],
          sfx2 = bk[["gp_brms"]][["sfx2"]])
      }
      next
    }
    # a smooth's sd is brms's class sds, keyed by the prefix class "sd"
    # uses, coef the term as written; a by-smooth's levels and a t2()'s
    # penalties share the one row
    if (identical(bk[["covstruct"]], "smooth")) {
      sm_rows[[length(sm_rows) + 1L]] <- cbind(
        unique(block_sd_prefix(spec, frame, bk)[, c("resp", "dpar",
                                                    "nlpar")]),
        coef = block_sm_term(bk), stringsAsFactors = FALSE)
      next
    }
    # brms lists sd rows per prefix, so a block spanning mu and sigma
    # has a row for each, and below each group row one per coefficient
    # (sd_spec_reach() is the rule the rows describe)
    sp <- block_sd_prefix(spec, frame, bk)
    # a block with no standard deviation of its own (rr(), whose
    # loadings carry its scale) has no sd row to list
    if (!nrow(sp)) next
    cf <- block_sd_coefs(frame, bk)
    sd_rows[[length(sd_rows) + 1L]] <- data.frame(
      group = bk[["group_name"]], nlpar = sp$nlpar, dpar = sp$dpar,
      resp = sp$resp, coef = if (nrow(sp)) cf[sp$k] else character(0),
      stringsAsFactors = FALSE)
    if (identical(block_cor_prior(bk), "lkj")) {
      cor_rows[[length(cor_rows) + 1L]] <- key
    }
  }
  sd_rows <- do.call(rbind, sd_rows)
  if (NROW(sd_rows)) {
    # the class-wide row of each prefix, its group rows and their
    # coefficient rows, in brms's order(resp, dpar, nlpar, class, group,
    # coef) (.default_prior()); `""` sorts first, so each wider row
    # comes before the rows it covers
    wide <- unique(rbind(
      transform(sd_rows, group = "", coef = ""),
      transform(sd_rows, coef = ""),
      sd_rows[!is.na(sd_rows$coef), , drop = FALSE]))
    wide <- wide[with(wide, order(resp, dpar, nlpar, group, coef)), ,
                 drop = FALSE]
    for (i in seq_len(nrow(wide))) {
      # brms bounds the class row below by 0 and leaves the group and
      # coefficient rows without one, as for sds; frmtmb holds every
      # standard deviation on the log scale, so the bound restates it
      cw <- !nzchar(wide$group[i]) && !nzchar(wide$coef[i])
      add("sd", coef = wide$coef[i], group = wide$group[i],
          dpar = wide$dpar[i], nlpar = wide$nlpar[i], resp = wide$resp[i],
          lb = if (cw) 0 else NA_real_)
    }
  }
  if (length(cor_rows)) {
    add("cor")
    # brms keys a correlation row by group alone, one row however many
    # predictors or responses have a correlated block on that factor;
    # the duplicates go with unique() below
    for (k in cor_rows) add("cor", group = k$group)
  }
  # brms lists lscale before sdgp, each class-wide and then per sub-GP,
  # bounded below by 0
  for (cl in c("lscale", "sdgp")) {
    pre <- unique(lapply(gp_rows, `[`, c("dpar", "nlpar", "resp")))
    for (k in pre) add(cl, dpar = k$dpar, nlpar = k$nlpar, resp = k$resp,
                       lb = 0)
    for (k in gp_rows) {
      for (co in if (identical(cl, "sdgp")) k$sfx1 else k$sfx2) {
        add(cl, coef = co, dpar = k$dpar, nlpar = k$nlpar, resp = k$resp,
            lb = 0)
      }
    }
  }
  # brms bounds the class row of sds below by 0 and leaves the term
  # rows without one
  if (length(sm_rows)) {
    sm_rows <- unique(do.call(rbind, sm_rows))
    pre <- unique(sm_rows[, c("resp", "dpar", "nlpar")])
    for (i in seq_len(nrow(pre))) {
      add("sds", dpar = pre$dpar[i], nlpar = pre$nlpar[i], resp = pre$resp[i],
          lb = 0)
    }
    for (i in seq_len(nrow(sm_rows))) {
      add("sds", coef = sm_rows$coef[i], dpar = sm_rows$dpar[i],
          nlpar = sm_rows$nlpar[i], resp = sm_rows$resp[i])
    }
  }
  # the R-side residual structures, under the class names brms shows for
  # them. `resp` narrows a class to one response, as it does above
  for (rs in names(frame_ac_terms(frame))) {
    ac <- frame_ac_terms(frame)[[rs]]
    resp_lab <- if (multi) rs else ""
    for (cl in names(autocor_prior_classes)) {
      if (!length(autocor_class_idx(ac, cl))) next
      bd <- autocor_class_bounds(ac, cl, route)
      add(cl, resp = resp_lab, lb = bd[[1L]], ub = bd[[2L]])
    }
    # brms's SD of the latent residuals, one per response
    if (isTRUE(ac[["latent"]])) add("sderr", resp = resp_lab, lb = 0)
    # a registry term's bounded parameters (sar()'s lagsar), under
    # their natural names and on their interval, as brms lists them
    for (pr in autocor_seam_bounded(ac)) {
      add(pr$name, resp = resp_lab, lb = pr$lower, ub = pr$upper)
    }
  }
  if (length(frame[["par_template"]][["thetar"]] %||% numeric(0))) add("rescor")
  # a logistic_normal() response's correlations, brms's class lncor;
  # frmtmb.sample supplies brms's lkj(1) default, as for rescor. One row
  # per such response, which a multivariate model names, as brms does
  for (b in lncor_blocks(list(spec = spec, frame = frame))) {
    add("lncor", resp = if (multi) b$resp else "")
  }
  # brms's prior_Xme(): meanme and sdme under a class row and one row per
  # me() variable, sdme bounded below by 0 on its class row as brms
  # declares it, and for each correlated group a class-wide corme row
  # and, under gr =, a row for that grouping variable
  me_fr <- frame[["me"]]
  if (!is.null(me_fr)) {
    me_coefs <- vapply(me_fr$terms, `[[`, "", "coef")
    add("meanme")
    for (co in me_coefs) add("meanme", coef = co)
    add("sdme", lb = 0)
    for (co in me_coefs) add("sdme", coef = co)
    me_cor <- Filter(function(g) isTRUE(g$cor), me_fr$groups)
    if (length(me_cor)) add("corme")
    for (g in me_cor) if (nzchar(g$gr)) add("corme", group = g$gr)
  }
  # brms's default on a simplex is dirichlet(1), the flat density on it;
  # frm() applies no density there, and frm_sample() applies brms's
  for (sr in simo_rows) {
    add("simo", coef = sr$coef, dpar = sr$dpar, nlpar = sr$nlpar,
        resp = sr$resp,
        dflt = if (identical(route, "sample")) "dirichlet(1)")
  }
  # and on a simplex a family declares, one row per response under its
  # brms name: class sbhaz for a cox() baseline
  for (tm in family_simplex_terms(frame, spec)) {
    add(tm$name, resp = if (multi) tm$resp else "",
        dflt = if (identical(route, "sample")) "dirichlet(1)")
  }
  # and on a mixture's weights where no weight has a formula or a fixed
  # value, brms's class theta, one row per such response
  for (mw in mix_weight_simplexes(spec, frame)) {
    add("theta", resp = if (multi) mw$resp else "",
        dflt = if (identical(route, "sample")) "dirichlet(1)")
  }

  # class "thetacov" is the internal spelling of the covariance parameters
  # brms has no class for, across all three covariance components, so
  # these rows name one internal parameter on its own.
  #
  # [[ ]] rather than $ here and below: `$theta` partial-matches
  # `thetaac` in a model that has a residual structure and no random
  # effects, which offered a random-effect row for a model with none.
  #
  # A parameter that a class reaches (a standard deviation, an LKJ
  # correlation, rescor, ar, cosy, cortime, a registry term's lagsar) is
  # listed once, under that class above, as brms lists it: a second row
  # would be a second prior slot on the same parameter
  own_class <- c(autocor_class_coefs(frame)$coef,
                 cov_class_coefs(spec, frame)$name)
  theta_rows <- character(0)
  for (cmp in theta_components) {
    v <- frame[["par_template"]][[cmp]] %||% numeric(0)
    if (!length(v)) next
    nms <- par_template_names(v, cmp)
    theta_rows <- c(theta_rows, nms[!nms %in% own_class])
  }
  # the class-wide row covers the random-effect positions no class
  # reaches (theta_coef_target()), so it is listed where there are some
  th_all <- frame[["par_template"]][["theta"]] %||% numeric(0)
  if (length(th_all) &&
        any(!par_template_names(th_all, "theta") %in% own_class)) {
    add("thetacov")
  }
  for (nm in theta_rows) add("thetacov", coef = nm)

  out <- unique(do.call(rbind, acc$rows))
  # brms's row order (.default_prior(): resp, dpar, nlpar, class, group,
  # coef, with R's order(), locale and all), so b comes before cor,
  # Intercept and sd; frmtmb's own class "thetacov", which brms does not
  # have, stays last in its own order
  if (!is.null(out)) {
    own <- out$class == "thetacov"
    brm <- out[!own, , drop = FALSE]
    brm <- brm[with(brm, order(resp, dpar, nlpar, class, group, coef)), ,
               drop = FALSE]
    out <- rbind(brm, out[own, , drop = FALSE])
  }
  rownames(out) <- NULL
  attr(out, "route") <- route
  class(out) <- c("frmtmb_prior_rows", "data.frame")
  out
}

#' The `lb` and `ub` of a distributional parameter's own class row.
#'
#' On either route, at the ends brms declares a bound on, the ends of
#' the link's image: a log link holds the
#' parameter above 0 and a logit link inside (0, 1), and student()'s
#' logm1 holds nu above 1. Those are restatements: passed back as
#' `prior =`, they map to an infinite internal bound and box nothing
#' (`internal_bound()`). On the sampling route a bound that the default
#' itself carries is added, because frm_sample() samples the parameter
#' inside it (brms's nu above 1 under a log link, `ndt` below the
#' smallest response).
#'
#' @noRd
dpar_row_bounds <- function(dpar, link, route, dflt = NULL) {
  # only the ends brms declares (dpar_bounds()): xi's link keeps it above
  # -1, and brms prints no bound there, since it samples xi through tmp_xi
  own <- prior_class_bounds(list(natural = TRUE, dpar = dpar))
  img <- link_image(link)
  bd <- c(lb = if (own[["lb"]] && is.finite(img[1L])) img[1L] else NA_real_,
          ub = if (own[["ub"]] && is.finite(img[2L])) img[2L] else NA_real_)
  if (identical(route, "sample") && !is.null(dflt)) {
    dl <- attr(dflt, "lb") %||% NA_real_
    du <- attr(dflt, "ub") %||% NA_real_
    if (!is.na(dl) && (is.na(bd[["lb"]]) || dl > bd[["lb"]])) bd[["lb"]] <- dl
    if (!is.na(du) && (is.na(bd[["ub"]]) || du < bd[["ub"]])) bd[["ub"]] <- du
  }
  bd
}

#' The ends of a link's image, `linkinv(-Inf)` and `linkinv(Inf)`, with
#' `-Inf`/`Inf` for an end that is unbounded or that the inverse cannot
#' evaluate. An end is read far out as well, where `linkinv()` cannot
#' take an infinite argument: two distant points that agree are an end.
#'
#' @noRd
link_image <- function(link) {
  inv <- link$linkinv
  if (!is.function(inv)) return(c(-Inf, Inf))
  at <- function(x) {
    v <- tryCatch(suppressWarnings(as.numeric(inv(x))),
                  error = function(e) NaN)
    if (length(v) != 1L) NaN else v
  }
  end <- function(s) {
    v <- at(s * Inf)
    if (!is.nan(v)) return(v)
    a <- at(s * 700)
    b <- at(s * 1400)
    c4 <- at(s * 2800)
    if (!all(is.finite(c(a, b, c4)))) return(s * Inf)
    if (identical(a, b)) return(a)
    # a link whose inverse cannot take an infinite argument but decays
    # to 0 there (softplus, squareplus: (-Inf + Inf) / 2 is NaN): two
    # doublings of the argument that each shrink the value by a third
    # or more go to 0, where a limit other than 0 would hold the value
    if (abs(b) <= abs(a) / 1.5 && abs(c4) <= abs(b) / 1.5) return(0)
    s * Inf
  }
  c(end(-1), end(1))
}

#' @export
print.frmtmb_prior_rows <- function(x, ...) {
  # a table of default priors that does not say which route it
  # describes is the ambiguity `route` exists to remove, so the label
  # travels with the object rather than with the call that made it: a
  # row or column selection or subset() keeps it (`[.frmtmb_prior_rows`),
  # since fewer rows or columns of a fit-route table are still one. The
  # NULL branch prints a table assembled by other means without a
  # label.
  route <- attr(x, "route")
  if (identical(route, "fit")) {
    cat("route = \"fit\": the prior defaults frm() applies\n")
  } else if (identical(route, "sample")) {
    cat("route = \"sample\": the prior defaults frm_sample() applies\n")
  }
  print(as.data.frame(x), ...)
  invisible(x)
}

#' @export
`[.frmtmb_prior_rows` <- function(x, ...) {
  # a selection of rows or columns of a prior table is still that
  # table, so its route goes with it (frmtmb.sample refuses a route =
  # "fit" table however it was cut down); a selection that dropped the
  # `prior` column is no prior table and becomes a plain data frame
  route <- attr(x, "route")
  out <- NextMethod()
  if (is.data.frame(out)) {
    if ("prior" %in% names(out)) {
      attr(out, "route") <- route
      class(out) <- c("frmtmb_prior_rows", "data.frame")
    } else {
      attr(out, "route") <- NULL
      class(out) <- "data.frame"
    }
  }
  out
}

#' @export
as.data.frame.frmtmb_prior_rows <- function(x, row.names = NULL,
                                            optional = FALSE, ...) {
  # the label belongs to the class, so coercion drops both together. A
  # coerced table that kept a stray `route` attribute would not be
  # identical() to the plain data frame a reader would write by hand,
  # which is the one thing coercion is asked for.
  attr(x, "route") <- NULL
  class(x) <- "data.frame"
  as.data.frame(x, row.names = row.names, optional = optional, ...)
}

#' The coef name brms gives a cs() term's row: the term with its `cs`
#' prefix dropped, spelled as brms spells a column name (`cs(x)` is
#' `"x"`).
#'
#' @noRd
cs_term_coef <- function(ct) {
  brms_rename(sub("^cs", "", ct[["label"]]))
}

#' Whether a response's location is several distributional parameters,
#' each with its own prior rows.
#'
#' brms names them (`mub`, `muc` for a categorical response; `mu1`,
#' `mu2` for a mixture) and lists every `b`, `Intercept` and `sd` row
#' under that `dpar`, never under an empty one (dev/mvprior-log/
#' brms-probe.txt, cases cat, mix, catre, mixre). A categorical or
#' multinomial response keeps that naming with ONE non-reference
#' category, as brms does. Every other family with several location
#' dpars (the latent-class, hidden Markov, multivariate normal mixture
#' and accumulator families) follows the same rule, which is frmtmb's for
#' families brms does not have: a prior with no dpar does not say which
#' location it means.
#'
#' @noRd
multi_location <- function(rspec) {
  fam <- rspec$family
  loc <- setdiff(rspec$primary_dpars, rspec$nlpars %||% character(0))
  length(loc) > 1L || !is.null(fam[["mix"]]) ||
    isTRUE(fam[["family"]] %in% c("categorical", multinomial_families))
}

#' Whether brms has this several-location family, so a refusal may say
#' "as in brms" rather than name frmtmb's own rule.
#'
#' @noRd
brms_multi_location <- function(rspec) {
  fam <- rspec$family
  fn <- fam[["family"]] %||% ""
  fn %in% c("categorical", multinomial_families) ||
    (startsWith(fn, "mixture(") && !is.null(fam[["mix"]]) &&
       !identical(fam[["mix"]][["type"]], "categorical"))
}

#' The `dpar` a linear predictor's prior rows carry, brms's label: `""`
#' for the location parameter of a family that has one, and for a
#' nonlinear parameter (which is addressed by `nlpar`); the parameter's
#' own name otherwise. `primary_dpars` alone is not the location,
#' because it also holds the nonlinear parameters REML integrates and
#' every location of a family that has several.
#'
#' @noRd
lp_prior_dpar <- function(rspec, dp) {
  if (dp %in% (rspec$nlpars %||% character(0))) return("")
  if (dp %in% rspec$primary_dpars && !multi_location(rspec)) return("")
  dp
}

#' The linear predictors a random-effect block draws its columns from.
#' A block merges the components that share an `|ID|` key, and those can
#' come from different predictors, so this is a set rather than one
#' value; `bk$dpar` is the first component's and is the fallback for a
#' block whose components predate the key.
#'
#' @noRd
block_linpreds <- function(frame, bk) {
  keys <- vapply(bk[["components"]] %||% list(),
                 function(cp) cp$lp_key %||% "", "")
  lps <- frame[["linpreds"]][keys[nzchar(keys)]]
  Filter(Negate(is.null), lps)
}

#' The nonlinear parameter a block belongs to, or `""`. Blocks that
#' straddle several are left unlabeled rather than assigned to one.
#'
#' @noRd
block_nlpar <- function(spec, frame, bk) {
  lps <- block_linpreds(frame, bk)
  np <- unique(vapply(lps, function(lp) {
    nl <- spec$responses[[lp[["resp"]]]]$nlpars %||% character(0)
    if (lp[["dpar"]] %in% nl) lp[["dpar"]] else ""
  }, ""))
  np <- np[nzchar(np)]
  if (length(np) == 1L) np else ""
}

#' The distributional parameter a block belongs to, or `""` for the
#' location parameter of a family that has one, a nonlinear parameter,
#' and a block that straddles several. brms lists a block of
#' `phi ~ (1 | g)` as class `"sd"` with `dpar = "phi"`, and without the
#' column two blocks on the same factor in different predictors printed
#' as one row.
#'
#' @noRd
block_dpar <- function(spec, frame, bk) {
  dp <- unique(vapply(block_linpreds(frame, bk), function(lp) {
    lp_prior_dpar(spec$responses[[lp[["resp"]]]], lp[["dpar"]])
  }, ""))
  if (length(dp) == 1L) dp else ""
}

#' The response a block belongs to, or `""` when it straddles several.
#'
#' @noRd
block_resp <- function(frame, bk) {
  rs <- unique(vapply(block_linpreds(frame, bk), `[[`, "", "resp"))
  if (length(rs) == 1L) rs else ""
}

#' Whether a class `"cor"` specification addresses this block.
#' `group` has always narrowed here; `resp` narrows the same way. A
#' `dpar` or `nlpar` is refused before this is asked (brms refuses
#' both), and is read here only for a caller that has not refused it.
#' Class `"sd"` is resolved per standard deviation by `sd_spec_reach()`
#' instead.
#'
#' @noRd
block_addressed <- function(spec, frame, bk, s) {
  if (nzchar(s$group) && !identical(bk[["group_name"]], s$group)) return(FALSE)
  want_np <- nzchar(s$nlpar %||% "")
  want_rs <- nzchar(s$resp %||% "")
  want_dp <- nzchar(s$dpar)
  if (!want_np && !want_rs && !want_dp) return(TRUE)
  lps <- block_linpreds(frame, bk)
  if (want_rs && !s$resp %in% vapply(lps, `[[`, "", "resp")) return(FALSE)
  dp <- vapply(lps, `[[`, "", "dpar")
  if (want_np && !identical(block_nlpar(spec, frame, bk), s$nlpar)) {
    return(FALSE)
  }
  if (want_dp && !s$dpar %in% dp) return(FALSE)
  TRUE
}

#' The prefix brms gives each COLUMN of a block: the response (in a
#' multivariate model), the distributional parameter (`""` for the
#' location parameters) and the nonlinear parameter (`""` for none).
#' brms keys its class `"sd"` prior rows by this prefix.
#'
#' One row per column of the block, in column order. A block with no
#' component record takes the block-level labels for every column.
#'
#' @noRd
block_col_prefix <- function(spec, frame, bk) {
  multi <- length(spec$responses) > 1L
  d <- bk[["dim"]] %||% 0L
  out <- data.frame(resp = rep(if (multi) block_resp(frame, bk) else "", d),
                    dpar = rep(block_dpar(spec, frame, bk), d),
                    nlpar = rep(block_nlpar(spec, frame, bk), d),
                    stringsAsFactors = FALSE)
  for (cp in bk[["components"]] %||% list()) {
    lp <- frame[["linpreds"]][[cp[["lp_key"]] %||% ""]]
    if (is.null(lp) || is.null(cp[["offset"]]) || is.null(cp[["dim"]])) next
    rspec <- spec$responses[[lp[["resp"]]]]
    nl <- rspec$nlpars %||% character(0)
    dp <- lp[["dpar"]]
    cols <- cp[["offset"]] + seq_len(cp[["dim"]])
    cols <- cols[cols <= d]
    out$resp[cols] <- if (multi) lp[["resp"]] else ""
    out$dpar[cols] <- lp_prior_dpar(rspec, dp)
    out$nlpar[cols] <- if (dp %in% nl) dp else ""
  }
  out
}

#' The prefix of each standard deviation of a block, one row per entry
#' of `block_sd_idx()`, which `k` numbers. A structure with one standard
#' deviation per column takes the column's prefix; one whose standard
#' deviations are shared across columns takes every prefix its columns
#' have, one row each under the same `k`.
#'
#' @noRd
block_sd_prefix <- function(spec, frame, bk) {
  sd_i <- block_sd_idx(bk)
  cp <- block_col_prefix(spec, frame, bk)
  if (!length(sd_i)) return(cbind(cp[0L, , drop = FALSE], k = integer(0)))
  if (length(sd_i) == nrow(cp)) return(cbind(cp, k = seq_along(sd_i)))
  u <- unique(cp)
  do.call(rbind, lapply(seq_along(sd_i), function(j) cbind(u, k = j)))
}

#' Which standard deviations of a block a class `"sd"` specification
#' reaches, by brms 2.23.0's rule (measured in
#' dev/correct-log/brms-priors.txt and brms-priors2.txt).
#'
#' brms lists class `"sd"` rows per prefix (response, distributional
#' parameter, nonlinear parameter), and a specification applies where
#' its prefix EQUALS the standard deviation's: with no `dpar` it is the
#' location parameter's, not every predictor's; in a multivariate model
#' with no `resp` it is no response's, and brms refuses it. The one
#' exception is a block that spans several prefixes, `(1 | q | g)` in
#' `mu` and `sigma`: brms reads its prior rows per prefix with each
#' field also matching an empty one, so a specification with fewer
#' fields reaches every column there, and the more specific one wins,
#' which the caller's specificity order already arranges.
#'
#' A `coef` narrows the specification to the standard deviation of that
#' one coefficient, as brms's `sd_1[2]` row does, and then the prefix
#' must EQUAL the standard deviation's even in a block that spans
#' several: brms puts `set_prior(class = "sd", group = "g", coef =
#' "Intercept")` on mu's intercept alone in `(1 + x | p | g)` with
#' `sigma ~ (1 | p | g)` (dev/prilabel-log/brms-ref3.txt). A structure
#' whose columns share one standard deviation has none per coefficient
#' (`block_sd_coefs()`); the caller refuses a `coef` that names one of
#' its columns.
#'
#' Returns a list: `reach`, a logical per entry of `block_sd_idx()`, and
#' `exact`, whether the specification's own prefix (and coefficient) is
#' one this block has, which is what brms requires for the row to exist
#' at all.
#'
#' @noRd
sd_spec_reach <- function(spec, frame, bk, s) {
  sp <- block_sd_prefix(spec, frame, bk)
  n <- length(block_sd_idx(bk))
  none <- list(reach = logical(n), exact = FALSE)
  if (!n) return(none)
  # brms's sd and sds are two classes: neither reaches the other's blocks
  is_sm <- identical(bk[["covstruct"]], "smooth")
  if (is_sm != identical(s$class, "sds")) return(none)
  if (nzchar(s$group) && !identical(bk[["group_name"]], s$group)) {
    return(none)
  }
  want <- c(resp = s$resp %||% "", dpar = s$dpar %||% "",
            nlpar = s$nlpar %||% "")
  eq <- sp$resp == want[["resp"]] & sp$dpar == want[["dpar"]] &
    sp$nlpar == want[["nlpar"]]
  if (is_sm) {
    # coef names the term and is matched as written, as brms matches it
    # ("s(z,k=5)" names nothing on s(z, k = 5)); the term's standard
    # deviations go together
    hit <- !nzchar(s$coef %||% "") ||
      identical(s$coef, block_sm_term(bk))
    reach <- rep(hit && any(eq), n)
    return(list(reach = reach, exact = any(reach)))
  }
  if (nzchar(s$coef %||% "")) {
    cf <- block_sd_coefs(frame, bk)
    hit <- prior_coef_match_brms(cf, s$coef)
    reach <- vapply(seq_len(n), function(j) hit[j] && any(eq[sp$k == j]),
                    TRUE)
    return(list(reach = reach, exact = any(reach)))
  }
  spans <- nrow(unique(sp[, c("resp", "dpar", "nlpar")])) > 1L
  fits <- if (spans) {
    (sp$resp == want[["resp"]] | !nzchar(want[["resp"]])) &
      (sp$dpar == want[["dpar"]] | !nzchar(want[["dpar"]])) &
      (sp$nlpar == want[["nlpar"]] | !nzchar(want[["nlpar"]]))
  } else {
    eq
  }
  reach <- vapply(seq_len(n), function(j) any(fits[sp$k == j]), TRUE)
  list(reach = reach, exact = any(eq))
}

#' The smooth term a smooth block belongs to, brms's coef of class
#' `"sds"`: the term as R deparses it, one for all the penalties of a
#' `t2()` and all the levels of a by-smooth.
#'
#' @noRd
block_sm_term <- function(bk) {
  bk[["sm_term"]] %||% bk[["group_name"]]
}

#' What a refused class `"sds"` specification could have named.
#'
#' @noRd
sds_term_hint <- function(spec, frame) {
  bks <- Filter(function(bk) identical(bk[["covstruct"]], "smooth"),
                frame[["re_blocks"]])
  if (!length(bks)) return("This model has no smooth terms")
  trm <- unique(vapply(bks, block_sm_term, ""))
  pre <- unique(do.call(rbind, lapply(bks, function(bk) {
    block_sd_prefix(spec, frame, bk)[, c("resp", "dpar", "nlpar")]
  })))
  lab <- apply(pre, 1L, function(r) {
    f <- c(if (nzchar(r[["resp"]])) paste0("resp = \"", r[["resp"]], "\""),
           if (nzchar(r[["dpar"]])) paste0("dpar = \"", r[["dpar"]], "\""),
           if (nzchar(r[["nlpar"]])) paste0("nlpar = \"", r[["nlpar"]], "\""))
    if (length(f)) paste(f, collapse = ", ") else "no resp, dpar or nlpar"
  })
  paste0("As in brms, coef names a smooth term as default_prior() lists ",
         "it, and class \"sds\" is addressed per response, distributional ",
         "parameter and nonlinear parameter. This model's terms: ",
         paste0("\"", trm, "\"", collapse = ", "), "; its prefixes: ",
         paste0("(", lab, ")", collapse = "; "))
}

#' The structures whose standard deviations no brms coefficient names,
#' beside the fields (`cs_is_field()`: a smooth's, brms's class `"sds"`,
#' a gp() term's, `"sdgp"`, a CAR or SPDE field's): a reduced-rank or
#' fixed block, which have none of their own per column.
#'
#' @noRd
sd_coef_unaddressable <- c("rr", "equalto")

#' brms's coefficient name for each standard deviation of a block, one
#' per entry of `block_sd_idx()`: `Intercept`, `x`, `fb`, `moxo`, as
#' brms's class `"sd"` rows name them (`brms_rename()` of the column
#' name, which is what brms's `get_rnames()` gives before the prefix).
#' `NA` for every entry of a block whose columns share their standard
#' deviations (`homdiag()`, `ar1()`, `homcs()`, ...), where no entry is
#' one coefficient's, and of a block in `sd_coef_unaddressable`.
#'
#' @noRd
block_sd_coefs <- function(frame, bk) {
  n <- length(block_sd_idx(bk))
  d <- bk[["dim"]] %||% 0L
  if (!n || n != d || bk[["covstruct"]] %in% sd_coef_unaddressable ||
        cs_is_field(bk) ||
        length(bk[["cnms"]]) != d) {
    return(rep(NA_character_, n))
  }
  block_col_coefs(bk)
}

#' brms's coefficient name for each COLUMN of a block, in column order:
#' each component's column names, `brms_rename()`d.
#'
#' @noRd
block_col_coefs <- function(bk) {
  d <- bk[["dim"]] %||% 0L
  cf <- bk[["cnms"]] %||% rep(NA_character_, d)
  for (cp in bk[["components"]] %||% list()) {
    if (is.null(cp[["offset"]]) || is.null(cp[["cnms"]])) next
    pos <- cp[["offset"]] + seq_along(cp[["cnms"]])
    ok <- pos <= d
    cf[pos[ok]] <- cp[["cnms"]][ok]
  }
  brms_rename(cf)
}

#' A block as a message names it: a `||` or `gr(cor = FALSE)` term as
#' it was written, `(1 + f || g)`, and any other term by its label and
#' structure, `1 + f | g [us]`. The label alone would read a `||` term
#' as the correlated `1 + f | g`, which is the term it is not.
#'
#' @noRd
block_written_label <- function(bk) {
  if (identical(bk[["covstruct"]], "latres")) return(bk[["term_label"]])
  wt <- unique(unlist(lapply(bk[["components"]] %||% list(), function(cp) {
    cp[["written_text"]]
  })))
  if (length(wt)) return(paste(wt, collapse = " + "))
  paste0(bk[["term_label"]], " [", bk[["covstruct"]], "]")
}

#' What a refused per-coefficient class `"sd"` specification could have
#' named: the coefficients each group's standard deviations carry, as
#' `default_prior()` lists them.
#'
#' @noRd
sd_coef_hint <- function(frame, s) {
  bks <- Filter(function(bk) {
    !nzchar(s$group) || identical(bk[["group_name"]], s$group)
  }, frame[["re_blocks"]])
  grp <- vapply(bks, function(bk) bk[["group_name"]] %||% "", "")
  cf <- lapply(bks, function(bk) {
    v <- block_sd_coefs(frame, bk)
    v[!is.na(v)]
  })
  lab <- vapply(unique(grp), function(g) {
    v <- unique(unlist(cf[grp == g]))
    if (!length(v)) return(NA_character_)
    paste0("group \"", g, "\": ", paste0("\"", v, "\"", collapse = ", "))
  }, "")
  lab <- lab[!is.na(lab)]
  if (!length(lab)) {
    return(paste0("No standard deviation of ",
                  if (nzchar(s$group)) paste0("group \"", s$group, "\"")
                  else "this model",
                  " is one coefficient's. "))
  }
  paste0("Per-coefficient standard deviations: ",
         paste(lab, collapse = "; "), ". ")
}

#' The columns of a block a `coef` names whose standard deviation is
#' shared with other columns, so that a prior on it cannot be one
#' coefficient's. `character(0)` when there is none. A column counts
#' only where the specification's prefix (resp, dpar, nlpar) EQUALS the
#' column's, the rule of `sd_spec_reach()`'s coef branch: a
#' `sigma ~ homdiag(1 + x | g)` block does not stop a coef prior with no
#' dpar from reaching mu's `(1 + x | g)`, as brms puts it there.
#'
#' @noRd
sd_coef_shared <- function(spec, frame, bk, s) {
  if (!nzchar(s$coef %||% "") || !length(block_sd_idx(bk)) ||
        bk[["covstruct"]] %in% c(sd_coef_unaddressable, "smooth")) {
    return(character(0))
  }
  if (nzchar(s$group) && !identical(bk[["group_name"]], s$group)) {
    return(character(0))
  }
  if (!all(is.na(block_sd_coefs(frame, bk)))) return(character(0))
  cf <- block_col_coefs(bk)
  cp <- block_col_prefix(spec, frame, bk)
  if (length(cf) != nrow(cp)) return(character(0))
  eq <- cp$resp == (s$resp %||% "") & cp$dpar == (s$dpar %||% "") &
    cp$nlpar == (s$nlpar %||% "")
  cf[eq & prior_coef_match_brms(cf, s$coef)]
}

#' What a refused class `"sd"` specification could have named: the
#' prefixes this model's standard deviations carry, as `set_prior()`
#' arguments.
#'
#' @noRd
sd_prefix_hint <- function(spec, frame) {
  sp <- unique(do.call(rbind, c(
    list(data.frame(resp = character(0), dpar = character(0),
                    nlpar = character(0))),
    # a gp() term's sd is class "sdgp", a smooth's "sds" and a latent
    # residual's "sderr", which the caller names
    lapply(Filter(function(bk) {
      !bk[["covstruct"]] %in% c("gp", "hsgp", "smooth", "latres")
    }, frame[["re_blocks"]]), function(bk) {
      block_sd_prefix(spec, frame, bk)[, c("resp", "dpar", "nlpar")]
    }))))
  if (!NROW(sp)) return("This model has no random-effect standard deviations")
  lab <- apply(sp, 1L, function(r) {
    f <- c(if (nzchar(r[["resp"]])) paste0("resp = \"", r[["resp"]], "\""),
           if (nzchar(r[["dpar"]])) paste0("dpar = \"", r[["dpar"]], "\""),
           if (nzchar(r[["nlpar"]])) paste0("nlpar = \"", r[["nlpar"]], "\""))
    if (length(f)) paste(f, collapse = ", ") else "no resp, dpar or nlpar"
  })
  paste0("As in brms, class \"sd\" is addressed per response, ",
         "distributional parameter and nonlinear parameter, and a ",
         "specification without one of these names none of the others. ",
         "This model's standard deviations take: ",
         paste0("(", lab, ")", collapse = "; "))
}

#' Where a specification was pointing, for the refusals that report a
#' target no design offers. Written once so both refusals name the same
#' fields in the same order.
#'
#' @noRd
spec_target <- function(s) {
  sp <- spec_spelling(s)
  # a response by its Stan name (Ya for Y_a), as the table lists it, so
  # a table row and a default for one slot read as one target
  rs <- s$resp %||% ""
  if (nzchar(rs)) rs <- brms_stan_name(rs)
  paste0("class=", sp$class,
         if (nzchar(s$coef)) paste0(", coef=", s$coef),
         if (nzchar(s$group)) paste0(", group=", s$group),
         if (nzchar(rs)) paste0(", resp=", rs),
         if (nzchar(sp$dpar)) paste0(", dpar=", sp$dpar),
         if (nzchar(s$nlpar %||% "")) paste0(", nlpar=", s$nlpar))
}

#' The class and dpar a specification is WRITTEN with, which is not
#' always the pair it is stored as.
#'
#' A density on a distributional parameter itself is stored as that
#' parameter's intercept slot plus the `natural` flag, because that is
#' the slot the resolver assigns to. It is written, in frmtmb and in
#' brms alike, as the parameter's own class. Printing it back as
#' `class = "Intercept", dpar = "sigma"` would print a spelling this
#' model refuses, which is the opposite of what
#' `print.frmtmb_priorlist()` promises: that what it prints can be
#' pasted back into `set_prior()`.
#'
#' @noRd
spec_spelling <- function(s) {
  dp <- s$dpar %||% ""
  if (isTRUE(s$natural) && identical(s$class, "Intercept") &&
        nzchar(dp)) {
    return(list(class = dp, dpar = ""))
  }
  list(class = s$class, dpar = dp)
}

#' The nonlinear parameters a model declares, for the refusal that has
#' to say what `nlpar` could have named.
#'
#' @noRd
model_nlpars <- function(spec) {
  unique(unlist(lapply(spec$responses, function(r) {
    r$nlpars %||% character(0)
  }))) %||% character(0)
}

#' Copy the bounds of a prior specification onto an existing entry. This
#' is how a coefficient's bounds-only specification boxes the entry a
#' class-wide distribution created, instead of being lost.
#'
#' @noRd
entry_bounds <- function(entry, s) {
  if (!is.na(s$lb)) entry$lb <- s$lb
  if (!is.na(s$ub)) entry$ub <- s$ub
  entry
}

#' The specifications of a priorlist in the order they are applied: the
#' positions each class holds are kept, and within a class the less
#' specific specifications move before the more specific ones.
#'
#' brms applies a coefficient's prior over its class's and a group's
#' over the class-wide one whatever the order written, and so does this.
#' Before, the later specification won, so `coef = "x"` written before a
#' class `"b"` prior was silently overridden by it. Keeping each class
#' in its own positions leaves the order between classes alone, which
#' is the only precedence classes have; a stable
#' sort keeps equally specific specifications in written order, which
#' is the order frmtmb.sample stacks its defaults in.
#'
#' @noRd
prior_specificity_order <- function(pl) {
  specs <- unclass(pl)
  if (length(specs) < 2L) return(specs)
  nz <- function(s, f) as.integer(nzchar(s[[f]] %||% ""))
  cls <- vapply(specs, function(s) spec_spelling(s)$class, "")
  rank <- vapply(specs, function(s) {
    100L * nz(s, "coef") + 10L * nz(s, "group") + nz(s, "resp") +
      nz(s, "dpar") + nz(s, "nlpar")
  }, 0L)
  out <- specs
  for (k in unique(cls)) {
    at <- which(cls == k)
    out[at] <- specs[at[order(rank[at])]]
  }
  out
}

#' The slot one specification addresses, brms's key: class as written,
#' coef, group, resp, dpar and nlpar.
#'
#' @noRd
prior_slot_label <- function(s) {
  sp <- spec_spelling(s)
  df <- data.frame(prior = "", class = sp$class,
                   coef = par_name_bare(s$coef %||% ""),
                   group = s$group %||% "", resp = s$resp %||% "",
                   dpar = sp$dpar, nlpar = s$nlpar %||% "",
                   lb = NA_character_, ub = NA_character_,
                   stringsAsFactors = FALSE)
  sub(" ~ .*$", "", prior_row_lines(df))
}

#' The slot one specification addresses as a comparable key: class as
#' written, coef in brms's spelling (`prior_coef_brms()`: `(Intercept)`
#' is `Intercept`, the design column `I(x^2)` is `IxE2`, a smooth's
#' `s(x).fx1` is `sx_1`, each pair naming one slot), group, resp, dpar
#' and nlpar, each kept apart.
#'
#' @noRd
prior_spec_slot <- function(s) {
  sp <- spec_spelling(s)
  # a response named by frmtmb (Y_a) or by its Stan name (Ya) is one
  # slot; as two, both were accepted and one was dropped in silence
  rs <- s$resp %||% ""
  if (nzchar(rs)) rs <- brms_stan_name(rs)
  paste(sp$class, prior_coef_brms(s$coef %||% ""), s$group %||% "",
        rs, sp$dpar, s$nlpar %||% "", sep = "\r")
}

#' Drop the specifications of a stored prior that the updated model
#' cannot take, as brms's `update()` drops them.
#'
#' brms's `update.brmsfit()` passes the stored prior back to `brm()`
#' marked `allow_invalid_prior`, and a specification that matches no
#' parameter of the new model is then dropped with no message: on
#' `brms_overview`'s fit2, which removes the last correlation, brms
#' recompiles without its class-wide `lkj(2)` and samples. frmtmb's
#' `update()` refused the same call, because frm() refuses such a
#' prior when it is written directly, as brms does. `update()` sets the
#' same mark on the prior it carries over, and this drops what does not
#' resolve on the new model. It says what it dropped, where brms is
#' silent: a refusal is replaced by a drop, and the drop must not be
#' less diagnostic than the refusal was, so the user still reads which
#' of their specifications is gone.
#'
#' A specification is kept exactly when it resolves alone on the new
#' model, which is the test `resp_missing_refusal()` uses. The
#' specifications the user passes to `update()` itself are marked
#' `update_strict` (`update_merge_prior()`), are never dropped, and are
#' checked as frm() checks any prior.
#'
#' @noRd
prior_drop_unmatched <- function(prior, spec, frame) {
  if (!isTRUE(attr(prior, "allow_invalid_prior"))) return(prior)
  attr(prior, "allow_invalid_prior") <- NULL
  strict <- attr(prior, "update_strict")
  attr(prior, "update_strict") <- NULL
  # drop1() refits through the same door, and the message names it
  who <- attr(prior, "drop_who") %||% "update()"
  attr(prior, "drop_who") <- NULL
  if (!inherits(prior, "frmtmb_priorlist")) return(prior)
  design <- list(spec = spec, frame = frame)
  specs <- unclass(prior)
  ok <- vapply(specs, function(s) {
    one <- structure(list(s), class = "frmtmb_priorlist")
    !inherits(tryCatch(resolve_priorlist(design, one),
                       error = keep_missing(identity)),
              "error")
  }, NA)
  if (length(strict) == length(ok)) ok[strict] <- TRUE
  if (all(ok)) return(prior)
  lab <- vapply(specs[!ok], function(s) {
    what <- s[["prior"]] %||% prior_dist_string(s[["dist"]])
    # a specification with bounds and no density has an empty prior
    if (!length(what) || !nzchar(what)) what <- "bounds"
    paste0(what, " on ", prior_slot_label(s))
  }, "")
  one <- sum(!ok) == 1L
  frm_message(who, " drops ",
              if (one) "the prior specification" else
                paste(sum(!ok), "prior specifications"),
              " of the original fit that ", if (one) "matches" else "match",
              " no parameter of the ",
              if (identical(who, "update()")) {
                "updated model, as brms drops "
              } else {
                "refitted model, as update() drops "
              },
              if (one) "it" else "them", ": ", paste(lab, collapse = "; "))
  if (!any(ok)) return(NULL)
  structure(specs[ok], class = class(prior))
}

#' Refuse two specifications for the same slot
#'
#' brms refuses them, whether the two are identical, carry different
#' densities, or are a density and a bounds-only specification. Earlier
#' releases applied the later one, and a later bounds-only specification
#' tightened an earlier density. Called where a user passes a prior:
#' [frm()], [validate_prior()], [frm_simulate()], [par_template()] and
#' `frmtmb.sample::frm_sample()`. Not inside the resolver, because
#' frmtmb.sample stacks its own specifications there.
#'
#' @param prior A `frmtmb_priorlist`; anything else is returned
#'   unchecked.
#' @return `prior`, invisibly.
#' @noRd
check_prior_slots <- function(prior) {
  if (!inherits(prior, "frmtmb_priorlist")) return(invisible(prior))
  specs <- unclass(prior)
  # the fields themselves, not the name brms prints: b with dpar = "sigma"
  # and b with coef = "sigma" both print b_sigma and are two slots
  keys <- vapply(specs, prior_spec_slot, "")
  dup_at <- which(duplicated(keys))
  if (length(dup_at)) {
    first <- dup_at[!duplicated(keys[dup_at])]
    labels <- vapply(specs[first], prior_slot_label, "")
    counts <- vapply(keys[first], function(k) sum(keys == k), 0L)
    frm_stop("Duplicated prior specifications are not allowed: ",
             paste0("'", labels, "' is given ", counts, " times",
                    collapse = "; "),
             ". Write one specification per slot, with its density and ",
             "both bounds in the same call, e.g. ",
             "set_prior(\"normal(0, 1)\", class = \"b\", lb = 0)",
             call. = FALSE)
  }
  prior_bound_warning(specs)
  invisible(prior)
}

#' The covariance components class `"thetacov"` addresses, in the order
#' it searches them for a `coef` name.
#'
#' @noRd
theta_components <- c("theta", "thetaac", "thetar")

#' The classes whose prior rows brms keys by response in a multivariate
#' model, so that a specification without `resp` names no row there.
#' Class `"sd"` is keyed the same way and is resolved per standard
#' deviation by `sd_spec_reach()`. Classes `"cor"` and `"rescor"` carry
#' no prefix in brms, and `"thetacov"` is frmtmb's own. A mixture's
#' weights, class `"theta"`, are one simplex per response (brms 2.23.0
#' refuses the row without `resp`, dev/priors2-brms.R, M22).
#'
#' @noRd
resp_keyed_prior_classes <- c("b", "Intercept", "ar", "ma", "cosy",
                              "cortime", "delta",
                              "theta")

#' Why a specification with no `resp` cannot apply to this model, or
#' `NULL`.
#'
#' brms 2.23.0 refuses a class `"b"`, `"Intercept"`, distributional
#' parameter or residual-correlation prior with no `resp` in a
#' multivariate model: its rows there are keyed by response, and an
#' empty `resp` matches none of them (measured in
#' dev/mvprior-log/brms-probe.txt). frmtmb applied such a specification
#' to every response that had the slot, which gave a different model
#' from the same call.
#'
#' @noRd
resp_missing_refusal <- function(spec, frame, s) {
  if (length(spec$responses) < 2L || nzchar(s$resp %||% "")) return(NULL)
  if (!s$class %in% resp_keyed_prior_classes) return(NULL)
  # the nu a Student-t rescor model shares across its responses is one
  # parameter with no response in it, and brms's row for it has none;
  # it is the one dpar such a model addresses without resp
  if (!is.null(spec[["rescor_nu"]]) && identical(s$dpar %||% "", "nu")) {
    return(NULL)
  }
  sp <- spec_spelling(s)
  # the responses the same specification resolves on once it names
  # them, found by resolving it: reading them off the default_prior()
  # table offered calls the resolver then refused, and missed ones it
  # accepts (a dpar the table did not list, class Intercept with nlpar)
  design <- list(spec = spec, frame = frame)
  resolves <- function(s1) {
    one <- structure(list(s1), class = "frmtmb_priorlist")
    !inherits(tryCatch(resolve_priorlist(design, one),
                       error = keep_missing(identity)),
              "error")
  }
  # (resp, dpar) pairs. A response whose location is several dpars
  # takes a location prior only with its dpar, so those are offered as
  # well, one per location
  cand <- list()
  for (r in names(spec$responses)) {
    s1 <- s
    s1$resp <- r
    if (resolves(s1)) {
      cand[[length(cand) + 1L]] <- c(r, sp$dpar)
      next
    }
    rspec <- spec$responses[[r]]
    if (nzchar(sp$dpar) || nzchar(s$nlpar %||% "") ||
          !s$class %in% c("b", "Intercept") || !multi_location(rspec)) {
      next
    }
    locs <- setdiff(rspec$primary_dpars, rspec$nlpars %||% character(0))
    for (dp in locs) {
      s2 <- s1
      s2$dpar <- dp
      if (resolves(s2)) cand[[length(cand) + 1L]] <- c(r, dp)
    }
  }
  arg <- function(rd) {
    r <- rd[[1L]]
    dp <- rd[[2L]]
    paste0("set_prior(",
           if (is.null(s$dist)) "\"\"" else
             encodeString(s$prior %||% "", quote = "\""),
           ", class = \"", sp$class, "\"",
           if (nzchar(s$coef %||% "")) paste0(", coef = \"", s$coef, "\""),
           if (nzchar(dp)) paste0(", dpar = \"", dp, "\""),
           if (nzchar(s$nlpar %||% "")) paste0(", nlpar = \"", s$nlpar,
                                               "\""),
           ", resp = \"", r, "\"",
           if (!is.na(s$lb)) paste0(", lb = ", format(s$lb)),
           if (!is.na(s$ub)) paste0(", ub = ", format(s$ub)), ")")
  }
  rs <- cand
  paste0("A prior with no resp names no parameter of a multivariate ",
         "model (", spec_target(s), "). As in brms, class \"", sp$class,
         "\" is addressed per response here, and a specification ",
         "without resp reaches none of them. ",
         if (length(rs)) {
           paste0("Write one specification per slot this model has: ",
                  paste(vapply(rs, arg, ""), collapse = " + "))
         } else {
           paste0("No response of this model has this slot; ",
                  "default_prior() lists the ones it has")
         })
}

#' Which component and positions a class `"thetacov"` specification names.
#' An empty `coef` means the whole `theta` component, which the caller
#' narrows to the positions no class reaches (`cov_class_coefs()`); a
#' `coef` is matched against the internal names of all three covariance
#' components, so `"thetaac_1"` reaches a residual-term parameter that
#' carries no natural-scale class of its own. A position that a class
#' reaches is refused by the caller.
#'
#' @noRd
theta_coef_target <- function(frame, coef) {
  nms_of <- function(cmp) {
    v <- frame[["par_template"]][[cmp]] %||% numeric(0)
    if (!length(v)) character(0) else par_template_names(v, cmp)
  }
  if (!nzchar(coef %||% "")) {
    n <- length(nms_of("theta"))
    if (!n) {
      frm_stop("class = \"thetacov\" names no parameter: this model has no ",
               "random-effect covariance parameters. A residual-",
               "correlation parameter is addressed by its class (\"ar\", ",
               "\"ma\", \"cosy\", \"cortime\"), as in brms, and one with ",
               "no class by its internal name in coef, as ",
               "get_prior() lists it", call. = FALSE)
    }
    return(list(comp = "theta", idx = seq_len(n)))
  }
  for (cmp in theta_components) {
    k <- match(coef, nms_of(cmp))
    if (!is.na(k)) return(list(comp = cmp, idx = k))
  }
  # the bare position keeps the older `coef = "2"` spelling working
  if (grepl("^[0-9]+$", coef)) {
    k <- as.integer(coef)
    if (k >= 1L && k <= length(nms_of("theta"))) {
      return(list(comp = "theta", idx = k))
    }
  }
  have <- unlist(lapply(theta_components, nms_of), use.names = FALSE)
  frm_stop("class = \"thetacov\" coef = ", encodeString(coef, quote = "\""),
           " names no covariance parameter of this model. It has ",
           if (length(have)) paste(have, collapse = ", ") else "none",
           call. = FALSE)
}

#' The random-effect and residual-correlation parameters that a brms
#' class reaches, one row per internal position: `comp` (`"theta"` or
#' `"thetar"`), `idx`, the internal name, and the slot that owns it
#' (`class`, `group`, `coef`, `resp`, `dpar`, `nlpar`), as
#' [default_prior()] lists that slot. A standard deviation is class
#' `"sd"` (a gp() term's `"sdgp"` and `"lscale"`), a correlation that an
#' LKJ density fits is class `"cor"`, and a residual correlation is
#' `"rescor"`. Every other position of `theta` (a `toep()` correlation,
#' a registered structure's own parameter such as a `car()` dependence)
#' has no class, and class `"thetacov"` is its one spelling.
#'
#' One parameter, one slot: class `"thetacov"` on a position listed here
#' was a second spelling of it, and whichever of the two was written
#' later silently replaced the other.
#'
#' @noRd
cov_class_coefs <- function(spec, frame) {
  multi <- length(spec$responses) > 1L
  th_nm <- function(cmp) {
    v <- frame[["par_template"]][[cmp]] %||% numeric(0)
    if (!length(v)) character(0) else par_template_names(v, cmp)
  }
  nm_th <- th_nm("theta")
  acc <- new.env(parent = emptyenv())
  acc$rows <- list()
  add <- function(cmp, i, name, cls, group = "", coef = "", pre = NULL) {
    acc$rows[[length(acc$rows) + 1L]] <- data.frame(
      comp = cmp, idx = i, name = name, class = cls, group = group,
      coef = if (is.na(coef)) "" else coef,
      resp = pre[["resp"]] %||% "", dpar = pre[["dpar"]] %||% "",
      nlpar = pre[["nlpar"]] %||% "", stringsAsFactors = FALSE)
  }
  for (bk in frame[["re_blocks"]]) {
    ti <- bk[["theta_idx"]]
    if (!length(ti)) next
    if (identical(bk[["covstruct"]], "latres")) {
      # its coefficients are `autocor_class_coefs()`'s, under brms's classes
      add("theta", ti[1L], nm_th[ti[1L]], "sderr",
          pre = list(resp = if (multi) bk[["aux"]][["ac"]][["resp"]] else ""))
      next
    }
    if (bk[["covstruct"]] %in% c("gp", "hsgp")) {
      # the positions resolve_gp_class() reaches: the sd first, then one
      # length scale per sub-GP
      meta <- bk[["gp_brms"]]
      if (is.null(meta)) next
      sp <- block_sd_prefix(spec, frame, bk)
      add("theta", ti[1L], nm_th[ti[1L]], "sdgp", coef = meta$sfx1[1L],
          pre = sp[1L, , drop = FALSE])
      for (k in seq_along(meta$sfx2)) {
        add("theta", ti[1L + k], nm_th[ti[1L + k]], "lscale",
            coef = meta$sfx2[k], pre = sp[1L, , drop = FALSE])
      }
      next
    }
    sd_i <- block_sd_idx(bk)
    sp <- block_sd_prefix(spec, frame, bk)
    cf <- block_sd_coefs(frame, bk)
    is_sm <- identical(bk[["covstruct"]], "smooth")
    for (j in seq_along(sd_i)) {
      i <- ti[sd_i[j]]
      add("theta", i, nm_th[i], if (is_sm) "sds" else "sd",
          group = if (is_sm) "" else bk[["group_name"]],
          coef = if (is_sm) block_sm_term(bk) else cf[j],
          pre = sp[sp$k == j, , drop = FALSE][1L, ])
    }
    if (identical(block_cor_prior(bk), "lkj")) {
      pre <- list(resp = if (multi) block_resp(frame, bk) else "",
                  dpar = block_dpar(spec, frame, bk),
                  nlpar = block_nlpar(spec, frame, bk))
      for (k in block_cor_spec(bk)$idx) {
        add("theta", ti[k], nm_th[ti[k]], "cor", group = bk[["group_name"]],
            pre = pre)
      }
    }
  }
  nm_r <- th_nm("thetar")
  for (k in seq_along(nm_r)) add("thetar", k, nm_r[k], "rescor")
  out <- do.call(rbind, acc$rows)
  if (is.null(out)) {
    out <- data.frame(comp = character(0), idx = integer(0),
                      name = character(0), class = character(0),
                      group = character(0), coef = character(0),
                      resp = character(0), dpar = character(0),
                      nlpar = character(0), stringsAsFactors = FALSE)
  }
  out
}

#' The refusal of a class `"thetacov"` specification on a parameter that
#' `cov_class_coefs()` gives a class: it names that class with the
#' fields of its row, and says what the class's scale is, because the
#' internal parameter is not on it.
#'
#' @noRd
cov_class_refusal <- function(row) {
  f <- c(group = row$group, coef = row$coef, resp = row$resp,
         dpar = row$dpar, nlpar = row$nlpar)
  # brms keys a correlation prior by group alone and refuses the rest
  if (identical(row$class, "cor")) f <- f["group"]
  f <- f[nzchar(f)]
  call <- paste0("set_prior(..., class = \"", row$class, "\"",
                 if (length(f)) {
                   paste0(", ", names(f), " = \"", f, "\"", collapse = "")
                 }, ")")
  what <- switch(row$class,
    sd = "a standard deviation",
    sds = "a smooth's standard deviation",
    sdgp = "a gp() standard deviation",
    lscale = "a gp() length scale",
    cor = "a random-effect correlation",
    rescor = "a residual correlation")
  noun <- switch(row$class, sd = , sds = , sdgp = "standard deviation",
                 lscale = "length scale", "")
  scale <- switch(row$class,
    cor = paste0(" A correlation takes lkj() on the block's whole ",
                 "correlation matrix and no lb/ub, as in brms, which has ",
                 "no prior on one correlation alone.",
                 if (nzchar(row$resp)) {
                   paste0(" Its cor row takes no resp, as in brms: it ",
                          "reaches the blocks of that group in every ",
                          "response.")
                 }),
    rescor = paste0(" It takes lkj() on the whole residual correlation ",
                    "matrix and no lb/ub, as in brms."),
    paste0(" Its density and lb/ub are on the ", noun, " itself, not on ",
           "the log that frmtmb holds."))
  paste0("class = \"thetacov\", coef = \"", row$name, "\" is the internal ",
         "parameter of ", what, ", which has a class of its own, as in ",
         "brms. Write the prior as ", call, "; one parameter takes one ",
         "prior.", scale)
}

#' Resolve a priorlist against a fit: per-parameter prior entries (the
#' more specific specification of a class applies whatever the order,
#' and between classes the later one) plus named bound vectors. Same-slot
#' duplicates are refused where users pass priors, not here, because
#' frmtmb.sample stacks its own defaults under a fit's prior and a
#' call's prior before resolving them. An
#' entry holds `comp`, a scalar `idx`, `dist`, `scale` ("internal" or
#' "sd"), and `lb`/`ub` on the entry's own scale. `frm_simulate()`
#' rejects draws outside those bounds; `frm_sample()` uses the named
#' bound vectors instead.
#'
#' @noRd
resolve_priorlist <- function(fit, pl) {
  frame <- fit$frame
  # written by the class resolvers below as well as by the main loop
  st <- new.env(parent = emptyenv())
  st$assigned <- list()   # key "comp.idx" -> entry
  st$lower <- c()
  st$upper <- c()
  # a class "cor" entry covers SEVERAL theta positions at once, so the
  # key names them all; a one-position entry keys exactly as before
  nm_of <- function(comp, idx) paste0(comp, ".", paste(idx, collapse = ","))

  # Assigning over a position that a joint (class "cor") entry already
  # covers has to RETIRE that entry, and so does a joint entry covering
  # positions that per-parameter entries claimed. Otherwise both
  # densities would be added. With that, "later wins" reads the same
  # across the two spellings, which are different classes and so keep
  # their written order.
  claim <- function(comp, idx) {
    drop <- vapply(st$assigned, function(e) {
      identical(e$comp, comp) && length(intersect(e$idx, idx)) > 0L
    }, TRUE)
    st$assigned <- st$assigned[!drop]
  }

  nlpars <- model_nlpars(fit$spec)

  target_coefs <- function(s) {
    # (comp, idx, name) triplets for classes b / Intercept
    out <- list()
    want_np <- nzchar(s$nlpar %||% "")
    if (want_np && !s$nlpar %in% nlpars) {
      frm_stop("nlpar = \"", s$nlpar, "\" names no nonlinear parameter of ",
               "this model. It has ",
               if (length(nlpars)) paste(nlpars, collapse = ", ") else
                 "none (write nl = TRUE in bf() to declare them)",
               ". A distributional parameter is addressed with dpar =",
               call. = FALSE)
    }
    nl_loc <- character(0)
    multi_loc <- character(0)
    loc_brms <- TRUE
    for (lp in frame[["linpreds"]]) {
      if (!is.null(lp[["constant"]]) || !is.null(lp[["nl_body"]]) ||
            !is.null(lp[["equate"]])) next
      rspec <- fit$spec$responses[[lp[["resp"]]]]
      if (nzchar(s$resp %||% "") && !identical(lp[["resp"]], s$resp)) next
      # primary_dpars carries the nonlinear parameters a nonlinear
      # location is built from, because REML integrates them. For a
      # prior they are not the location: brms keys their rows by nlpar
      # and refuses a specification without it (brms-probe.txt, case nl)
      is_nlpar <- lp[["dpar"]] %in% (rspec$nlpars %||% character(0))
      is_prim <- lp[["dpar"]] %in% rspec$primary_dpars
      # a location that is one of several is addressed by its dpar, as
      # brms lists it; without one the specification used to reach all
      is_loc <- is_prim && !is_nlpar &&
        !nzchar(lp_prior_dpar(rspec, lp[["dpar"]]))
      if (want_np) {
        if (!identical(lp[["dpar"]], s$nlpar)) next
      } else if (nzchar(s$dpar)) {
        if (!identical(lp[["dpar"]], s$dpar)) next
      } else if (!is_loc) {
        if (is_nlpar && is_prim) {
          nl_loc <- c(nl_loc, lp[["dpar"]])
        } else if (is_prim) {
          multi_loc <- c(multi_loc, lp[["dpar"]])
          loc_brms <- loc_brms && brms_multi_location(rspec)
        }
        next
      }
      cn <- colnames(lp[["X"]])
      # `0 + Intercept` or center = FALSE: the intercept is a class "b"
      # coefficient like any other, and class "Intercept" has no slot here
      icpt_b <- isFALSE(lp[["center"]])
      pick <- if (s$class == "Intercept") {
        if (!icpt_b) which(cn == "(Intercept)") else integer(0)
      } else if (nzchar(s$coef)) {
        # brms writes an intercept as "Intercept" and a smooth's
        # unpenalized column as sx_1; the design matrix spells them
        # "(Intercept)" and s(x).fx1, and both name the same column
        which(prior_coef_match(cn, s$coef))
      } else if (want_np) {
        # a nonlinear parameter's sub-formula is NOT centered, so its
        # intercept sits in the same coefficient vector as its slopes
        # and class "b" covers it. This is the whole reason brms's
        # prior(normal(5000, 1000), nlpar = "ult") lands on an
        # intercept-only nonlinear parameter
        seq_along(cn)
      } else {
        which(cn != "(Intercept)" | icpt_b)
      }
      if (identical(s$class, "b") && !want_np && !icpt_b &&
            "(Intercept)" %in% cn[pick]) {
        # a centered intercept is brms's class "Intercept", the intercept
        # at the predictor means; brms has no b_Intercept row there.
        # Through 0.76.0 this put a second density on the same internal
        # parameter, without the centering, and the later one applied
        frm_stop("class = \"b\", coef = \"", s$coef, "\" (",
                 spec_target(s), ") names an intercept that this model ",
                 "centers, and a centered intercept has one prior slot, ",
                 "class = \"Intercept\"",
                 if (nzchar(s$dpar)) paste0(", dpar = \"", s$dpar, "\""),
                 ", as in brms, which has no b_Intercept row here. A ",
                 "class \"b\" intercept needs 0 + Intercept in the formula ",
                 "or center = FALSE in bf()", call. = FALSE)
      }
      # `name` is what a BOUND is keyed by, and resolve_bounds() matches
      # against outer_par_names(): the template spelling, which carries
      # the dpar/nlpar/resp prefix ("guess_(Intercept)"). The design
      # matrix column alone ("(Intercept)") names no outer parameter and
      # collides across sub-formulas, so read the name off the template
      # position rather than off the column
      pnm <- par_template_names(frame[["par_template"]][[lp[["par"]]]],
        lp[["par"]])
      # `link` answers where a `natural` density belongs, and `center`
      # is brms's centering offset for THIS sub-formula's intercept; both
      # are properties of the linear predictor rather than of the
      # specification, so they are read here and carried on the target
      ctr <- if (length(pick) && s$class == "Intercept" && !want_np) {
        lp_center_offset(frame, lp)
      }
      for (k in pick) {
        out[[length(out) + 1L]] <- list(comp = lp[["par"]],
                                        idx = lp[["idx"]][k],
                                        name = pnm[lp[["idx"]][k]],
                                        link = lp[["link"]],
                                        center = ctr)
      }
      # a cs() term's threshold-specific coefficients are class "b" in
      # brms, under the term's own coef name: class "b" puts the density
      # on every one of them (to_vector(bcs)), coef = "x" on the row of x
      # (bcs[1]) (dev/mvprior-log/cs-brms.txt). They live in their own
      # component, outside the design matrix, which is why class "b"
      # used to miss them: nothing on ord ~ cs(x), the ordinary slopes
      # only on ord ~ z + cs(x)
      if (identical(s$class, "b") && !want_np) {
        for (ct in lp[["cs"]] %||% list()) {
          lab <- cs_term_coef(ct)
          if (nzchar(s$coef) &&
                !prior_coef_match_brms(lab, s$coef) &&
                !identical(par_name_bare(lab), par_name_bare(s$coef))) {
            next
          }
          v <- frame[["par_template"]][[ct[["par"]]]]
          cnm <- par_template_names(v, ct[["par"]])
          for (k in seq_along(v)) {
            out[[length(out) + 1L]] <- list(comp = ct[["par"]], idx = k,
                                            name = cnm[k], link = NULL,
                                            center = NULL)
          }
        }
      }
    }
    if (!length(out) && length(nl_loc)) {
      # before, class "b" here matched nothing and was silently dropped,
      # and class "Intercept" or a coef reached every nonlinear
      # parameter at once
      frm_stop("Prior target not found (", spec_target(s), "): this ",
               "model's location is nonlinear, and as in brms its ",
               "coefficients are class = \"b\" with nlpar = one of ",
               paste(unique(nl_loc), collapse = ", "), ", the intercept ",
               "among them. A class \"Intercept\" or coef = \"Intercept\" ",
               "prior names one nonlinear parameter's intercept with nlpar = ",
               "as well; without it, it reaches none",
               call. = FALSE)
    }
    if (!length(out) && length(multi_loc)) {
      locs <- unique(multi_loc)
      one <- length(locs) == 1L
      frm_stop("Prior target not found (", spec_target(s), "): this ",
               "model's location is ",
               if (one) {
                 paste0("the distributional parameter ", locs,
                        ", and a class \"", s$class, "\" prior names it ",
                        "with dpar = \"", locs, "\"")
               } else {
                 paste0("several distributional parameters, ",
                        paste(locs, collapse = ", "), ", and a class \"",
                        s$class, "\" prior names one of them with dpar =, ",
                        "one specification per parameter")
               },
               if (loc_brms) ", as in brms" else
                 paste0(". That is frmtmb's rule for a family whose ",
                        "location is several distributional parameters"),
               call. = FALSE)
    }
    if (!length(out) && identical(s$class, "b") && !nzchar(s$coef) &&
          !want_np) {
      # before, this matched nothing and was dropped without a word,
      # while prior_summary() still listed it (user decision, 2026-09-24)
      frm_stop("Prior target not found (", spec_target(s), "): the ",
               if (nzchar(s$dpar)) paste0(s$dpar, " predictor") else
                 "location predictor",
               if (nzchar(s$resp %||% "")) paste0(" of response ", s$resp),
               " has no population-level slope, so a class \"b\" prior ",
               "reaches no parameter. brms refuses it too. A prior on the ",
               "intercept is class = \"Intercept\"", call. = FALSE)
    }
    if (!length(out) &&
          (nzchar(s$coef) || s$class == "Intercept" || want_np ||
             nzchar(s$resp %||% ""))) {
      # an ordinal model has no intercept column at all: the thresholds
      # replace it, and a bare class = "Intercept" reaches them. Saying
      # so here is the difference between "this model has no such slot"
      # and "you narrowed the row past the slot it has"
      hint <- if (s$class == "Intercept" &&
                    has_ordinal_thresholds(fit, s$resp)) {
        paste0(". On an ordinal family the thresholds ARE the ",
               "intercept, and a bare class = \"Intercept\" with no ",
               "coef, dpar or nlpar addresses the whole threshold ",
               "vector, as in brms")
      } else if (s$class == "Intercept" && any(vapply(
        frame[["linpreds"]], function(lp) isFALSE(lp[["center"]]), NA))) {
        paste0(". An intercept written 0 + Intercept, or under ",
               "center = FALSE, is an ordinary coefficient, as in brms: ",
               "address it with class = \"b\", coef = \"Intercept\"")
      } else {
        ""
      }
      frm_stop("Prior target not found (", s$written %||% spec_target(s),
               ")", hint, call. = FALSE)
    }
    out
  }

  # One residual-autocorrelation class over every block that carries it.
  # `resp` narrows to one response, as it does everywhere else; the
  # refusal names what the model actually has, so a class aimed at the
  # wrong structure says so rather than silently matching nothing.
  # brms's classes "sdgp" and "lscale" on a gp() term's theta: the sd
  # and the length scales on brms's natural scales, a sub-GP picked by
  # brms's coef ("gpxfa"). The length scale brms priors is on its scaled
  # inputs, exp(theta) / div, so the density sits at theta - log(div)
  # (`shift`) with the same log-Jacobian class "sd" takes. resp, dpar
  # and nlpar select by class "sd"'s rule (sd_spec_reach()).
  resolve_gp_class <- function(s) {
    hit <- FALSE
    # the prefix only: a gp() coef names a sub-GP, read below, not a
    # column's standard deviation
    s_pre <- s
    s_pre$coef <- ""
    for (bk in frame[["re_blocks"]]) {
      if (!bk[["covstruct"]] %in% c("gp", "hsgp")) next
      meta <- bk[["gp_brms"]]
      if (is.null(meta)) next
      if (!any(sd_spec_reach(fit$spec, frame, bk, s_pre)$reach)) next
      if (identical(s$class, "sdgp")) {
        pick <- 1L
        cf <- meta$sfx1
      } else {
        pick <- 1L + seq_along(meta$sfx2)
        cf <- meta$sfx2
      }
      keep <- !nzchar(s$coef) | cf == s$coef
      shift <- if (identical(s$class, "lscale")) {
        -log(bk[["gp_lscale_div"]] %||% 1)
      } else 0
      for (k in pick[keep]) {
        hit <- TRUE
        i <- bk[["theta_idx"]][k]
        key <- nm_of("theta", i)
        if (!is.null(s$dist)) {
          claim("theta", i)
          st$assigned[[key]] <- list(comp = "theta", idx = i, dist = s$dist,
                                   scale = "sd", shift = shift,
                                   lb = s$lb, ub = s$ub)
        } else if (!is.null(st$assigned[[key]])) {
          st$assigned[[key]] <- entry_bounds(st$assigned[[key]], s)
        }
        nm_theta <- paste0("theta_", i)
        if (!is.na(s$lb)) {
          st$lower[nm_theta] <- if (s$lb > 0) log(s$lb) - shift else -Inf
        }
        if (!is.na(s$ub)) st$upper[nm_theta] <- log(s$ub) - shift
      }
    }
    if (!hit) {
      have <- unlist(lapply(frame[["re_blocks"]], function(bk) {
        m <- bk[["gp_brms"]]
        if (is.null(m)) NULL else if (identical(s$class, "sdgp")) m$sfx1 else
          m$sfx2
      }))
      frm_stop("No gp() ", if (identical(s$class, "sdgp")) {
        "standard deviations"
      } else "length scales", " match ", spec_target(s), ". ",
      if (length(have)) {
        paste0("This model's are coef = ",
               paste0("\"", unique(have), "\"", collapse = ", "))
      } else "This model has no gp() term", call. = FALSE)
    }
    invisible(NULL)
  }

  # brms's class "sderr": the log sd in a latent residual block's theta,
  # with the log-Jacobian class "sd" takes
  resolve_sderr <- function(s) {
    lrs <- frame_latres(frame)
    hit <- FALSE
    for (rs in names(lrs)) {
      if (nzchar(s$resp %||% "") && !identical(rs, s$resp)) next
      hit <- TRUE
      i <- lrs[[rs]][["theta_idx"]][1L]
      key <- nm_of("theta", i)
      if (!is.null(s$dist)) {
        claim("theta", i)
        st$assigned[[key]] <- list(comp = "theta", idx = i, dist = s$dist,
                                 scale = "sd", lb = s$lb, ub = s$ub)
      } else if (!is.null(st$assigned[[key]])) {
        st$assigned[[key]] <- entry_bounds(st$assigned[[key]], s)
      }
      nm_theta <- paste0("theta_", i)
      if (!is.na(s$lb)) st$lower[nm_theta] <- if (s$lb > 0) log(s$lb) else -Inf
      if (!is.na(s$ub)) st$upper[nm_theta] <- log(s$ub)
    }
    if (!hit) {
      frm_stop("No latent residual matches ", spec_target(s), ". brms's ",
               "class \"sderr\" is the SD of the latent residuals of an ",
               "autocorrelation term on a family with no residual y - mu",
               call. = FALSE)
    }
    invisible(NULL)
  }

  resolve_ac_class <- function(s) {
    acs <- frame_ac_terms(frame)
    hit <- FALSE
    for (rs in names(acs)) {
      ac <- acs[[rs]]
      if (nzchar(s$resp %||% "") && !identical(rs, s$resp)) next
      within <- autocor_class_idx(ac, s$class)
      if (is.null(within) || !length(within)) next
      hit <- TRUE
      idx <- ac[["theta_idx"]][within]
      tr <- autocor_trans(ac, s$class)
      cmp_ac <- ac_comp(ac)
      nms <- par_template_names(frame[["par_template"]][[cmp_ac]], cmp_ac)
      if (!is.null(s$dist)) {
        dst <- if (identical(s$class, "cortime")) {
          lkj_dist(s$dist$eta, list(kind = "chol", d = ac[["d"]]),
                   flat = isTRUE(s$dist$flat))
        } else {
          trans_dist(s$dist, tr)
        }
        claim(cmp_ac, idx)
        st$assigned[[nm_of(cmp_ac, idx)]] <-
          list(comp = cmp_ac, idx = idx, dist = dst,
               scale = "internal", lb = NA, ub = NA)
      }
      # set_prior() has already refused lb/ub on the matrix-valued
      # classes, so only the transformed scalar maps reach this
      if (!is.na(s$lb) || !is.na(s$ub)) {
        # a box on unconstrained coefficients IS a box on the internal
        # ones, so only the transformed maps are limited to order one
        if (length(idx) > 1L && !tr$map %in% c("identity", "box")) {
          frm_stop("class = \"", s$class, "\" takes no lb/ub at order ",
                   length(idx), ": coefficient ", s$class,
                   "[1] is a function of every one of this block's ",
                   length(idx), " internal parameters, so a bound on it is ",
                   "not a bound on any of them. The parameterization already ",
                   "keeps the process ",
                   if (identical(s$class, "ar")) "stationary" else "invertible",
                   ". brms has no such bound either: its cov = TRUE form ",
                   "is of order one only. A bound needs order one, or the ",
                   "cov = FALSE form, whose coefficients are unconstrained",
                   call. = FALSE)
        }
        # a bound at an end of the interval bounds nothing, and is not
        # written: the (flat) default writes the interval's ends (brms's
        # lb and ub), and a specification of the slot replaces it whole
        if (!is.na(s$lb)) {
          b <- ac_bound_theta(s$lb, tr, ac, s$class, "lb")
          if (is.finite(b)) st$lower[nms[idx]] <- b
        }
        if (!is.na(s$ub)) {
          b <- ac_bound_theta(s$ub, tr, ac, s$class, "ub")
          if (is.finite(b)) st$upper[nms[idx]] <- b
        }
      }
    }
    if (!hit) {
      have <- vapply(names(acs), function(rs) {
        paste0(acs[[rs]]$label, " [", rs, "]")
      }, "")
      frm_stop("No residual autocorrelation matches ", spec_target(s), ". ",
               if (length(have)) {
                 paste0("This model's residual structure is ",
                        paste(have, collapse = ", "),
                        ", which carries no \"", s$class, "\" parameter")
               } else {
                 paste0("This model has no residual autocorrelation term ",
                        "(write one with ar(), ma(), arma(), cosy() or ",
                        "unstr() in the formula)")
               }, call. = FALSE)
    }
  }

  # The residual correlation of a multivariate model: one unstructured
  # matrix held as the same row-normalized Cholesky a `us` block uses,
  # so the LKJ density and its Jacobian carry over unchanged.
  resolve_rescor <- function(s) {
    # one correlation matrix across the responses, so a resp names a part
    # of it that has no prior of its own; brms refuses it ("Lrescor_y1"),
    # and 0.62.0 applied it to the whole matrix with the resp ignored
    if (nzchar(s$resp %||% "")) {
      frm_stop("class = \"rescor\" takes no resp: the residual ",
               "correlation is one set of parameters across all responses, ",
               "and lkj() is a density on the whole matrix. Drop resp = \"",
               s$resp, "\", as brms requires", call. = FALSE)
    }
    # the same for a coef or a group: they named nothing, and the prior
    # went on the whole matrix while the table listed a row of its own
    # (brms: "Lrescor_y__y2", "Lrescor_g")
    for (f in c("coef", "group")) {
      v <- s[[f]] %||% ""
      if (!nzchar(v)) next
      frm_stop("class = \"rescor\" takes no ", f, ": the residual ",
               "correlation is one matrix across all responses, and lkj() ",
               "is a density on the whole matrix. Drop ", f, " = \"", v,
               "\", as brms requires", call. = FALSE)
    }
    n_r <- length(frame[["par_template"]][["thetar"]] %||% numeric(0))
    if (!n_r) {
      frm_stop("No residual correlation matches ", spec_target(s),
               ". This model has none: it needs two or more responses and ",
               "set_rescor(TRUE)", call. = FALSE)
    }
    idx <- seq_len(n_r)
    if (is.null(s$dist)) return(invisible(NULL))
    claim("thetar", idx)
    st$assigned[[nm_of("thetar", idx)]] <-
      list(comp = "thetar", idx = idx,
           dist = lkj_dist(s$dist$eta, list(kind = "chol",
                                            d = length(fit$spec$responses)),
                           flat = isTRUE(s$dist$flat)),
           scale = "internal", lb = NA, ub = NA)
  }

  # A logistic_normal() response's correlations, held in the same chart
  # as the residual correlations above, so the same LKJ density applies.
  resolve_lncor <- function(s) {
    bl <- lncor_blocks(fit)
    # resp narrows the class to one response of a multivariate model,
    # named as frmtmb names it or as brms does (its Stan name, Ya for
    # Y_a), since brms's prior table reads the second
    if (nzchar(s$resp %||% "")) {
      bl <- Filter(function(b) {
        s$resp %in% c(b$resp, brms_stan_name(b$resp))
      }, bl)
    }
    if (!length(bl)) {
      frm_stop("No logistic-normal correlation matches ", spec_target(s),
               ". Class \"lncor\" is the correlation matrix of a ",
               "logistic_normal() response with three or more categories, ",
               "and this model has none", call. = FALSE)
    }
    for (b in bl) {
      if (is.null(s$dist)) next
      idx <- seq_along(fit$frame[["par_template"]][[b$comp]])
      claim(b$comp, idx)
      st$assigned[[nm_of(b$comp, idx)]] <-
        list(comp = b$comp, idx = idx,
             dist = lkj_dist(s$dist$eta,
                             list(kind = "chol", d = length(b$sx$pred)),
                             flat = isTRUE(s$dist$flat)),
             scale = "internal", lb = NA, ub = NA)
    }
  }

  # brms's class "Intercept" on an ordinal family names the THRESHOLDS:
  # its ordinal program declares them as the `Intercept` vector and puts
  # the default student_t there. frmtmb holds them in `tau_raw`, which
  # had no class spelling at all, so the row used to reach the resolver
  # and stop with a bare "Prior target not found".
  # A multivariate model holds each ordinal response's thresholds under
  # a name of its own, and there the specification always carries resp
  # (resp_missing_refusal() has refused it otherwise).
  ordinal_threshold_entry <- function(s) {
    rs <- fit$spec$responses
    rspec <- if (length(rs) == 1L) rs[[1L]] else rs[[s$resp %||% ""]]
    if (is.null(rspec)) return(NULL)
    if (!identical(rspec$family[["type"]], "ordinal")) return(NULL)
    # coef = "1", "2", ... names one threshold (below), so only an
    # nlpar leaves the thresholds
    if (nzchar(s$nlpar %||% "")) return(NULL)
    # the block the dpar names: "" for a plain family's thresholds and
    # for the vector an order = "mu" mixture shares, mu<k> for one
    # component's own under order = "none", as brms keys the rows
    ob <- ord_prior_block(frame, fit$spec, rspec, s$dpar)
    if (is.null(ob)) return(NULL)
    comp <- ob$comp
    raw <- frame[["par_template"]][[comp]] %||% numeric(0)
    if (!length(raw)) return(NULL)
    if (nzchar(s$resp %||% "") &&
          !identical(s$resp, rspec$resp_name)) {
      return(NULL)
    }
    # cumulative() holds (tau_1, log increments), which is the same map
    # Stan's `ordered` type applies, so the density on the thresholds
    # carries that map's log-Jacobian. sratio(), cratio() and acat()
    # hold the thresholds themselves and brms declares them unordered
    # (brms:::has_ordered_thres() is FALSE for all three), so neither
    # side has a Jacobian there
    ordered <- ob$ordered
    th <- ob$fam[["thres"]]
    grouped <- isTRUE(th[["grouped"]])
    type <- th[["type"]] %||% "flexible"
    if (identical(type, "sum_to_zero")) {
      frm_stop("Prior target not found (", spec_target(s), "): with ",
               "threshold = 'sum_to_zero' there is no threshold vector ",
               "for class \"Intercept\" to address. brms puts that prior ",
               "on thresholds it declares before centering them, whose ",
               "common location the likelihood cannot see and only the ",
               "prior places; frmtmb estimates the centered thresholds ",
               "directly, so that parameter does not exist here",
               call. = FALSE)
    }
    if (nzchar(s$group) && !grouped) {
      frm_stop("Prior target not found (", spec_target(s), "): group = ",
               "on class \"Intercept\" names one threshold vector of a ",
               "model with grouped thresholds, thres(gr = ), and this ",
               "model has one threshold vector. Drop group", call. = FALSE)
    }
    # equidistant: brms's class "Intercept" is about the first threshold
    # alone, `first_Intercept`, centered as the whole vector would be;
    # the distance is class "delta"
    equi <- identical(type, "equidistant")
    # brms's per-threshold rows, coef = "1", "2", ...: under flexible
    # thresholds each is one element of the vector, under each level of
    # thres(gr = ) when the thresholds are grouped. brms has no such
    # parameter under equidistant thresholds and refuses the row
    k <- NULL
    if (nzchar(s$coef)) {
      if (equi) {
        frm_stop("Prior target not found (", spec_target(s), "): with ",
                 "threshold = 'equidistant' class \"Intercept\" is the ",
                 "first threshold alone, so it takes no coef; brms ",
                 "refuses the row too (\"The following priors do not ",
                 "correspond to any model parameter\"). The distance ",
                 "between thresholds is class \"delta\"", call. = FALSE)
      }
      if (grouped && !nzchar(s$group)) {
        frm_stop("Prior target not found (", spec_target(s), "): the ",
                 "thresholds are grouped by thres(gr = ), so one ",
                 "threshold is named by its level and its number, ",
                 "group = and coef =, as brms lists them", call. = FALSE)
      }
      k <- suppressWarnings(as.integer(s$coef))
      if (is.na(k) || !identical(as.character(k), s$coef) || k < 1L) {
        frm_stop("Prior target not found (", spec_target(s), "): coef = ",
                 "on class \"Intercept\" of an ordinal family numbers a ",
                 "threshold, \"1\", \"2\", ..., as brms lists them",
                 call. = FALSE)
      }
    }
    check_k <- function(n_k) {
      if (!is.null(k) && k > n_k) {
        frm_stop("Prior target not found (", spec_target(s), "): the ",
                 "threshold vector has ", n_k, " threshold",
                 if (n_k != 1L) "s", ", so coef = \"", k, "\" names none ",
                 "of them", call. = FALSE)
      }
    }
    if (!grouped) {
      check_k(length(raw))
      return(list(list(comp = comp, idx = if (equi) 1L else seq_along(raw),
                       dist = s$dist,
                       scale = if (ordered && !equi) "ordthres" else
                         "internal",
                       link = NULL,
                       # brms centers no design under order = "mu"
                       # (stan_center_X() is FALSE with fixed thresholds)
                       offset = if (!ob$shared) {
                         ordinal_center_offset(frame, rspec,
                                               ob$lp[["dpar"]])
                       },
                       lb = s$lb, ub = s$ub, coef_k = k)))
    }
    # one entry per group: each slice is a vector of its own, so an
    # ordered map and its Jacobian are per slice. brms does not center
    # the design of a model with grouped thresholds, so no offset
    lay <- thres_layout(th[["nthres"]], type)
    gs <- seq_len(lay$G)
    if (nzchar(s$group)) {
      gs <- which(th[["groups"]] == s$group)
      if (!length(gs)) {
        frm_stop("Prior target not found (", spec_target(s), "): the ",
                 "thresholds are grouped by thres(gr = ), whose levels ",
                 "are ", paste0("\"", th[["groups"]], "\"", collapse = ", "),
                 call. = FALSE)
      }
    }
    lapply(gs, function(g) {
      check_k(lay$nthres[g])
      list(comp = comp,
           idx = if (equi) lay$rstart[g] else lay$rstart[g]:lay$rend[g],
           dist = s$dist,
           scale = if (ordered && !equi) "ordthres" else "internal",
           link = NULL, offset = NULL, lb = s$lb, ub = s$ub, coef_k = k)
    })
  }

  # brms's class "delta": the distance between neighboring thresholds
  # of an equidistant threshold vector, one per vector. brms bounds it
  # below by 0 for the ordered families, where frmtmb holds log(delta),
  # so the density there is on exp() of the internal value with the log
  # Jacobian, the "sd" placement; the other families hold delta itself
  ordinal_delta_entry <- function(s) {
    rs <- fit$spec$responses
    rspec <- if (length(rs) == 1L) rs[[1L]] else rs[[s$resp %||% ""]]
    # component k of an ordinal mixture: dpar = "mu<k>", brms's row
    ob <- if (!is.null(rspec)) {
      ord_prior_block(frame, fit$spec, rspec, s$dpar)
    }
    th <- ob$fam[["thres"]]
    if (is.null(ob) || !identical(th[["type"]], "equidistant")) {
      frm_stop("Prior target not found (", spec_target(s), "): class ",
               "\"delta\" is the distance between the thresholds of an ",
               "ordinal family with threshold = 'equidistant', and this ",
               "model has none",
               if (nzchar(s$dpar)) paste0(" under dpar = \"", s$dpar, "\""),
               call. = FALSE)
    }
    if (nzchar(s$coef) || nzchar(s$nlpar %||% "")) {
      frm_stop("Prior target not found (", spec_target(s), "): class ",
               "\"delta\" is one parameter per threshold vector, so it ",
               "takes no coef or nlpar. group = selects the vector ",
               "of one level of thres(gr = ), and dpar = \"mu<k>\" the ",
               "component of an ordinal mixture", call. = FALSE)
    }
    comp <- ob$comp
    lay <- thres_layout(th[["nthres"]], "equidistant")
    gs <- seq_len(lay$G)
    if (nzchar(s$group)) {
      gs <- if (isTRUE(th[["grouped"]])) {
        which(th[["groups"]] == s$group)
      } else integer(0)
      if (!length(gs)) {
        frm_stop("Prior target not found (", spec_target(s), "): ",
                 if (isTRUE(th[["grouped"]])) {
                   paste0("the thresholds are grouped by thres(gr = ), ",
                          "whose levels are ",
                          paste0("\"", th[["groups"]], "\"",
                                 collapse = ", "))
                 } else {
                   paste0("group = names one threshold vector of a model ",
                          "with grouped thresholds, thres(gr = ), and this ",
                          "model has one threshold vector. Drop group")
                 }, call. = FALSE)
      }
    }
    ordered <- ob$ordered
    lapply(gs, function(g) {
      list(comp = comp, idx = lay$rstart[g] + 1L, dist = s$dist,
           scale = if (ordered) "sd" else "internal", link = NULL,
           offset = NULL, lb = s$lb, ub = s$ub)
    })
  }

  # brms's me() hyperparameters (stan_Xme()). meanme is on the scale
  # frmtmb holds it on. sdme is a density on the sd itself, carried to
  # the logsdme frmtmb holds with the log map's Jacobian, as class "sd"
  # is. corme is an LKJ on the correlation matrix of one group of
  # correlated terms, held in the us_chol_cor() chart rescor uses, so
  # its density and Jacobian are rescor's
  resolve_me_class <- function(s) {
    me <- frame[["me"]]
    if (is.null(me)) {
      frm_stop("Prior target not found (", spec_target(s), "): class \"",
               s$class, "\" is a hyperparameter of the latent values of a ",
               "me() term, and this model has no me() term. brms refuses ",
               "the row too", call. = FALSE)
    }
    coefs <- vapply(me$terms, `[[`, "", "coef")
    if (identical(s$class, "corme")) {
      cg <- Filter(function(g) isTRUE(g$cor), me$groups)
      have <- vapply(cg, `[[`, "", "gr")
      if (nzchar(s$group)) {
        cg <- Filter(function(g) identical(g$gr, s$group), cg)
      }
      if (!length(cg)) {
        frm_stop("No me() correlation matches ", spec_target(s), ". ",
                 if (!length(have)) {
                   paste0("Class \"corme\" is the correlation of the ",
                          "latent values of two or more me() terms that ",
                          "share a gr =, and this model has none",
                          if (!isTRUE(me$mecor)) {
                            ": set_mecor(FALSE) fixes it at zero"
                          })
                 } else if (any(nzchar(have))) {
                   paste0("The correlated me() terms of this model are ",
                          "grouped by ",
                          paste0("\"", have[nzchar(have)], "\"",
                                 collapse = ", "),
                          if (!all(nzchar(have))) {
                            paste0(", and ungrouped ones, which only the ",
                                   "row with no group reaches")
                          })
                 } else {
                   paste0("The correlated me() terms of this model have ",
                          "no gr =, so the corme row with no group is ",
                          "the one that reaches them")
                 }, call. = FALSE)
      }
      for (g in cg) {
        # "" names the slot and puts no density on frm()'s route
        if (is.null(s$dist)) next
        idx <- g$th_idx
        claim("thetame", idx)
        st$assigned[[nm_of("thetame", idx)]] <-
          list(comp = "thetame", idx = idx,
               dist = lkj_dist(s$dist$eta,
                               list(kind = "chol", d = length(g$K)),
                               flat = isTRUE(s$dist$flat)),
               scale = "internal", lb = NA, ub = NA)
      }
      return(invisible(NULL))
    }
    k <- seq_along(coefs)
    if (nzchar(s$coef)) {
      k <- which(coefs == s$coef)
      if (!length(k)) {
        frm_stop("No me() variable matches ", spec_target(s), ". Class \"",
                 s$class, "\" names one by its coef, as get_prior() ",
                 "lists it: this model's are ",
                 paste0("\"", coefs, "\"", collapse = ", "), call. = FALSE)
      }
    }
    is_mean <- identical(s$class, "meanme")
    comp <- if (is_mean) "meanme" else "logsdme"
    pm <- list(scale = if (is_mean) "internal" else "sd")
    nms <- par_template_names(frame[["par_template"]][[comp]], comp)
    for (i in k) {
      key <- nm_of(comp, i)
      if (!is.null(s$dist)) {
        st$assigned[[key]] <- list(comp = comp, idx = i, dist = s$dist,
                                 scale = pm$scale, lb = s$lb, ub = s$ub)
      } else if (!is.null(st$assigned[[key]])) {
        st$assigned[[key]] <- entry_bounds(st$assigned[[key]], s)
      }
      if (!is.na(s$lb)) st$lower[nms[i]] <- internal_bound(s$lb, pm, "lb")
      if (!is.na(s$ub)) st$upper[nms[i]] <- internal_bound(s$ub, pm, "ub")
    }
    invisible(NULL)
  }

  fam_simplex <- unique(vapply(family_simplex_terms(frame, fit$spec),
                               function(tm) tm$name, ""))
  for (s in prior_specificity_order(pl)) {
    # brms names a response by its Stan name (Ya for Y_a), which reaches
    # the response frmtmb names Y_a
    if (nzchar(s$resp %||% "")) {
      s$resp <- resp_from_stan_name(fit$spec, s$resp)
    }
    s <- prior_simplex_check(s, fam_simplex)
    # before the shape gate: in a multivariate model that gate would
    # judge the spelling against whichever response it met first
    no_resp <- resp_missing_refusal(fit$spec, frame, s)
    if (!is.null(no_resp)) frm_stop(no_resp, call. = FALSE)
    if (!is.null(fit$spec[["rescor_nu"]]) && nzchar(s$resp %||% "") &&
          identical(s$dpar %||% "", "nu")) {
      # the same rule as class = "rescor": one parameter across the
      # responses, which brms names nu with no response in it
      frm_stop("A prior on nu (", spec_target(s), ") takes no resp in ",
               "this model: with rescor = TRUE the Student-t responses ",
               "share one nu. Drop resp = \"", s$resp, "\", as brms ",
               "requires", call. = FALSE)
    }
    if (length(fit$spec$responses) > 1L && nzchar(s$resp %||% "") &&
          !s$resp %in% names(fit$spec$responses)) {
      # said first, so that no later refusal describes a response that
      # does not exist
      frm_stop("Prior target not found (", spec_target(s), "): resp = \"",
               s$resp, "\" names no response of this model. It has ",
               paste(names(fit$spec$responses), collapse = ", "),
               call. = FALSE)
    }
    if (length(fit$spec$responses) == 1L && nzchar(s$resp %||% "")) {
      # brms keys a univariate model's rows by no response, so it refuses
      # resp = "y" there ("b_y"); frmtmb applied it (user decision,
      # 2026-09-24)
      frm_stop("resp = \"", s$resp, "\" (", spec_target(s), "): resp ",
               "applies only to a multivariate model, and this model has ",
               "one response. Drop resp, as brms requires", call. = FALSE)
    }
    # brms's class of a registry term's parameter (sar()'s lagsar): a
    # density on the natural parameter, carried inward by the map the
    # term's bounds declare; a parameter with no declared map has only
    # its internal spelling
    sc <- spec_spelling(s)$class
    if (isTRUE(s$natural) && sc %in% autocor_seam_classes(frame)) {
      s$class <- sc
      s$dpar <- NULL
      resolve_ac_class(s)
      next
    }
    if (isTRUE(s$natural) &&
          sc %in% autocor_seam_classes(frame, bounded = FALSE)) {
      ap <- frmtmb_autocor_pars(fit)
      frm_stop("class = \"", sc, "\" names a parameter of ",
               ap$term[ap$name == sc][1L], ", whose term declares no ",
               "interval, so a density on it cannot be carried to the ",
               "internal parameter. Write it there: class = \"thetacov\", ",
               "coef = \"", ap$coef[ap$name == sc][1L], "\"",
               call. = FALSE)
    }
    bad_shape <- dpar_shape_refusal(fit, s)
    if (!is.null(bad_shape)) frm_stop(bad_shape, call. = FALSE)
    ord_th <- if (s$class == "Intercept") ordinal_threshold_entry(s)
    if (!is.null(ord_th)) {
      if (!is.null(s$dist)) {
        for (e in ord_th) {
          key <- nm_of(e$comp, e$idx)
          if (!is.null(e$coef_k)) {
            # one threshold of the vector: its density replaces the
            # class-wide one there and only there. The vector stays one
            # entry, so an ordered map's log-Jacobian enters once
            # (prior_logdens()), as Stan's `ordered` type adds it once
            old <- st$assigned[[key]]
            dists <- if (is.null(old)) {
              rep(list(NULL), length(e$idx))
            } else if (identical(old$dist$kind, "vec")) {
              old$dist$dists
            } else {
              rep(list(old$dist), length(e$idx))
            }
            dists[e$coef_k] <- list(e$dist)
            e$dist <- list(kind = "vec", dists = dists)
          }
          e$coef_k <- NULL
          claim(e$comp, e$idx)
          st$assigned[[key]] <- e
        }
      }
      if (!is.na(s$lb) || !is.na(s$ub)) {
        frm_stop("class = \"Intercept\" on an ordinal family addresses the ",
                 "whole threshold vector, so lb/ub would box every ",
                 "threshold with one number. brms takes no bound on ",
                 "its thresholds either", call. = FALSE)
      }
    } else if (s$class %in% c("b", "Intercept")) {
      for (tg in target_coefs(s)) {
        key <- nm_of(tg$comp, tg$idx)
        pm <- coef_placement(s, tg)
        if (!is.null(s$dist)) {
          st$assigned[[key]] <- list(comp = tg$comp, idx = tg$idx,
                                  dist = s$dist, scale = pm$scale,
                                  link = pm$link, offset = pm$offset,
                                  lb = s$lb, ub = s$ub)
        } else if (!is.null(st$assigned[[key]])) {
          st$assigned[[key]] <- entry_bounds(st$assigned[[key]], s)
        }
        # a bound belongs to the quantity the DENSITY is about, so a
        # `natural` placement has to carry it back through the link
        # before it can box an internal parameter. brms writes lb = 0 on
        # every dispersion default, and on a log-linked sigma that is
        # log(0) = -Inf, not a floor of 1 (see R3 of the punch re-check)
        if (identical(s$class, "Intercept") && (!is.na(s$lb) ||
                                                  !is.na(s$ub)) &&
              center_offset_material(frame, pm$offset)) {
          frm_stop(centered_bound_refusal(s), call. = FALSE)
        }
        if (!is.na(s$lb)) st$lower[tg$name] <- internal_bound(s$lb, pm, "lb")
        if (!is.na(s$ub)) st$upper[tg$name] <- internal_bound(s$ub, pm, "ub")
        st$box[[key]] <- tg$name
      }
    } else if (s$class %in% c("sd", "sds")) {
      is_sd <- identical(s$class, "sd")
      if (is_sd && nzchar(s$coef %||% "") && !nzchar(s$group)) {
        # brms keys a coefficient's sd row by its group and has no
        # row sd_x: "The following priors do not correspond to any
        # model parameter" (dev/prilabel-log/brms-ref.txt)
        frm_stop("class = \"sd\" with coef = \"", s$coef, "\" needs a ",
                 "`group`: brms lists a coefficient's standard deviation ",
                 "under its grouping factor (sd_<group>__", s$coef,
                 ") and has no row for coef = \"", s$coef, "\" alone. ",
                 "Add group = , as default_prior() lists it",
                 call. = FALSE)
      }
      for (bk in frame[["re_blocks"]]) {
        shared <- sd_coef_shared(fit$spec, frame, bk, s)
        if (length(shared)) {
          frm_stop("class = \"sd\", coef = \"", s$coef, "\" names a ",
                   "column of ", bk[["term_label"]], ", whose ",
                   bk[["covstruct"]], "() structure gives its columns ",
                   "one shared standard deviation, so no standard ",
                   "deviation is that coefficient's alone. Drop the coef ",
                   "to put the prior on the shared one", call. = FALSE)
        }
      }
      # brms's rule: a row exists only for a prefix some block has, and
      # it reaches the standard deviations of that prefix (sd_spec_reach)
      exact <- any(vapply(frame[["re_blocks"]], function(bk) {
        sd_spec_reach(fit$spec, frame, bk, s)$exact
      }, TRUE))
      hit <- FALSE
      for (bk in if (exact) frame[["re_blocks"]]) {
        # a gp() term's sd is brms's class "sdgp", not "sd", a smooth's is
        # "sds" (sd_spec_reach() keeps those two apart) and a latent
        # residual's is class "sderr"
        if (bk[["covstruct"]] %in% c("gp", "hsgp", "latres")) next
        sd_i <- cs_entry(bk[["covstruct"]])$sd_idx(bk)
        sd_i <- sd_i[sd_spec_reach(fit$spec, frame, bk, s)$reach]
        for (k in sd_i) {
          hit <- TRUE
          i <- bk[["theta_idx"]][k]
          key <- nm_of("theta", i)
          if (!is.null(s$dist)) {
            st$assigned[[key]] <- list(comp = "theta", idx = i,
                                    dist = s$dist, scale = "sd",
                                    lb = s$lb, ub = s$ub)
          } else if (!is.null(st$assigned[[key]])) {
            st$assigned[[key]] <- entry_bounds(st$assigned[[key]], s)
          }
          nm_theta <- paste0("theta_", i)
          if (!is.na(s$lb)) {
            st$lower[nm_theta] <- if (s$lb > 0) log(s$lb) else -Inf
          }
          if (!is.na(s$ub)) st$upper[nm_theta] <- log(s$ub)
        }
      }
      if (!hit && !is_sd) {
        frm_stop("No smooth standard deviations match ", spec_target(s),
                 ". ", sds_term_hint(fit$spec, frame), call. = FALSE)
      }
      if (!hit) {
        cs_all <- vapply(frame[["re_blocks"]], `[[`, "", "covstruct")
        frm_stop("No random-effect SDs match ", spec_target(s), ". ",
                 if (nzchar(s$coef %||% "")) sd_coef_hint(frame, s),
                 sd_prefix_hint(fit$spec, frame),
                 if (any(cs_all %in% c("gp", "hsgp"))) {
                   paste0(". A gp() term's standard deviation is class ",
                          "\"sdgp\", as in brms")
                 },
                 if ("smooth" %in% cs_all) {
                   paste0(". A smooth's standard deviation is class ",
                          "\"sds\" with coef = the term, as in brms: ",
                          "class \"sd\" does not reach it")
                 }, call. = FALSE)
      }
    } else if (s$class %in% c("sdgp", "lscale")) {
      resolve_gp_class(s)
    } else if (s$class == "cor") {
      # brms keys a correlation prior by group alone and refuses a dpar,
      # an nlpar or a resp on it (L_mub, L_a, L_g__y2), so a script that
      # names one would fit a model brms does not have. `resp` was
      # frmtmb's own spelling until the user's decision of 2026-11-13
      for (f in c("dpar", "nlpar", "resp")) {
        v <- s[[f]] %||% ""
        if (!nzchar(v)) next
        if (identical(f, "resp")) v <- brms_stan_name(v)
        g <- s$group %||% ""
        frm_stop("The following priors do not correspond to any model ",
                 "parameter: L_", if (nzchar(g)) paste0(g, "__"), v, " ~ ",
                 s$prior %||% prior_dist_string(s$dist), ". class = ",
                 "\"cor\" takes no ", f, ": brms keys a correlation prior ",
                 "by group alone. Drop ", f, " = \"", v, "\"; group = ",
                 "selects the grouping factor, and reaches its correlated ",
                 "blocks in every response and parameter. A prior without ",
                 "a group covers every correlated block",
                 call. = FALSE)
      }
      hit <- FALSE
      refused <- character(0)
      for (bk in frame[["re_blocks"]]) {
        if (!block_addressed(fit$spec, frame, bk, s)) next
        cs <- bk[["covstruct"]]
        if (cs %in% names(lkj_refusals)) {
          refused <- c(refused, paste0(block_written_label(bk), ": ",
                                       unname(lkj_refusals[[cs]])))
          next
        }
        spec <- block_cor_spec(bk)
        if (is.null(spec)) next
        hit <- TRUE
        # "" names the slot and puts no density on frm()'s route
        if (is.null(s$dist)) next
        idx <- bk[["theta_idx"]][spec$idx]
        claim("theta", idx)
        st$assigned[[nm_of("theta", idx)]] <-
          list(comp = "theta", idx = idx,
               dist = lkj_dist(s$dist$eta, spec, flat = isTRUE(s$dist$flat)),
               scale = "internal",
               lb = NA, ub = NA)
      }
      if (!hit) {
        # a refused structure is named with its reason; otherwise the
        # model simply has no correlation to prior, and the message says
        # what it does have
        have <- unique(vapply(frame[["re_blocks"]], block_written_label,
                              ""))
        frm_stop("No random-effect correlations match ", spec_target(s),
                 ". ",
                 if (length(refused)) {
                   paste0("No LKJ density fits ",
                          paste(refused, collapse = "; "))
                 } else if (length(have)) {
                   paste0("These blocks have no correlation parameter: ",
                          paste(have, collapse = ", "))
                 } else {
                   "This model has no random-effect blocks"
                 }, call. = FALSE)
      }
    } else if (s$class == "theta") {
      # a mixture's weights: one Dirichlet over the simplex, in the
      # softmax chart the log ratios are, with that chart's Jacobian, as
      # frm_sample() samples it (mix_weight_entry())
      e <- mix_weight_entry(fit, s)
      if (!is.null(e)) {
        claim(e$comp, e$idx)
        st$assigned[[nm_of(e$comp, e$idx)]] <- e
      }
    } else if (s$class == "thetacov") {
      # The raw internal escape hatch. All three covariance components
      # share one internal naming scheme, and their names are distinct,
      # so `coef` names the COMPONENT as well as the position:
      # "thetaac_1" reaches a residual-correlation parameter that no
      # natural-scale class can express a box constraint on.
      tgt <- theta_coef_target(frame, s$coef)
      cmp <- tgt$comp
      nms <- par_template_names(frame[["par_template"]][[cmp]] %||% numeric(0),
                                cmp)
      # one slot per parameter: the internal name of a parameter that a
      # class reaches would be a second prior on it, and which of the
      # two applied followed the order they were written in
      cc <- cov_class_coefs(fit$spec, frame)
      cc <- cc[cc$comp == cmp, , drop = FALSE]
      if (nzchar(s$coef %||% "")) {
        k <- match(tgt$idx, cc$idx)
        if (!is.na(k[1L])) {
          frm_stop(cov_class_refusal(cc[k[1L], , drop = FALSE]),
                   call. = FALSE)
        }
      } else {
        # the class-wide spelling covers the positions no class reaches
        tgt$idx <- setdiff(tgt$idx, cc$idx)
        if (!length(tgt$idx)) {
          frm_stop("class = \"thetacov\" names no parameter here: every ",
                   "random-effect covariance parameter of this model has ",
                   "a class of its own, as in brms (",
                   paste(unique(cc$class), collapse = ", "), "). Class ",
                   "\"thetacov\" is the spelling of a parameter brms has no ",
                   "class for, such as a toep() correlation, and ",
                   "default_prior() lists those rows", call. = FALSE)
        }
      }
      own <- autocor_class_coefs(frame)
      hit <- intersect(nms[tgt$idx], own$coef)
      if (length(hit)) {
        k <- match(hit[1L], own$coef)
        frm_stop("class = \"thetacov\", coef = \"", hit[1L], "\" is the ",
                 "internal parameter of ", own$class[k], ", which has a ",
                 "class of its own, as in brms. Write the prior with ",
                 "class = \"", own$class[k], "\"",
                 if (length(fit$spec$responses) > 1L) {
                   paste0(", resp = \"", own$resp[k], "\"")
                 },
                 "; one parameter takes one prior", call. = FALSE)
      }
      for (i in tgt$idx) {
        key <- nm_of(cmp, i)
        if (!is.null(s$dist)) {
          claim(cmp, i)
          st$assigned[[key]] <-
            list(comp = cmp, idx = i, dist = s$dist,
                 scale = "internal", lb = s$lb, ub = s$ub)
        } else if (!is.null(st$assigned[[key]])) {
          st$assigned[[key]] <- entry_bounds(st$assigned[[key]], s)
        }
        if (!is.na(s$lb)) st$lower[nms[i]] <- s$lb
        if (!is.na(s$ub)) st$upper[nms[i]] <- s$ub
      }
    } else if (s$class %in% names(autocor_prior_classes)) {
      resolve_ac_class(s)
    } else if (s$class == "sderr") {
      resolve_sderr(s)
    } else if (s$class == "rescor") {
      resolve_rescor(s)
    } else if (s$class == "lncor") {
      resolve_lncor(s)
    } else if (s$class %in% c("meanme", "sdme", "corme")) {
      resolve_me_class(s)
    } else if (s$class %in% c("simo", "sbhaz", fam_simplex)) {
      # one joint density over the simplex's chart coordinates, in the
      # chart the frame reads them in (dirichlet_logdens())
      tgts <- if (identical(s$class, "simo")) {
        simo_targets(fit, s)
      } else {
        family_simplex_targets(fit, s)
      }
      for (tm in tgts) {
        if (is.null(s$dist)) next
        # a simplex of one weight is fixed at 1 and has no coordinate,
        # so any Dirichlet on it is a constant (brms's simplex[1])
        if (tm$D < 2L) next
        idx <- seq_len(tm$D - 1L)
        claim(tm$zeta, idx)
        st$assigned[[nm_of(tm$zeta, idx)]] <-
          list(comp = tm$zeta, idx = idx,
               dist = dirichlet_dist(s$dist$alpha, tm$D, tm$chart),
               scale = "internal", lb = NA, ub = NA)
      }
    } else if (s$class == "delta") {
      for (e in ordinal_delta_entry(s)) {
        key <- nm_of(e$comp, e$idx)
        if (!is.null(s$dist)) {
          claim(e$comp, e$idx)
          st$assigned[[key]] <- e
        } else if (!is.null(st$assigned[[key]])) {
          st$assigned[[key]] <- entry_bounds(st$assigned[[key]], s)
        }
        # a bound is on delta itself, carried through the log that an
        # ordered family holds it on
        nm_b <- par_template_names(frame[["par_template"]][[e$comp]],
                                   e$comp)[e$idx]
        pm <- list(scale = e$scale)
        if (!is.na(s$lb)) st$lower[nm_b] <- internal_bound(s$lb, pm, "lb")
        if (!is.na(s$ub)) st$upper[nm_b] <- internal_bound(s$ub, pm, "ub")
      }
    }
  }
  support_box(st)
  ends <- box_end_density(st)
  list(entries = unname(st$assigned), lower = st$lower, upper = st$upper,
       open_lower = ends$open_lower, open_upper = ends$open_upper,
       inf_lower = ends$inf_lower, inf_upper = ends$inf_upper,
       end_labels = ends$end_labels)
}

#' The box ends at which a prior's density is 0 or infinite: a bound at
#' the end of the density's support, such as `lb = 0` under
#' `lognormal()`, `beta(2, 2)` or `gamma(0.5, 1)`.
#'
#' Both kinds are listed in `open_lower` and `open_upper` (parameter
#' names), and the infinite ones in `inf_lower` and `inf_upper` too;
#' `end_labels$lower` and `end_labels$upper` say, per name, which prior
#' and end. At a zero-density
#' end the posterior is 0, so the end is never the maximum, but a closed
#' box let the optimizer stop on it with an infinite objective (backlog
#' 5005: z = 0 at objective Inf where the mode is 129.8616523 at z =
#' 0.006822082). At an infinite-density end the posterior has no
#' maximum only where the likelihood stays finite there, which the prior
#' alone cannot tell: poisson("identity") with `gamma(0.5, 1)` on `b`,
#' `lb = 0`, has its maximum inside, at 1.3833 (review of this lane, F1).
#' frm() fits in the box first and refits in an open chart when it stops
#' on such an end (open_end_rescue()). `st` is the resolver's state.
#'
#' @noRd
box_end_density <- function(st) {
  out <- list(open_lower = character(0), open_upper = character(0),
              inf_lower = character(0), inf_upper = character(0),
              end_labels = list(lower = character(0),
                                upper = character(0)))
  for (key in names(st$box)) {
    e <- st$assigned[[key]]
    if (is.null(e)) next
    off <- e$offset
    if (!is.null(off) && !(is.numeric(off) && all(off == 0))) next
    sup <- prior_dist_support(e$dist)
    nm <- st$box[[key]]
    pm <- list(scale = e$scale, link = e$link)
    for (k in 1:2) {
      side <- c("lb", "ub")[k]
      have <- (if (k == 1L) st$lower else st$upper)[nm]
      if (!is.finite(sup[k]) || !isTRUE(is.finite(have))) next
      b <- tryCatch(internal_bound(sup[k], pm, side), error = function(e) NA)
      if (!isTRUE(b == have)) next
      at_end <- prior_end_density(e$dist, k)
      if (identical(at_end, "finite")) next
      if (k == 1L) out$open_lower <- c(out$open_lower, nm) else
        out$open_upper <- c(out$open_upper, nm)
      if (identical(at_end, "infinite")) {
        if (k == 1L) out$inf_lower <- c(out$inf_lower, nm) else
          out$inf_upper <- c(out$inf_upper, nm)
      }
      # one label per end: beta(0.5, 2) on [0, 1] is infinite at 0 and
      # zero at 1, and a refusal must name the end that is infinite
      out$end_labels[[k]][[nm]] <- paste0(nm, " (",
                                          prior_dist_string(e$dist), ", ",
                                          side, " = ", format(sup[k]), ")")
    }
  }
  out
}

#' The limit of a prior's density at the lower (`k = 1`) or upper
#' (`k = 2`) end of its support: `"zero"`, `"finite"` or `"infinite"`.
#' Read off the density's form, because the value there is often NaN on
#' doubles (`lognormal()` at 0 is `-Inf + Inf`) where the limit is 0.
#'
#' @noRd
prior_end_density <- function(dist, k) {
  by_shape <- function(a) {
    if (a > 1) "zero" else if (a == 1) "finite" else "infinite"
  }
  switch(dist$kind %||% "",
    lognormal = , inv_gamma = "zero",
    gamma = by_shape(dist$shape),
    beta = by_shape(if (k == 1L) dist$shape1 else dist$shape2),
    "finite")
}

#' Box a parameter to the support of its density where no bound says
#' otherwise and the density is finite at that end of its support.
#'
#' `uniform(0, 0.2)` on a slope with no `lb`/`ub` is NaN outside
#' (0, 0.2) (`prior_base_logdens()`), so the optimizer's first step out
#' of the support ended the fit with "NA/NaN gradient evaluation". brms
#' warns about the same prior and asks for the bounds. A uniform, or an
#' exponential at 0, is positive at its closed end, so the box gives the
#' mode the density has, at the end or inside. `beta(2, 2)`,
#' `lognormal()` or `gamma(0.5, 1)` is zero or infinite at the end, and
#' a closed box there let the optimizer stop at an infinite objective
#' and report convergence. Such a prior gets no box, as before: a fit
#' whose mode is inside its support stays inside (beta(2, 2) on a slope
#' the data put at 0.26), and one the data push out of it fails with the
#' optimizer's error. Refusing it would refuse the first. A user's own
#' bound at such an end still gives a closed box; a stop there at an
#' infinite objective is reported as not converged
#' (`nonfinite_not_converged()`).
#'
#' It covers what class `"b"` and `"Intercept"` specifications reach: a
#' slope, an uncentered intercept, and a distributional parameter's own
#' class, each on the scale of its density (`internal_bound()`). A
#' centered intercept is not covered: its density is about the intercept
#' at the predictor means, which no box on the stored intercept bounds.
#' Where the parameter's own range ends at the support's end (a
#' log-linked sigma under `gamma()`), nothing is needed and nothing is
#' done. `st` is the resolver's state, an environment, changed in place.
#'
#' @noRd
support_box <- function(st) {
  for (key in names(st$box)) {
    e <- st$assigned[[key]]
    if (is.null(e)) next
    off <- e$offset
    if (!is.null(off) && !(is.numeric(off) && all(off == 0))) next
    sup <- prior_dist_support(e$dist)
    nm <- st$box[[key]]
    pm <- list(scale = e$scale, link = e$link)
    for (k in 1:2) {
      side <- c("lb", "ub")[k]
      have <- (if (k == 1L) st$lower else st$upper)[nm]
      if (!is.finite(sup[k]) || isTRUE(is.finite(have))) next
      b <- internal_bound(sup[k], pm, side)
      if (!is.finite(b)) next
      # a density that is 0 or infinite at the end is left unboxed, as
      # before: its fit either stays inside (an interior mode) or fails
      # loudly, where a closed box let it stop at the end with an
      # infinite objective
      at_end <- suppressWarnings(prior_base_logdens(sup[k], e$dist))
      if (!isTRUE(is.finite(at_end))) next
      if (k == 1L) st$lower[nm] <- b else st$upper[nm] <- b
    }
  }
  invisible(NULL)
}

#' The closed support of a prior density, `c(-Inf, Inf)` for one on the
#' whole line.
#'
#' @noRd
prior_dist_support <- function(dist) {
  switch(dist$kind %||% "",
    uniform = c(dist$lower, dist$upper),
    beta = c(0, 1),
    exponential = , gamma = , inv_gamma = , lognormal = c(0, Inf),
    c(-Inf, Inf))
}

#' Starting values moved inside their priors' supports.
#'
#' A prior with a bounded support on a parameter whose start lies where
#' that density is 0 or outside it makes the objective infinite at the
#' start, and nlminb cannot leave it. `gamma(2, 1)` on the coefficients
#' of `shape ~ 0 + fac`, which start at 0, ended there at code 0 with a
#' log-likelihood of NaN, with or without `lb = 0`
#' (dev/famend-probe-gprior.R); from a start of 1 the same fit converges.
#' brms has the same density and starts Stan inside it.
#'
#' Such a start is moved to a point the density holds well inside its
#' support: the gamma's and the exponential's mean, the lognormal's
#' median, the inverse gamma's mode, the beta's mean and the uniform's
#' midpoint. Every start where the prior's density is positive keeps
#' its value, so no fit that could leave its start moves. A parameter
#' held at a constant is left alone, and a caller's `start` is written
#' over this afterwards.
#'
#' @noRd
prior_start_inside <- function(tpl, entries, frame) {
  center <- function(d) {
    switch(d$kind,
      gamma = d$shape / d$rate,
      exponential = 1 / d$rate,
      lognormal = exp(d$location),
      inv_gamma = d$scale / (d$shape + 1),
      beta = d$shape1 / (d$shape1 + d$shape2),
      uniform = (d$lower + d$upper) / 2)
  }
  held <- list(betad = frame[["betad_fixed_idx"]])
  for (e in entries %||% list()) {
    v <- center(e$dist)
    sc <- e$scale %||% "internal"
    if (is.null(v) || !sc %in% c("internal", "natural", "sd") ||
          is.null(tpl[[e$comp]])) next
    x <- tpl[[e$comp]][e$idx]
    off <- entry_offset(e, tpl)
    ld <- suppressWarnings(prior_logdens(x, e$dist, sc, e$link, off))
    out <- which(!is.finite(ld) & !e$idx %in% held[[e$comp]])
    if (!length(out) || length(ld) != length(x)) next
    to <- switch(sc, internal = v, sd = log(v), natural = e$link$linkfun(v))
    tpl[[e$comp]][e$idx[out]] <- to - off
  }
  tpl
}

#' The `mo()` simplexes a class `"simo"` specification names: brms's
#' coef, the term's label with `1` appended (`mox1`, `mox:fb1`), in the
#' linear predictor its `dpar` (or `nlpar`) and `resp` select, `mu`'s
#' when it names none. A coef that names no simplex is refused with the
#' ones the model has, and a concentration vector of the wrong length
#' with brms's words.
#'
#' @noRd
simo_targets <- function(fit, s) {
  out <- list()
  have <- character(0)
  for (lp in fit$frame[["linpreds"]]) {
    if (!length(lp[["mo"]])) next
    rspec <- fit$spec$responses[[lp[["resp"]]]]
    dp <- if (lp[["dpar"]] %in% (rspec$nlpars %||% character(0))) {
      lp[["dpar"]]
    } else {
      lp_prior_dpar(rspec, lp[["dpar"]])
    }
    for (mi in lp[["mo"]]) {
      cf <- paste0(mi$label, "1")
      have <- c(have, paste0(cf, if (nzchar(dp)) paste0(" (dpar ", dp, ")")))
      if (nzchar(s$resp %||% "") && !identical(lp[["resp"]], s$resp)) next
      want <- if (nzchar(s$nlpar %||% "")) s$nlpar else s$dpar %||% ""
      if (!identical(dp, want) || !identical(cf, s$coef)) next
      a <- s$dist$alpha
      if (!is.null(s$dist) && length(a) != 1L && length(a) != mi$D) {
        frm_stop("Invalid Dirichlet prior. Expected input of length ",
                 mi$D, " for simo coef \"", cf, "\", the ", mi$D,
                 " weights of ", mi$label, "; got ", length(a),
                 call. = FALSE)
      }
      out[[length(out) + 1L]] <- list(zeta = mi$zeta, D = mi$D,
                                      chart = mi[["chart"]])
    }
  }
  if (!length(out)) {
    frm_stop("No mo() simplex matches ", spec_target(s), ". ",
             if (length(have)) {
               paste0("This model's simplexes are coef ",
                      paste0("\"", have, "\"", collapse = ", "))
             } else {
               "This model has no mo() term"
             }, call. = FALSE)
  }
  out
}

#' The simplexes a family declares under the name a specification's
#' class gives (`frmtmb_family(simplex_pars =)`): one per response
#' whose family declares it, narrowed by `resp`, in the chart the
#' family reads it in (the `<name>_chart` addition term). For class
#' `"sbhaz"`, a `cox()` baseline, this is brms's `dirichlet(con_sbhaz)`,
#' whose default is `dirichlet(1)`.
#'
#' @noRd
family_simplex_targets <- function(fit, s) {
  out <- list()
  frame <- fit$frame
  for (tm in family_simplex_terms(frame, fit$spec)) {
    if (!identical(tm$name, s$class)) next
    if (nzchar(s$resp %||% "") && !identical(tm$resp, s$resp)) next
    a <- s$dist$alpha
    if (!is.null(s$dist) && length(a) != 1L && length(a) != tm$D) {
      frm_stop("Invalid Dirichlet prior. Expected input of length ", tm$D,
               " for class \"", s$class, "\", the ", tm$D, " weights of ",
               "the ", tm$family, "() simplex; got ", length(a),
               call. = FALSE)
    }
    out[[length(out) + 1L]] <- list(
      zeta = tm$zeta, D = tm$D,
      chart = frame[["aterm_values"]][[tm$resp]][[tm$chart_key]])
  }
  if (!length(out)) {
    frm_stop("No simplex matches ", spec_target(s), ": class \"", s$class,
             "\" names a simplex a family declares under that name, and ",
             "no family of this model declares one",
             if (identical(s$class, "sbhaz")) {
               paste0(". \"sbhaz\" is the baseline hazard of cox(), in ",
                      "frmtmb.survival")
             }, call. = FALSE)
  }
  out
}

#' The mixing weights of each mixture response where no weight has a
#' formula, a fixed value or an equation: brms's simplex `theta`, which
#' class `"theta"` names. brms 2.23.0 declares the simplex by the same
#' rule (dev/priors2-brms.R, M1 to M4, M19, M25). For each such
#' response: its name `resp`, the number of components `K`, the
#' reference component `ref` whose log ratio the family holds at 0, and
#' `idx`, the `betad` positions of the other `K - 1` log ratios in
#' component order. A weight that is a location parameter (frmtmb.latent's
#' `lca()`, whose main formula is the gating predictor) is no simplex.
#'
#' @noRd
mix_weight_simplexes <- function(spec, frame) {
  out <- list()
  fixed <- frame[["betad_fixed_idx"]] %||% integer(0)
  r1 <- names(spec$responses)[1L]
  for (r in names(spec$responses)) {
    rspec <- spec$responses[[r]]
    K <- rspec$family[["mix"]][["K"]]
    if (is.null(K)) next
    ref <- rspec$family[["mix"]][["ref"]] %||% K
    idx <- integer(0)
    for (k in setdiff(seq_len(K), ref)) {
      dp <- paste0("theta", k)
      hit <- Filter(function(lp) {
        identical(lp[["resp"]] %||% r1, r) && identical(lp[["dpar"]], dp)
      }, frame[["linpreds"]])
      lp <- if (length(hit) == 1L) hit[[1L]]
      scalar <- !is.null(lp) && identical(lp[["par"]], "betad") &&
        !dp %in% rspec$primary_dpars &&
        is.null(lp[["constant"]]) && is.null(lp[["equate"]]) &&
        is.null(lp[["nl_body"]]) &&
        identical(colnames(lp[["X"]]), "(Intercept)") &&
        !dpar_has_predictor(spec, lp) && !any(lp[["idx"]] %in% fixed)
      if (!scalar) {
        idx <- NULL
        break
      }
      idx <- c(idx, as.integer(lp[["idx"]]))
    }
    if (length(idx) != K - 1L) next
    out[[length(out) + 1L]] <- list(resp = r, K = K, ref = ref, idx = idx)
  }
  out
}

#' The resolved entry of a class `"theta"` specification: one Dirichlet
#' over the simplex of a mixture's weights, read in the softmax chart of
#' the `K - 1` log ratios the fit holds, with that chart's Jacobian
#' (`dirichlet_logdens()`). That is the density frmtmb.sample samples,
#' so a MAP fit is the mode of the posterior a sampler draws. `NULL` for
#' `""`, brms's flat Dirichlet, which applies nothing; a model without
#' such a simplex is refused in brms's words either way.
#'
#' @noRd
mix_weight_entry <- function(fit, s) {
  mw <- mix_weight_simplexes(fit$spec, fit$frame)
  if (nzchar(s$resp %||% "")) {
    mw <- Filter(function(m) identical(m$resp, s$resp), mw)
  }
  if (!length(mw)) {
    rs <- if (nzchar(s$resp %||% "")) {
      fit$spec$responses[s$resp]
    } else {
      fit$spec$responses
    }
    is_mix <- any(vapply(rs, function(r) {
      !is.null(r$family[["mix"]])
    }, NA))
    frm_stop("The following priors do not correspond to any model ",
             "parameter: theta",
             if (nzchar(s$resp %||% "")) {
               paste0("_", brms_stan_name(s$resp))
             }, " ~ ", s$prior %||% "", ". class = \"theta\" is the ",
             "simplex of a mixture's weights, ",
             if (is_mix) {
               paste0("and a weight with a formula of its own or a fixed ",
                      "value removes it, as in brms. Such a weight takes a ",
                      "prior on its linear predictor, as class = ",
                      "\"Intercept\" or \"b\" with dpar = \"theta1\"")
             } else {
               paste0("and this model has no mixture(). An internal ",
                      "covariance parameter is class = \"thetacov\"")
             }, call. = FALSE)
  }
  if (is.null(s$dist)) return(NULL)
  m <- mw[[1L]]
  a <- s$dist$alpha
  if (length(a) != 1L && length(a) != m$K) {
    frm_stop("Invalid Dirichlet prior. Expected input of length ", m$K,
             " for class \"theta\", the ", m$K, " weights of the ",
             "mixture; got ", length(a), call. = FALSE)
  }
  dist <- dirichlet_dist(a, m$K, "softmax")
  dist$ref <- m$ref
  list(comp = "betad", idx = m$idx, dist = dist, scale = "internal",
       lb = NA, ub = NA)
}

#' brms's rules for a simplex, applied at the fit to a class that only
#' the fit can tell is a simplex: one a family declares
#' (`frmtmb_family(simplex_pars =)`). `set_prior()` applies the same
#' rules to `"simo"` and `"sbhaz"` when the row is written, so they are
#' not repeated here for those two. A `dirichlet()` on any class that
#' is no simplex of the model is refused here, however it was written.
#'
#' `set_prior()` reads a class that is not frmtmb's own as a
#' distributional parameter's name and stores it as that parameter's
#' `"Intercept"`. Only the fit knows when the name is a declared simplex
#' instead, so the row is given its class back here, and the spec is
#' returned.
#'
#' @noRd
prior_simplex_check <- function(s, fam_simplex) {
  cls <- s$class %||% ""
  dp <- s$dpar %||% ""
  # the name the user wrote, which a refusal must repeat
  said <- if (identical(cls, "Intercept") && nzchar(dp)) dp else cls
  # `class = "Intercept", dpar = "sigma"` as written, not the natural
  # `class = "sigma"` that set_prior() stores under the same two fields
  link_scale <- identical(cls, "Intercept") && nzchar(dp) &&
    !isTRUE(s$natural)
  written <- if (nzchar(dp) && (link_scale || !identical(cls, "Intercept"))) {
    paste0("class = \"", cls, "\", dpar = \"", dp, "\"")
  } else {
    paste0("class = \"", said, "\"")
  }
  is_dir <- identical(s$dist$kind, "dirichlet")
  if (cls %in% c("simo", "sbhaz", "theta")) return(s)
  if (said %in% fam_simplex) {
    if (!is_dir) {
      frm_stop("Currently 'dirichlet' is the only valid prior for simplex ",
               "parameters: class = \"", said, "\" is a simplex of this ",
               "model and takes dirichlet(alpha)", call. = FALSE)
    }
    if (link_scale) {
      frm_stop(written, " names the intercept of a linear predictor, and \"",
               dp, "\" is a simplex this model's family declares, which has ",
               "none. Write class = \"", dp, "\"", call. = FALSE)
    }
    if (!is.na(s$lb %||% NA) || !is.na(s$ub %||% NA)) {
      frm_stop("class = \"", said, "\" is a simplex a family declares, ",
               "which takes no lb/ub: its own constraint bounds it",
               call. = FALSE)
    }
    if (nzchar(s$coef %||% "") || nzchar(s$group %||% "")) {
      frm_stop("class = \"", said, "\" is a whole simplex a family ",
               "declares, one per response, so coef and group name ",
               "nothing it can narrow to", call. = FALSE)
    }
    s$class <- said
    s$dpar <- ""
  } else if (is_dir) {
    # one mixture proportion is no simplex; the weights together are
    mix <- if (!is.null(hint <- brms_prior_class_refusal(said))) {
      paste0(". ", trimws(hint))
    } else ""
    frm_stop("dirichlet() is the density of a simplex; it belongs to ",
             "class = \"simo\" (a mo() simplex), class = \"sbhaz\" (the ",
             "baseline of a cox() model, frmtmb.survival), class = ",
             "\"theta\" (a mixture's weights) or a simplex a family ",
             "declares, not ", written, mix, call. = FALSE)
  }
  s
}

#' brms's centering offset for one linear predictor's intercept, or
#' `NULL` where brms would not center.
#'
#' brms constrains the intercept at the MEAN of the predictors: its Stan
#' program declares `Intercept` against a centered design and recovers
#' the reported one as `b_Intercept = Intercept - dot_product(means_X,
#' b)`. frmtmb parameterizes by the raw intercept, so the quantity
#' brms's prior is about is `b0 + means_X'b`, and that is what this
#' offset supplies. The map between the two parameterizations is unit
#' triangular, so it carries no Jacobian, which is why the measured S7
#' residual is a pure density difference.
#'
#' Only the PARAMETRIC columns are centered. That is brms's own rule,
#' read off its generated code rather than assumed: `Xs` (a smooth's
#' unpenalized part) and `Xmo` (a mo() term) sit outside `Xc` and
#' outside `means_X`, and frmtmb appends those columns after
#' `n_param_cols`. A sub-formula with no intercept column (an ordinal
#' one, where thresholds replace it) or with no other parametric column
#' has nothing to center.
#'
#' @noRd
lp_center_offset <- function(frame, lp) {
  X <- lp[["X"]]
  np <- lp[["n_param_cols"]] %||% 0L
  if (is.null(X) || !nrow(X) || np < 2L) return(NULL)
  cn <- colnames(X)[seq_len(np)]
  if (!"(Intercept)" %in% cn) return(NULL)
  k <- which(cn != "(Intercept)")
  if (!length(k)) return(NULL)
  m <- as.numeric(Matrix::colMeans(X[, k, drop = FALSE]))
  keep <- which(m != 0)
  # a mean-zero design is brms's own arithmetic with nothing in it, and
  # dropping those columns keeps them off the tape
  if (!length(keep)) return(NULL)
  list(comp = lp[["par"]], idx = lp[["idx"]][k[keep]], w = m[keep])
}

#' Does this model hold ordinal thresholds a prior can address?
#'
#' @noRd
has_ordinal_thresholds <- function(fit, resp = NULL) {
  rs <- fit$spec$responses
  rspec <- if (length(rs) == 1L) rs[[1L]] else rs[[resp %||% ""]]
  if (is.null(rspec)) return(FALSE)
  nm <- extra_tpl_name(fit$frame, rspec$resp_name, "tau_raw")
  raw <- fit$frame[["par_template"]][[nm]] %||% numeric(0)
  length(raw) > 0L && identical(rspec$family[["type"]], "ordinal")
}

#' brms's centering offset for an ordinal threshold vector, or `NULL`.
#'
#' The ordinal program centers every column of its design (there is no
#' intercept column to leave out) and recovers the reported thresholds
#' as `b_Intercept = Intercept + dot_product(means_X, b)`, so the
#' quantity its prior is about is `tau - means_X'b`. The sign is the
#' opposite of the ordinary intercept's, because an ordinal linear
#' predictor enters the density as `tau - eta`.
#'
#' @noRd
ordinal_center_offset <- function(frame, rspec, dpar = NULL) {
  for (lp in frame[["linpreds"]]) {
    if (!identical(lp[["resp"]], rspec$resp_name)) next
    if (!lp[["dpar"]] %in% rspec$primary_dpars) next
    # an ordinal mixture's component k is centered on its own mu<k>
    if (!is.null(dpar) && !identical(lp[["dpar"]], dpar)) next
    # bf(center = FALSE): brms's thresholds are then the uncentered ones
    if (isFALSE(lp[["center"]])) return(NULL)
    X <- lp[["X"]]
    np <- lp[["n_param_cols"]] %||% 0L
    if (is.null(X) || !nrow(X) || np < 1L) return(NULL)
    k <- seq_len(np)
    m <- as.numeric(Matrix::colMeans(X[, k, drop = FALSE]))
    keep <- which(m != 0)
    if (!length(keep)) return(NULL)
    return(list(comp = lp[["par"]], idx = lp[["idx"]][k[keep]],
                w = -m[keep]))
  }
  NULL
}

#' Where the density of one class b / Intercept specification sits:
#' `scale`, the `link` a natural placement needs, and the centering
#' `offset`.
#'
#' The log link is the case class `"sd"` already implements exactly
#' (`exp()` with the coefficient as its log-Jacobian), so it reuses that
#' path rather than a parallel one; the identity link makes natural and
#' link scale the same quantity; every other link goes through the link
#' object's own `linkinv` and `mu_eta`.
#'
#' @noRd
coef_placement <- function(s, tg) {
  ctr <- tg$center
  if (!isTRUE(s$natural)) {
    return(list(scale = "internal", link = NULL, offset = ctr))
  }
  nm <- tg$link$name %||% "identity"
  if (identical(nm, "log")) {
    return(list(scale = "sd", link = NULL, offset = ctr))
  }
  if (identical(nm, "identity")) {
    return(list(scale = "internal", link = NULL, offset = ctr))
  }
  list(scale = "natural", link = tg$link, offset = ctr)
}

#' The refusal of `lb`/`ub` on a centered intercept (backlog 5646).
#'
#' brms 2.23.0 bounds class `"Intercept"` on its temporary intercept for
#' centered predictors (`real<lower=3> Intercept;`, and
#' `Intercept_sigma` under `sigma ~ x`; dev/priors2-brms.R, I1, I2,
#' I4), and frmtmb's own `"Intercept"` density reads that intercept
#' too. frm() holds the intercept at zero, so a box there bounded
#' another number: with `x = z + 10` and `lb = 3`, the intercept at
#' zero sat at 3.0000 and the slope fell to 0.2078 from lm()'s 0.4055,
#' where brms's bound binds nothing (dev/priors2-frm.R, I0 and I1). A
#' bound on the centered intercept is a linear constraint on the
#' parameters frm() holds, which its box cannot express, so it is
#' refused rather than read as another bound.
#'
#' @noRd
centered_bound_refusal <- function(s) {
  dp <- s$dpar %||% ""
  paste0("lb/ub on class = \"Intercept\"",
         if (nzchar(dp)) paste0(", dpar = \"", dp, "\""),
         " is a bound on the intercept at the means of the predictors, ",
         "which is where brms puts it (its temporary intercept for ",
         "centered predictors) and what this class's density reads. ",
         "frm() holds the intercept at zero, and a box on it would bound ",
         "a different number, so the bound is refused. Center the ",
         "predictors, which makes the two intercepts one; or bound the ",
         "intercept at zero, frmtmb's own spelling: bf(..., center = ",
         "FALSE) with class = \"b\", coef = \"Intercept\"")
}

#' Does brms's centering offset `off` (lp_center_offset()) move the
#' intercept by more than rounding? A column whose mean is within
#' `sqrt(.Machine$double.eps)` of its standard deviation is centered
#' already, as `scale()` leaves it (a mean near 1e-17), and there the
#' bound on the intercept at zero is brms's bound, so it is not refused.
#'
#' @noRd
center_offset_material <- function(frame, off) {
  if (is.null(off) || !length(off$idx)) return(FALSE)
  for (lp in frame[["linpreds"]]) {
    if (!identical(lp[["par"]], off$comp)) next
    j <- match(off$idx, lp[["idx"]])
    if (anyNA(j)) next
    X <- lp[["X"]][, j, drop = FALSE]
    s <- apply(as.matrix(X), 2L, stats::sd)
    return(any(abs(off$w) > sqrt(.Machine$double.eps) * s))
  }
  TRUE
}

#' Does this distributional parameter have a PREDICTOR, in the sense
#' that decides which of the two brms spellings applies to it?
#'
#' brms's rule is "did the model write a formula for it", not "does the
#' design have more than an intercept": `bf(y ~ x, sigma ~ 1)` declares
#' `Intercept_sigma` and retires `sigma`, exactly as `sigma ~ x` does.
#' Its design is a single intercept column, identical to the one an
#' unwritten `sigma` gets, so the frame cannot tell them apart. The
#' spec can: `plain_dpar()` (R/parse.R) builds an unwritten dpar out of
#' four slots, where a written formula goes through `parse_linpred()`
#' and carries its special-term slots as well.
#'
#' The structural tests come first so that a dpar which is predicted on
#' any reading stays predicted even if that record ever changes shape.
#'
#' @noRd
dpar_has_predictor <- function(spec, lp) {
  X <- lp[["X"]]
  if (!is.null(X) && ncol(X) > 1L) return(TRUE)
  # `sigma ~ 0 + Intercept` is a predictor with one class "b"
  # coefficient in brms, not the scalar a class "sigma" prior names
  if (isFALSE(lp[["center"]])) return(TRUE)
  if (!is.null(lp[["Z"]])) return(TRUE)
  if (length(lp[["smooths"]] %||% list())) return(TRUE)
  if (length(lp[["gps"]] %||% list())) return(TRUE)
  if (length(lp[["mo"]] %||% list())) return(TRUE)
  dp <- spec$responses[[lp[["resp"]]]]$dpars[[lp[["dpar"]]]]
  "acterms" %in% names(dp %||% list())
}

#' Why a dpar-addressed specification does not fit this model's shape,
#' or `NULL`.
#'
#' The two brms spellings for a distributional parameter are mutually
#' exclusive BY MODEL SHAPE, and frmtmb now says the same:
#' `class = "sigma"` is a density on sigma itself and needs a sigma
#' with no predictor; `class = "Intercept", dpar = "sigma"` is a
#' density on the link-scale intercept of sigma's linear predictor and
#' needs a sigma that has one. brms refuses each on the other's model
#' ("The following priors do not correspond to any model parameter"),
#' and refusing by name is what keeps a ported script from silently
#' meaning something else.
#'
#' @noRd
dpar_shape_refusal <- function(fit, s) {
  dp <- s$dpar %||% ""
  if (!nzchar(dp) || !s$class %in% c("b", "Intercept")) return(NULL)
  if (nzchar(s$nlpar %||% "")) return(NULL)
  frame <- fit$frame
  lps <- Filter(function(lp) {
    identical(lp[["dpar"]], dp) &&
      (!nzchar(s$resp %||% "") || identical(lp[["resp"]], s$resp))
  }, frame[["linpreds"]])
  nat <- isTRUE(s$natural)
  # a nonlinear parameter has a linear predictor like a dpar, and would
  # otherwise be told it "has a predictor of its own", which is true and
  # not the sentence a user who wrote class = "ult" needs
  if (nat && dp %in% model_nlpars(fit$spec)) {
    return(paste0("class = \"", dp, "\" names a NONLINEAR parameter of ",
                  "this model, whose coefficients are class = \"b\" ",
                  "with nlpar = \"", dp, "\", the intercept among them, ",
                  "as brms lists them. A class of its own belongs to a ",
                  "distributional parameter"))
  }
  spelling <- if (nat) {
    paste0("class = \"", dp, "\"")
  } else {
    paste0("class = \"", s$class, "\", dpar = \"", dp, "\"")
  }
  if (!length(lps)) {
    have <- unique(vapply(frame[["linpreds"]], function(lp) {
      lp[["dpar"]]
    }, ""))
    ac_cls <- autocor_seam_classes(frame)
    return(paste0(spelling, " names no distributional parameter of ",
                  "this model. It has ", paste(have, collapse = ", "),
                  if (length(ac_cls)) {
                    paste0(". Its residual correlation terms take ",
                           paste0("class = \"", ac_cls, "\"",
                                  collapse = ", "))
                  },
                  ". frmtmb's own classes are ",
                  paste(frmtmb_prior_classes, collapse = ", ")))
  }
  for (lp in lps) {
    if (!is.null(lp[["equate"]])) {
      return(paste0(spelling, ": ", dp, " is equated to ", lp[["equate"]],
                    " in this model, so it holds no parameter of its own. ",
                    "Address ", lp[["equate"]], " instead"))
    }
    if (!is.null(lp[["constant"]])) {
      return(paste0(spelling, ": ", dp, " is fixed at ",
                    format(lp[["constant"]]), " in this model, so it ",
                    "holds no parameter a prior can reach. Drop the ",
                    "constant from bf() to estimate it"))
    }
    if (!is.null(lp[["nl_body"]])) {
      return(paste0(spelling, ": ", dp, " is computed by an nlf() body ",
                    "here, so it has no coefficient of its own. Prior ",
                    "the parameters the body is written from instead"))
    }
    # a location parameter always has the main formula, even when that
    # formula is an intercept only, so it takes the Intercept spelling
    pred <- lp[["dpar"]] %in%
      fit$spec$responses[[lp[["resp"]]]]$primary_dpars ||
      dpar_has_predictor(fit$spec, lp)
    link <- lp[["link"]]$name %||% "identity"
    # the third spelling brms decides by model shape. `dpar ~ 1` gives
    # the parameter a predictor, so it takes the Intercept spelling,
    # but it gives it no population-level SLOPES, so class "b" there
    # addresses an empty set. An empty match is silent: the penalty was
    # bit-identical to no prior at all, which is the one failure this
    # gate exists to prevent
    if (identical(s$class, "b") && pred &&
          !length(setdiff(colnames(lp[["X"]]) %||% character(0),
                          "(Intercept)"))) {
      return(paste0("class = \"b\", dpar = \"", dp, "\" addresses the ",
                    "population-level slopes of ", dp,
                    "'s linear predictor, and this model's ", dp,
                    " predictor is an intercept only, so it has none. ",
                    "The prior brms takes there is ",
                    "class = \"Intercept\", dpar = \"", dp,
                    "\", a density on the ", link, "-scale intercept; ",
                    "give ", dp, " a predictor to have slopes to prior"))
    }
    if (nat && pred) {
      return(paste0("class = \"", dp, "\" is a density on ", dp,
                    " itself, which brms accepts only where ", dp,
                    " has no predictor of its own. This model gives ",
                    dp, " one, so the prior brms takes there is ",
                    "class = \"Intercept\", dpar = \"", dp,
                    "\", a density on the ", link, "-scale intercept ",
                    "of that predictor"))
    }
    if (!nat && !pred) {
      if (identical(s$class, "Intercept")) {
        return(paste0("class = \"Intercept\", dpar = \"", dp, "\" is a ",
                      "density on the ", link, "-scale intercept of ",
                      dp, "'s linear predictor, which brms accepts ",
                      "only where ", dp, " has one. This model writes ",
                      "no ", dp, " formula, so the prior brms takes ",
                      "there is class = \"", dp, "\", a density on ",
                      dp, " itself. Write ", dp, " ~ 1 in bf() to have ",
                      "a link-scale intercept to prior"))
      }
      return(paste0("class = \"b\", dpar = \"", dp, "\" addresses ", dp,
                    "'s slopes, and this model gives ", dp,
                    " no predictor, so it has none. Write class = \"",
                    dp, "\" for a density on ", dp,
                    " itself, or give ", dp, " a formula in bf()"))
    }
  }
  NULL
}

#' A user-facing bound carried onto the internal parameter the box
#' actually constrains.
#'
#' @noRd
internal_bound <- function(v, pm, which) {
  if (identical(pm$scale, "internal")) return(v)
  is_sd <- identical(pm$scale, "sd")
  lf <- if (is_sd) log else pm$link$linkfun
  b <- suppressWarnings(as.numeric(lf(v)))
  if (is.finite(b)) {
    return(bound_inside(b, v, if (is_sd) exp else pm$link$linkinv, which))
  }
  # the bound lies outside the parameter's own support. Below it a lower
  # bound constrains nothing, which is exactly brms's lb = 0 on a
  # log-linked dispersion parameter; an upper bound there would be an
  # empty box and is a question about intent rather than a number to
  # invent
  if (identical(which, "lb") && isTRUE(b == -Inf)) return(-Inf)
  # a NaN says only that v is outside the support, not on which side:
  # qlogis(2) is NaN as qlogis(-1) is, and zi lb = 2 was dropped without
  # a word where it is an empty box (review of lane priors2)
  if (identical(which, "lb") && is.nan(b)) {
    li <- if (is_sd) exp else pm$link$linkinv
    big <- .Machine$double.xmax
    floor_v <- suppressWarnings(min(as.numeric(li(c(-big, big)))))
    if (isTRUE(v <= floor_v)) return(-Inf)
  }
  # isTRUE(), because a bound outside the support maps to NaN and
  # `NaN == Inf` is NA, which would make the `if` itself the error
  # instead of the sentence below
  if (identical(which, "ub") && isTRUE(b == Inf)) return(Inf)
  frm_stop(which, " = ", v, " is outside the support of the parameter this ",
           "prior is about, so it describes an empty box", call. = FALSE)
}

#' An internal bound `b`, moved inward until the inverse link takes it
#' inside the user's bound `v`. Rounding through the link can land one
#' ulp outside: `plogis(qlogis(0.3))` is 0.30000000000000004, past the
#' end of `uniform(0, 0.3)`, where the density is 0, so a fit whose
#' maximum is at the bound stopped short with code 1 (backlog 5027; 37
#' of 99 ends land outside through the logit, 11 of 100 through the
#' log, dev/priors2-ulp.R). Where the inverse link is flat in ulps of
#' `b`, near 1 through the logit, one ulp of `v` takes many of `b`, so
#' the step doubles until it lands inside (a first version stepped one
#' ulp 64 times and left 61 of 602 such ends outside, review of lane
#' priors2, F3), and a bisection then takes the inside point nearest
#' `b`. A bound no internal value maps inside is refused by name.
#'
#' @noRd
bound_inside <- function(b, v, linkinv, which) {
  inside <- function(x) {
    y <- suppressWarnings(as.numeric(linkinv(x)))
    if (identical(which, "lb")) isTRUE(y >= v) else isTRUE(y <= v)
  }
  if (inside(b)) return(b)
  sgn <- if (identical(which, "lb")) 1 else -1
  step <- max(abs(b) * .Machine$double.eps, 2^-1074)
  out <- b
  x <- NA_real_
  while (is.finite(step)) {
    cand <- b + sgn * step
    if (inside(cand)) {
      x <- cand
      break
    }
    out <- cand
    step <- 2 * step
  }
  if (is.na(x)) {
    frm_stop(which, " = ", format(v, digits = 17), " cannot be carried ",
             "through the link: no value of the internal parameter maps ",
             "inside it, so the box would hold the parameter outside the ",
             "bound written", call. = FALSE)
  }
  # the inside point nearest b, between the last step outside and x
  repeat {
    mid <- (out + x) / 2
    if (mid == out || mid == x) break
    if (inside(mid)) x <- mid else out <- mid
  }
  x
}

#' Log density of one prior entry value (AD-safe), with the change of
#' variables and the centering offset the entry asks for.
#'
#' @noRd
prior_logdens <- function(x, dist, scale, link = NULL, offset = 0) {
  jac <- 0
  if (identical(scale, "ordthres")) {
    # (tau_1, log increments) -> the thresholds, which is the map Stan's
    # `ordered` type applies, so its log-Jacobian is the sum of the
    # increments. The centering shift comes after the map, because the
    # quantity brms priors is the CENTERED threshold vector
    "[<-" <- RTMB::ADoverload("[<-")
    K1 <- length(x)
    tau <- rep(x[1], K1)
    if (K1 > 1L) {
      for (k in 2:K1) tau[k] <- tau[k - 1] + exp(x[k])
      jac <- sum(x[-1])
    }
    return(sum(prior_base_logdens(tau + offset, dist)) + jac)
  }
  # brms's Intercept prior is about the intercept at the predictor
  # MEANS; the tape carries the intercept at zero. The map between them
  # is unit triangular, so the shift enters the density and nothing
  # enters the Jacobian
  if (length(offset) && !identical(offset, 0)) x <- x + offset
  if (identical(scale, "sd")) {
    jac <- x          # theta = log sd; add the Jacobian
    x <- exp(x)
  } else if (identical(scale, "natural")) {
    # the same change of variables for a link that is not the log: the
    # density belongs to the dpar, and the tape carries its link-scale
    # coefficient
    jac <- natural_log_jacobian(x, link)
    x <- link$linkinv(x)
  }
  # a density written about a TRANSFORMED parameter (an AR coefficient,
  # a cosy correlation): evaluate it at the natural value and add the
  # map's log Jacobian, the same change of variables "sd" performs
  # inline above. One number for the whole segment, because the map is
  # not elementwise.
  if (identical(dist$kind, "trans")) {
    return(sum(prior_base_logdens(ac_trans_value(x, dist$trans),
                                  dist$inner)) +
             ac_trans_logjac(x, dist$trans))
  }
  prior_base_logdens(x, dist) + jac
}

#' The log Jacobian of a natural-scale density's link, `log |mu_eta|`.
#' A logit link's `mu_eta` is `p (1 - p)`, which is exactly 0 once
#' `plogis(eta)` rounds to 1, past `eta` near 37, so its log was -Inf
#' there: a mode on that side (an `rdm()` ndt fraction at 1 under
#' `ndt_group()`, dev/sampleprior-rdm2.R) had an infinite objective and
#' no chain could start. The logit and frmtmb.eam's scaled logit take it
#' as `log(top) - log1p(exp(-eta)) - log1p(exp(eta))`, which is finite
#' for every `eta`, as Stan's `log_inv_logit() + log1m_inv_logit()` is.
#'
#' @noRd
natural_log_jacobian <- function(x, link) {
  nm <- link$name %||% ""
  if (identical(nm, "logit") || startsWith(nm, "scaled_logit")) {
    top <- if (identical(nm, "logit")) 1 else link$linkinv(Inf)
    return(log(top) - RTMB::logspace_add(0 * x, -x) -
             RTMB::logspace_add(0 * x, x))
  }
  log(abs(link$mu_eta(x)))
}

#' The density itself, with no change of variables.
#'
#' @noRd
prior_base_logdens <- function(x, dist) {
  # NaN where `v` is below 0 and exactly 0 at and above it: the support
  # is CLOSED, as Stan's is, so a value a link rounds onto the edge
  # (plogis(40) is 1) or a mode on it keeps the density's value there.
  # The 1e-300 is absorbed by any |v| above 1e-284, which leaves the
  # guard nan_unless_pos() itself except at the edge, where its gradient
  # is still 0 (rtmb-pitfalls item 22: NaN only for subnormal arguments)
  support_guard <- function(v) nan_unless_pos(v + 1e-300)
  if (identical(dist$kind, "vec")) {
    # one density per element of a threshold vector, NULL for an
    # element with none (a coef row without a class-wide row)
    out <- 0
    for (k in seq_along(dist$dists)) {
      if (!is.null(dist$dists[[k]])) {
        out <- out + prior_base_logdens(x[k], dist$dists[[k]])
      }
    }
    return(out)
  }
  switch(dist$kind,
    normal = RTMB::dnorm(x, dist$location, dist$scale, log = TRUE),
    t = RTMB::dt((x - dist$location) / dist$scale, df = dist$df,
                 log = TRUE) - log(dist$scale),
    # each density with a bounded support is NaN outside it on the tape
    # too (support_guard()): (shape - 1) * log(x) at shape 1 is a
    # constant-zero operand the tape folds, and exponential() had no
    # guard at all (dev/rtmb-pitfalls.md, item 22)
    exponential = log(dist$rate) - dist$rate * x + support_guard(x),
    # written through logspace_add rather than log1p(exp(-z)), which
    # overflows in the lower tail exactly where brms's logistic(0, 1) on
    # a mixture proportion is doing its work
    logistic = {
      z <- (x - dist$location) / dist$scale
      -z - log(dist$scale) - 2 * RTMB::logspace_add(0 * z, -z)
    },
    gamma = dist$shape * log(dist$rate) - lgamma(dist$shape) +
      (dist$shape - 1) * log(x) - dist$rate * x + support_guard(x),
    # brms's inv_gamma(shape, scale) is Stan's, so the second argument
    # is the SCALE of the inverse gamma, which is the rate of the gamma
    # on 1/x. Written out rather than through dgamma(1/x) so the tape
    # carries one expression instead of a reciprocal and a correction
    inv_gamma = dist$shape * log(dist$scale) - lgamma(dist$shape) -
      (dist$shape + 1) * log(x) - dist$scale / x + support_guard(x),
    # log1p rather than log(1 - x): a zi or hu near one is exactly where
    # brms's beta(1, 1) is doing its work, and that is where log(1 - x)
    # loses its last digits
    beta = (dist$shape1 - 1) * log(x) +
      (dist$shape2 - 1) * log1p(-x) -
      (lgamma(dist$shape1) + lgamma(dist$shape2) -
         lgamma(dist$shape1 + dist$shape2)) +
      support_guard(x) + support_guard(1 - x),
    # NaN outside the interval, where brms's lb and ub reject the value.
    # The guard has no constant operand, which the tape would fold away
    # (dev/rtmb-pitfalls.md, item 22)
    uniform = -log(dist$upper - dist$lower) +
      support_guard(x - dist$lower) + support_guard(dist$upper - x),
    lognormal = RTMB::dnorm(log(x), dist$location, dist$scale,
                            log = TRUE) - log(x) + support_guard(x),
    # a JOINT density over a whole correlation, so `x` is the block's
    # correlation segment and the value is one number, not one per
    # element (see lkj_logdens)
    lkj = lkj_logdens(x, dist),
    # a JOINT density over a mo() simplex's chart coordinates, one number
    dirichlet = dirichlet_logdens(x, dist),
    # brms's (flat): no density on the parameter the class names, so
    # the sampled density on the internal one is the change of
    # variables alone (the caller's `jac`). frmtmb.sample's
    # prior = "flat" and the (flat) defaults write it
    flat = 0 * x
  )
}

#' Prior density objects
#'
#' The density objects [set_prior()] takes as its `prior` argument, the
#' same densities its strings parse into:
#' `set_prior(prior_normal(0, 5), class = "b")` is
#' `set_prior("normal(0, 5)", class = "b")`. A density is put on a
#' parameter only through [set_prior()]'s classes, which are brms's, so
#' each parameter has one prior slot. The named list of these objects
#' that `frm(prior = )` took until this release, keyed by internal
#' parameter names, was a second slot on the same parameters, and is
#' refused.
#'
#' @param location,scale,df Prior parameters. `scale` is also the
#'   second argument of `prior_inv_gamma()`, brms's
#'   `inv_gamma(shape, scale)`.
#' @return A `frmtmb_prior` object.
#' @seealso [set_prior()], which puts these densities on parameters.
#' @examples
#' # the objects themselves are cheap descriptions
#' prior_normal(0, 2)
#' prior_t(df = 3, location = 0, scale = 1)
#'
#' set.seed(9)
#' dd <- data.frame(x = rnorm(80), g = factor(rep(1:8, 10)))
#' dd$y <- rnorm(80, 1 + 0.5 * dd$x + rnorm(8, 0, 0.5)[dd$g], 1)
#'
#' # a density object in place of the string, on brms's classes
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd,
#'            prior = set_prior(prior_normal(0, 5), class = "b") +
#'              set_prior(prior_t(3, 0, 1), class = "sd"))
#' prior_summary(fit)
#' @name frmtmb-priors
NULL

#' @rdname frmtmb-priors
#' @export
prior_normal <- function(location = 0, scale = 1) {
  # a length-2 location built a prior that recycled against the whole
  # parameter block it was attached to, and `stopifnot(scale > 0)`
  # reported a negative scale as "scale > 0 is not TRUE", which names
  # the test rather than the argument
  check_number(location, "location")
  check_positive(scale, "scale")
  structure(list(kind = "normal", location = location, scale = scale),
            class = "frmtmb_prior")
}

#' @rdname frmtmb-priors
#' @export
prior_t <- function(df = 3, location = 0, scale = 1) {
  check_positive(df, "df")
  check_number(location, "location")
  check_positive(scale, "scale")
  structure(list(kind = "t", df = df, location = location, scale = scale),
            class = "frmtmb_prior")
}

#' @rdname frmtmb-priors
#' @export
prior_logistic <- function(location = 0, scale = 1) {
  check_number(location, "location")
  check_positive(scale, "scale")
  structure(list(kind = "logistic", location = location, scale = scale),
            class = "frmtmb_prior")
}

#' @param shape,rate Gamma prior parameters, brms's spelling
#'   (`gamma(shape, rate)`), both positive. The density has support on
#'   the positive line, so it belongs to a quantity that lives there: a
#'   brms `shape`, `phi`, `nu` or `kappa` row, which arrives on the
#'   parameter's own scale.
#' @rdname frmtmb-priors
#' @export
prior_gamma <- function(shape = 1, rate = 1) {
  check_positive(shape, "shape")
  check_positive(rate, "rate")
  structure(list(kind = "gamma", shape = shape, rate = rate),
            class = "frmtmb_prior")
}

#' The inverse gamma has support on the positive line, so it belongs to
#' a quantity that lives there: brms's default on a `shape` parameter
#' and on a `gp()` length-scale. Its `scale` is brms's second
#' `inv_gamma(shape, scale)` argument, documented with the other scale
#' parameters above rather than a second time here, which R CMD check
#' reads as a duplicated argument.
#'
#' @rdname frmtmb-priors
#' @export
prior_inv_gamma <- function(shape = 1, scale = 1) {
  check_positive(shape, "shape")
  check_positive(scale, "scale")
  structure(list(kind = "inv_gamma", shape = shape, scale = scale),
            class = "frmtmb_prior")
}

#' @param shape1,shape2 Beta prior parameters, both positive. The
#'   density has support on `(0, 1)`, so it belongs to a quantity that
#'   lives there: brms's default on a zero-inflation `zi` or a hurdle
#'   `hu`, which reach it through their logit link.
#' @rdname frmtmb-priors
#' @export
prior_beta <- function(shape1 = 1, shape2 = 1) {
  check_positive(shape1, "shape1")
  check_positive(shape2, "shape2")
  structure(list(kind = "beta", shape1 = shape1, shape2 = shape2),
            class = "frmtmb_prior")
}

#' @param eta LKJ shape. `1` is uniform over correlation matrices,
#'   larger values concentrate toward the identity, and `0 < eta < 1`
#'   pushes toward the boundary.
#' @rdname frmtmb-priors
#' @export
prior_lkj <- function(eta = 1) {
  if (!is.numeric(eta) || length(eta) != 1L || !is.finite(eta) ||
      eta <= 0) {
    frm_stop("prior_lkj(eta =) takes one finite positive number; eta = 1 ",
             "is uniform over correlation matrices", call. = FALSE)
  }
  structure(list(kind = "lkj", eta = eta), class = "frmtmb_prior")
}

#' @param alpha Dirichlet concentrations, positive: one number for every
#'   weight of the simplex, or one per weight. brms's
#'   `dirichlet(alpha)`, the density of a `mo()` simplex (class
#'   `"simo"`); `alpha = 1` is uniform on the simplex.
#' @rdname frmtmb-priors
#' @export
prior_dirichlet <- function(alpha = 1) {
  if (!is.numeric(alpha) || !length(alpha) || anyNA(alpha) ||
        any(!is.finite(alpha)) || any(alpha <= 0)) {
    frm_stop("prior_dirichlet(alpha =) takes finite positive ",
             "concentrations, one for every weight or one per weight; ",
             "alpha = 1 is uniform on the simplex", call. = FALSE)
  }
  structure(list(kind = "dirichlet", alpha = as.numeric(alpha)),
            class = "frmtmb_prior")
}

#' The concentrations of a `"dirichlet(...)"` string: a number or a
#' vector written with `c()`, as brms takes them. The argument is read
#' as a number, never evaluated as R code.
#'
#' @noRd
parse_dirichlet_arg <- function(prior) {
  inner <- sub("^\\s*dirichlet\\s*[(](.*)[)]\\s*$", "\\1", prior)
  inner <- sub("^\\s*c\\s*[(](.*)[)]\\s*$", "\\1", inner)
  vals <- suppressWarnings(as.numeric(strsplit(inner, ",",
                                               fixed = TRUE)[[1L]]))
  if (identical(inner, prior) || !length(vals) || anyNA(vals)) {
    frm_stop("Cannot parse prior '", prior, "'; a Dirichlet is written ",
             "\"dirichlet(1)\" or \"dirichlet(c(2, 1, 1))\"", call. = FALSE)
  }
  vals
}

# ------------------------------------------------- the Dirichlet ------
#
# brms puts `dirichlet(alpha)` on the weights `w` of a mo() simplex,
#   log p(w) = lgamma(sum a) - sum lgamma(a) + sum (a_k - 1) log w_k,
# a density on the D - 1 free weights. frmtmb holds the simplex in a
# chart of D - 1 coordinates `z` (mo_simplex()), so the prior on `z` is
# that density times the Jacobian of the chart, and each chart has its
# own:
#
# SOFTMAX (frmtmb.sample's sampler): w = exp(c(0, z)) / sum(.). The
#   Jacobian of z -> (w_2, ..., w_D) is prod(w), so
#     log p(z) = lgamma(sum a) - sum lgamma(a) + sum a_k log w_k,
#   which at a = 1 is mo_simplex_nlp()'s lgamma(D) + sum(log w).
#
# STEREOGRAPHIC (the fit's chart): z is the stereographic projection of
#   a point u of the unit sphere in R^D from the pole -(1, ..., 1) /
#   sqrt(D), and w = u^2. The projection is conformal with factor
#   2 / (1 + |z|^2), so the sphere's surface element is
#   (2 / (1 + |z|^2))^(D - 1) dz. On one orthant of the sphere, the
#   map u -> w has dw = 2^(D - 1) prod |u_k| dS: the uniform density on
#   the sphere carried to the simplex is Dirichlet(1/2, ..., 1/2), whose
#   normalizer pi^(D/2) / Gamma(D/2) against the sphere's area
#   2 pi^(D/2) / Gamma(D/2) over 2^D orthants gives the constant. The
#   chart covers the sphere once and the simplex 2^D times, one sheet
#   per orthant, so the density on z that integrates to one is
#     log p(z) = log p(w) + sum log|u_k| + (D - 1) log 4
#                - (D - 1) log(1 + |z|^2) - D log 2
#              = C + sum (2 a_k - 1) log|u_k| - (D - 1) log(1 + |z|^2)
#                + (D - 2) log 2.
#   A weight at a face is u_k = 0, so with a_k < 1/2 the density is
#   unbounded there and a MAP fit has no maximum; frm() refuses it.
#   dev/moparity-dirichlet-jac.R checks both Jacobians against finite
#   differences and the normalization by integration.

#' Refuse a MAP fit whose Dirichlet has no maximum in the fit's chart.
#'
#' In the stereographic chart a weight's factor is `|u_k|^(2 a_k - 1)`
#' (see above), unbounded at the face `u_k = 0` when `a_k < 1/2`: the
#' posterior density of the coordinates has no mode, and the optimizer
#' would run to the face and report the infinite density's location as
#' an estimate. frmtmb.sample's `frm_sample()` samples the same prior
#' in softmax coordinates, where it is proper and bounded.
#'
#' @noRd
check_map_dirichlet <- function(entries) {
  for (e in entries) {
    d <- e$dist
    if (!identical(d$kind, "dirichlet") || !is.null(d$chart)) next
    if (any(d$alpha < 0.5)) {
      frm_stop("A dirichlet() prior with a concentration below 1/2 (",
               prior_dist_string(d), ") has no maximum: its density is ",
               "unbounded where a weight is 0, so a MAP fit has no ",
               "estimate to report. Use concentrations of 1/2 or more, ",
               "or sample the posterior with frmtmb.sample's frm_sample()",
               call. = FALSE)
    }
  }
  invisible(entries)
}

#' The resolved Dirichlet the objective evaluates on one simplex's
#' coordinates: the concentrations, recycled to the simplex's `D`
#' weights, and the chart the coordinates are in.
#'
#' @noRd
dirichlet_dist <- function(alpha, D, chart = NULL) {
  a <- if (length(alpha) == 1L) rep(alpha, D) else alpha
  structure(list(kind = "dirichlet", alpha = a, D = D, chart = chart,
                 lognorm = lgamma(sum(a)) - sum(lgamma(a))),
            class = "frmtmb_prior")
}

#' The Dirichlet log density of one simplex's chart coordinates `z`,
#' Jacobian included (AD-safe). One number for the whole simplex.
#'
#' @noRd
dirichlet_logdens <- function(z, dist) {
  "c" <- RTMB::ADoverload("c")
  a <- dist$alpha
  D <- dist$D
  # one weight, fixed at 1: no coordinate and a density of 1
  if (D < 2L) return(0)
  if (identical(dist$chart, "softmax")) {
    # the reference component's log ratio is 0; a mo() simplex has it
    # first, a mixture's weights where the family puts it (`ref`)
    ref <- dist$ref %||% 1L
    v <- if (ref <= 1L) {
      c(0, z)
    } else if (ref > length(z)) {
      c(z, 0)
    } else {
      c(z[seq_len(ref - 1L)], 0, z[seq.int(ref, length(z))])
    }
    lse <- v[1L]
    for (k in seq_along(v)[-1L]) lse <- RTMB::logspace_add(lse, v[k])
    # log w = v - lse, computed without forming w
    return(dist$lognorm + sum(a * (v - lse)))
  }
  P <- -1 / sqrt(D)
  r2 <- sum(z * z)
  u <- (2 * as.vector(mo_sphere_basis(D) %*% z) + (r2 - 1) * P) / (r2 + 1)
  out <- dist$lognorm - (D - 1) * log(1 + r2) + (D - 2) * log(2)
  # a_k = 1/2 has no factor in u_k, and writing 0 * log(0) at a face
  # would be NaN; `a` is a constant, so this is settled at tape build
  for (k in which(2 * a - 1 != 0)) {
    out <- out + (2 * a[k] - 1) * log(abs(u[k]))
  }
  out
}

# ------------------------------------------------- the LKJ prior ------
#
# THE DENSITY, ON FRMTMB'S OWN PARAMETERS. LKJ(eta) is the density
# `p(C) = c_d(eta)^-1 det(C)^(eta - 1)` over d x d correlation matrices;
# `eta = 1` is uniform over them. frmtmb never holds `C`. It holds `t`,
# the strictly-lower entries of a unit-diagonal lower-triangular matrix
# whose rows are then normalized (us_chol_L()), so the prior has to be
# carried onto `t` with the Jacobian of that map, and the result is what
# is implemented here. The derivation, in three steps:
#
# 1. ON THE CHOLESKY FACTOR. With `C = L L'`, `L` lower-triangular with
#    positive diagonal and unit-norm rows, the Jacobian of the map from
#    the strict lower triangle of `C` to that of `L` is
#    `prod_{i>=2} L_ii^(d - i)`, so
#      p(L) = c_d(eta)^-1 prod_{i>=2} L_ii^(d - i + 2 eta - 2),
#    using `det(C) = prod L_ii^2`. That is Stan's
#    `lkj_corr_cholesky_lpdf`, and it is the standard route.
#
# 2. FROM L TO t, ROW BY ROW. Row `i` of frmtmb's unnormalized matrix is
#    `(t_i, 1, 0, ...)` with `t_i` of length `m = i - 1`, so row `i` of
#    `L` is that vector over `sqrt(1 + ||t_i||^2)` and
#      L_ii = (1 + ||t_i||^2)^(-1/2).
#    The free entries of row `i` of `L` are `u_i = t_i / sqrt(1 + s)`,
#    `s = ||t_i||^2`, whose Jacobian matrix is
#    `(1 + s)^(-1/2) (I - t_i t_i' / (1 + s))`, with determinant
#      (1 + s)^(-m/2) * (1 - s/(1 + s)) = (1 + s)^(-(m + 2)/2)
#                                       = L_ii^(m + 2) = L_ii^(i + 1).
#
# 3. THE PRODUCT. Row `i` therefore contributes
#    `L_ii^(d - i + 2 eta - 2) * L_ii^(i + 1) = L_ii^(2 eta + d - 1)`:
#    the exponent is the SAME for every row, and with
#    `log L_ii = -log(1 + ||t_i||^2)/2` the whole log density is
#
#      log p(t) = -(eta + (d - 1)/2) * sum_i log(1 + ||t_i||^2)
#                 - sum_i log Z_i.
#
#    `Z_i` normalizes row `i` on its own, because the rows are
#    independent under LKJ: `p(u_i) ∝ (1 - ||u_i||^2)^(a_i - 1)` on the
#    unit ball of R^m with `a_i = eta + (d - i)/2`, and
#    `int (1 - ||u||^2)^(a-1) du = pi^(m/2) Gamma(a) / Gamma(a + m/2)`,
#    which gives `Z_i = pi^((i-1)/2) Gamma(eta + (d-i)/2) /
#    Gamma(eta + (d-1)/2)`. Their product IS the published `c_d(eta)`
#    (checked to 1e-15 against the LKJ 2009 closed form for d = 2..5,
#    tests/testthat/test-lkj.R).
#
# THE d = 2 CHECK, closed form: `rho = t / sqrt(1 + t^2)`, so
# `p(t) = (1 + t^2)^-(eta + 1/2) / (2^(2 eta - 1) B(eta, eta))`, which at
# `eta = 1` is `(1 + t^2)^(-3/2)` and is uniform on rho. Flat on `t`, by
# the same change of variables, is `(1 - rho^2)^(-3/2)`: improper, all
# its mass at |rho| = 1, which is what the LKJ prior replaces.
#
# THE ONE-PARAMETER STRUCTURES (cs, homcs, ar1, hetar1) hold a single
# bounded correlation instead of a whole matrix, so there is no matrix
# for the density above to be about. They take the d = 2 form,
# `p(rho) ∝ (1 - rho^2)^(eta - 1)`, which is the LKJ marginal, with each
# structure's own Jacobian: `rho = t/sqrt(1 + t^2)` for ar1 (identical to
# the d = 2 case above), and the scaled logistic onto `(-1/(d-1), 1)` for
# cs, whose normalizer picks up the mass LKJ puts below `-1/(d-1)`.

#' `sum_i log Z_i`: the log of the LKJ normalizing constant for
#' dimension `d`, assembled from the per-row constants of the derivation
#' above.
#'
#' @noRd
lkj_lognorm <- function(eta, d) {
  if (d < 2L) return(0)
  i <- seq_len(d - 1L) + 1L
  sum((i - 1) / 2 * log(pi) + lgamma(eta + (d - i) / 2) -
        lgamma(eta + (d - 1) / 2))
}

#' The positions of the correlation segment belonging to each ROW of the
#' Cholesky factor. `L[lower.tri(L)] <- t` fills column-major, so the
#' entries of one row are not contiguous.
#'
#' @noRd
lkj_rows <- function(d) {
  ii <- row(diag(d))[lower.tri(diag(d))]
  lapply(seq_len(d - 1L) + 1L, function(i) which(ii == i))
}

#' The internal prior object the objective evaluates: the user's `eta`
#' plus everything about the block's map that does not depend on the
#' parameters, computed once here so the taped density is arithmetic
#' only.
#'
#' @noRd
lkj_dist <- function(eta, spec, flat = FALSE) {
  d <- spec$d
  if (isTRUE(flat) && !identical(spec$kind, "chol")) {
    # one correlation: flat on it is the LKJ density with eta = 1
    return(lkj_dist(1, spec))
  }
  out <- list(kind = "lkj", eta = eta, map = spec$kind, d = d)
  if (isTRUE(flat)) {
    # brms's (flat) on a correlation matrix: no density on the Cholesky
    # factor L brms declares, so Stan's implicit uniform over L's free
    # entries. Row i of L is (t, 1) / sqrt(1 + |t|^2) for the row's
    # i - 1 internal parameters t, whose map to L's i - 1 free entries
    # has Jacobian determinant (1 + |t|^2)^(-(i + 1) / 2). It is not
    # lkj(1) beyond d = 2, whose row power is eta + (d - 1) / 2 for
    # every row
    out$rows <- lkj_rows(d)
    out$pow <- vapply(out$rows, function(r) (length(r) + 2) / 2, 0)
    out$lognorm <- 0
    out$flat <- TRUE
    return(structure(out, class = "frmtmb_prior"))
  }
  if (identical(spec$kind, "chol")) {
    out$rows <- lkj_rows(d)
    out$pow <- eta + (d - 1) / 2
    out$lognorm <- lkj_lognorm(eta, d)
  } else if (identical(spec$kind, "ar1")) {
    out$pow <- eta + 0.5
    out$lognorm <- lkj_lognorm(eta, 2L)
  } else {
    a <- 1 / (d - 1)
    out$a <- a
    # the marginal restricted to (-a, 1), renormalized over that window
    out$lognorm <- lkj_lognorm(eta, 2L) +
      log(1 - stats::pbeta((1 - a) / 2, eta, eta))
  }
  structure(out, class = "frmtmb_prior")
}

#' The LKJ log density at one block's correlation parameters (AD-safe).
#' One number for the whole block, whatever its map.
#'
#' @noRd
lkj_logdens <- function(t, dist) {
  if (identical(dist$map, "chol") && isTRUE(dist$flat)) {
    ld <- 0
    for (j in seq_along(dist$rows)) {
      r <- dist$rows[[j]]
      ld <- ld - dist$pow[j] * log(1 + sum(t[r] * t[r]))
    }
    return(ld)
  }
  if (identical(dist$map, "chol")) {
    q <- 0
    for (r in dist$rows) q <- q + log(1 + sum(t[r] * t[r]))
    return(-dist$pow * q - dist$lognorm)
  }
  if (identical(dist$map, "ar1")) {
    return(-dist$pow * log(1 + t[1] * t[1]) - dist$lognorm)
  }
  a <- dist$a
  rho <- -a + (1 + a) / (1 + exp(-t[1]))
  # d rho / d t = (rho + a)(1 - rho)/(1 + a), written in rho so that the
  # logistic is computed once
  ld <- log(rho + a) + log(1 - rho) - log(1 + a) - dist$lognorm
  # eta = 1 has no density factor at all, and writing the term anyway
  # would evaluate 0 * log(0) = NaN where the logistic saturates. `eta`
  # is a constant, so this branch is resolved when the tape is built.
  if (dist$eta != 1) ld <- ld + (dist$eta - 1) * log(1 - rho * rho)
  ld
}

# --------------------------------------------------------------------
# Residual-correlation priors: the R-side autocorrelation classes and
# `rescor`. brms names these surfaces `ar`, `ma`, `cosy`, `cortime` and
# `rescor`, and frmtmb holds all of them in two internal vectors
# (`thetaac`, `thetar`) on unconstrained scales. A prior is therefore
# written on the NATURAL parameter and carried inward with the log
# Jacobian of the map, which is what class "sd" already does for a
# log standard deviation.
# --------------------------------------------------------------------

#' Which brms class names an R-side autocorrelation surface, and which
#' `struct` values can carry each one.
#'
#' @noRd
autocor_prior_classes <- list(
  ar      = c("ar", "arma"),
  ma      = c("ma", "arma"),
  cosy    = "cosy",
  cortime = "unstr"
)

#' Positions WITHIN one residual block's `thetaac` segment that a class
#' addresses, or `NULL` when the block's structure has no such
#' parameter. `arma` lays its AR coefficients out first.
#'
#' @noRd
autocor_class_idx <- function(ac, cls) {
  if (autocor_is_seam(ac)) {
    hit <- Filter(function(pr) identical(pr$name, cls),
                  autocor_seam_bounded(ac))
    return(if (length(hit)) hit[[1L]]$idx)
  }
  st <- ac[["struct"]]
  if (!st %in% autocor_prior_classes[[cls]]) return(NULL)
  switch(cls,
    ar = if (ac[["p"]]) seq_len(ac[["p"]]),
    ma = if (ac[["q"]]) {
      (if (identical(st, "arma")) ac[["p"]] else 0L) + seq_len(ac[["q"]])
    },
    cosy = 1L,
    cortime = seq_len(autocor_n_cor(ac[["d"]]))
  )
}

#' Every residual-correlation parameter that a class reaches (`ar`,
#' `ma`, `cosy`, `cortime`, and a registry term's bounded parameter such
#' as `lagsar`): its internal name (`thetaac_<k>`), the class and the
#' response. Such a parameter has one prior slot, its class, as in
#' brms, so its internal name is not listed in the prior table and a
#' prior on it is refused with the class to use instead. A registry
#' parameter with no declared interval has no class, and keeps its
#' internal spelling.
#'
#' @noRd
autocor_class_coefs <- function(frame) {
  out <- data.frame(coef = character(0), class = character(0),
                    resp = character(0), stringsAsFactors = FALSE)
  for (rs in names(frame_ac_terms(frame))) {
    ac <- frame_ac_terms(frame)[[rs]]
    cls <- c(names(autocor_prior_classes),
             vapply(autocor_seam_bounded(ac), `[[`, "", "name"))
    for (cl in cls) {
      within <- autocor_class_idx(ac, cl)
      if (!length(within)) next
      out <- rbind(out, data.frame(
        coef = paste0(ac_comp(ac), "_", ac[["theta_idx"]][within]), class = cl,
        resp = rs, stringsAsFactors = FALSE))
    }
  }
  out
}

#' The interval a class's natural parameter lives on, `c(lb, ub)`, as
#' the prior table shows it; `NA` where it is not an interval. These are
#' brms's bounds where brms has the term: -1 and 1 on a `cov = TRUE` AR
#' or MA coefficient of order one, which is also the image of frmtmb's
#' map, and none on brms's unconstrained `cov = FALSE` coefficients.
#' `cosy` depends on the route. brms bounds it on `[0, 1]`, and
#' `frm_sample()` samples it there; `frm()` fits it on its whole
#' positive-definite window, `(-1/(d - 1), 1)`, which has no brms
#' counterpart. A higher order is not a box, and brms does not have it;
#' `cortime` is a matrix.
#'
#' @noRd
autocor_class_bounds <- function(ac, cls, route = "fit") {
  none <- c(NA_real_, NA_real_)
  if (autocor_is_seam(ac)) {
    hit <- Filter(function(pr) identical(pr$name, cls),
                  autocor_seam_bounded(ac))
    return(if (length(hit)) c(hit[[1L]]$lower, hit[[1L]]$upper) else none)
  }
  # brms bounds a latent residual's coefficients as it bounds a covariance
  # form's, entrywise under cov = FALSE too, and its cosy on [0, 1], which is
  # all a shared latent can reach on either route
  if (isTRUE(ac[["latent"]])) {
    return(switch(cls, cosy = c(0, 1), cortime = none, c(-1, 1)))
  }
  if (autocor_is_cond(ac) || identical(cls, "cortime")) return(none)
  if (identical(cls, "cosy")) {
    if (identical(route, "sample")) return(c(0, 1))
    # the same expression as autocor_trans()'s window, so a table passed
    # back as prior = names its end exactly (ac_bound_theta())
    return(if (isTRUE(ac[["d"]] >= 2)) c(-(1 / (ac[["d"]] - 1)), 1) else none)
  }
  if (length(autocor_class_idx(ac, cls)) == 1L) c(-1, 1) else none
}

#' brms's default prior on each residual-correlation class that frmtmb
#' holds through a transform: flat on the NATURAL parameter, as brms's
#' `(flat)` is. Written for the sampling extension as a uniform density
#' on the natural parameter, which core carries inward with the map's
#' log Jacobian, so the density on the internal parameter is the
#' Jacobian alone. Without it the sampler is flat on the internal
#' parameter instead, which for a first-order AR coefficient is
#' `(1 - rho^2)^(-3/2)` on `rho`, with its mass at the ends.
#'
#' One row per class and response: `lower` and `upper` are the ends of
#' the uniform, which spans the whole image of the map so that it is
#' constant wherever the parameter can go; `lb` and `ub` are a bound
#' brms declares inside that image (`cosy`'s 0), `NA` where there is
#' none; `interval` is `FALSE` for a covariance-form AR or MA of order
#' `k > 1`, which brms does not have. Its image is the stationary (or
#' invertible) region, which is not a box but lies inside the one
#' `|phi_j| <= choose(k, j)` gives, so a uniform on
#' `(-choose(k, k %/% 2), choose(k, k %/% 2))` is flat on it.
#'
#' A `cov = FALSE` term has no row: its coefficients are unconstrained
#' and are the internal parameters, so flat there is brms's flat
#' already. Neither has `cortime`, whose default is `lkj(1)`.
#'
#' @noRd
autocor_flat_priors <- function(fit) {
  out <- data.frame(resp = character(0), class = character(0),
                    lower = numeric(0), upper = numeric(0),
                    lb = numeric(0), ub = numeric(0),
                    interval = logical(0), stringsAsFactors = FALSE)
  # a registry term's bounds live in its package, which a saved fit
  # may come back without; refused there with the package to load
  if (length(fit$frame[["autocor"]])) require_fit_packages(fit)
  for (rs in names(frame_ac_terms(fit$frame))) {
    ac <- frame_ac_terms(fit$frame)[[rs]]
    if (autocor_is_cond(ac) && !isTRUE(ac[["latent"]])) next
    cls <- c(setdiff(names(autocor_prior_classes), "cortime"),
             vapply(autocor_seam_bounded(ac), `[[`, "", "name"))
    for (cl in cls) {
      within <- autocor_class_idx(ac, cl)
      if (!length(within)) next
      img <- autocor_class_bounds(ac, cl, "fit")
      bd <- autocor_class_bounds(ac, cl, "sample")
      interval <- !anyNA(img)
      if (!interval) {
        if (!cl %in% c("ar", "ma")) next
        k <- length(within)
        img <- c(-1, 1) * choose(k, k %/% 2)
        bd <- c(NA_real_, NA_real_)
      }
      out <- rbind(out, data.frame(
        resp = rs, class = cl, lower = img[1L], upper = img[2L],
        lb = if (isTRUE(bd[1L] > img[1L])) bd[1L] else NA_real_,
        ub = if (isTRUE(bd[2L] < img[2L])) bd[2L] else NA_real_,
        interval = interval, stringsAsFactors = FALSE))
    }
  }
  out
}

#' A chart for each bounded scalar residual-correlation parameter, so
#' that a sampler can draw it through ONE logistic onto its natural
#' interval `(L, U)`, as Stan's own bounded transform does in brms. The
#' alternative, the sampler's log bound on the internal parameter
#' stacked on the term's own map, gave 5 or 6 divergent transitions per
#' 4 chains of 2000 on a cosy near its bound at 0, where brms has none
#' and this chart has none (dev/acprior-cosydiv.R).
#'
#' `lower` and `upper` are the named internal bounds a prior resolved to
#' (`resolve_prior_input()$lower`). One term per first-order parameter
#' with a finite bound on at least one side, whose map is not the
#' identity (a `cov = FALSE` coefficient is the sampled parameter, and
#' the sampler's own bound already is brms's transform there). Each term
#' has `comp`, `idx` (within `comp`), `name`, `class`, `resp`, the ends
#' `L` and `U` on the natural scale, and three maps of the chart
#' coordinate `v`: `to_internal(v)` (tape-safe), `logjac(v)`, the log of
#' `|d internal / d v|` (tape-safe), and `from_internal(th)` (numeric,
#' for a start). A start outside `(L, U)` is moved just inside it.
#' `to_natural(th)` gives the natural value of an internal one and
#' `image` the ends of the map's own interval, for a message about a
#' start outside the bound.
#'
#' @noRd
autocor_bound_chart <- function(fit, lower, upper) {
  lower <- unlist(lower %||% list())
  upper <- unlist(upper %||% list())
  get_b <- function(b, nm, fill) if (nm %in% names(b)) b[[nm]] else fill
  out <- list()
  if (length(fit$frame[["autocor"]])) require_fit_packages(fit)
  for (rs in names(frame_ac_terms(fit$frame))) {
    ac <- frame_ac_terms(fit$frame)[[rs]]
    cls <- c(setdiff(names(autocor_prior_classes), "cortime"),
             vapply(autocor_seam_bounded(ac), `[[`, "", "name"))
    for (cl in cls) {
      within <- autocor_class_idx(ac, cl)
      if (length(within) != 1L) next
      tr <- autocor_trans(ac, cl)
      if (is.null(tr) || identical(tr$map, "identity")) next
      nm <- paste0(ac_comp(ac), "_", ac[["theta_idx"]][within])
      lo <- get_b(lower, nm, -Inf)
      hi <- get_b(upper, nm, Inf)
      if (!is.finite(lo) && !is.finite(hi)) next
      img <- unname(switch(tr$map, bounded = , box = c(tr$lo, tr$hi),
                           cosy = c(-tr$a, 1), c(-1, 1)))
      L <- if (is.finite(lo)) as.numeric(ac_trans_value(lo, tr)) else img[1L]
      U <- if (is.finite(hi)) as.numeric(ac_trans_value(hi, tr)) else img[2L]
      # the internal bound is the image of the natural one the prior
      # wrote, and its round trip carries a few ulps (5.6e-17 for an
      # lb = 0), which would let a draw sit a hair past it
      snap <- function(b) {
        r <- round(b, 10)
        if (abs(b - r) <= 64 * .Machine$double.eps * max(1, abs(b))) r else b
      }
      L <- snap(unname(L))
      U <- snap(unname(U))
      out[[length(out) + 1L]] <- ac_chart_term(
        nm, cl, rs, ac[["theta_idx"]][within], L, U, tr, ac_comp(ac))
    }
  }
  out
}

#' One term of `autocor_bound_chart()`.
#'
#' @noRd
ac_chart_term <- function(nm, cl, rs, idx, L, U, tr, comp = "thetaac") {
  # natural -> internal, the inverse of ac_trans_value() for a scalar map
  inv <- function(r) {
    if (tr$map %in% c("bounded", "box")) {
      q <- (r - tr$lo) / (tr$hi - tr$lo)
      return(log(q) - log(1 - q))
    }
    if (identical(tr$map, "cosy")) {
      q <- (r + tr$a) / (1 + tr$a)
      return(log(q) - log(1 - q))
    }
    r / sqrt(1 - r * r)
  }
  list(
    comp = comp, idx = idx, name = nm, class = cl, resp = rs,
    L = L, U = U,
    to_internal = function(v) inv(L + (U - L) / (1 + exp(-v))),
    # d internal / d v = (d natural / d v) / (d natural / d internal)
    logjac = function(v) {
      s <- 1 / (1 + exp(-v))
      th <- inv(L + (U - L) * s)
      # log s and log(1 - s) through logspace_add, finite at any v
      log(U - L) - RTMB::logspace_add(0 * v, -v) -
        RTMB::logspace_add(0 * v, v) - ac_trans_logjac(th, tr)
    },
    from_internal = function(th) {
      q <- (as.numeric(ac_trans_value(th, tr)) - L) / (U - L)
      stats::qlogis(min(max(q, 1e-8), 1 - 1e-8))
    },
    to_natural = function(th) as.numeric(ac_trans_value(th, tr)),
    # the ends of the map's own image, which a bound narrows
    image = unname(switch(tr$map, bounded = , box = c(tr$lo, tr$hi),
                          cosy = c(-tr$a, 1), c(-1, 1))))
}

#' The map one autocorrelation class carries its prior through. `cosy`
#' is a single logistic onto the positive-definite window; the ARMA
#' coefficients are a partial-autocorrelation transform composed with
#' the Levinson-Durbin recursion; `cortime` is the row-normalized
#' Cholesky the LKJ density already knows, so it carries no `trans`.
#'
#' @noRd
autocor_trans <- function(ac, cls) {
  if (isTRUE(ac[["latent"]])) {
    if (identical(cls, "cortime")) return(NULL)
    if (identical(cls, "cosy")) return(list(map = "box", lo = 0, hi = 1))
    if (autocor_is_cond(ac)) return(list(map = "box", lo = -1, hi = 1))
    return(list(map = "levinson"))
  }
  if (autocor_is_seam(ac)) {
    hit <- Filter(function(pr) identical(pr$name, cls),
                  autocor_seam_bounded(ac))[[1L]]
    return(list(map = "bounded", lo = hit$lower, hi = hit$upper))
  }
  # brms's cov = FALSE coefficients are unconstrained and ARE the
  # internal parameters, so a prior on them needs no change of variables
  if (autocor_is_cond(ac)) return(list(map = "identity"))
  if (identical(cls, "cosy")) return(list(map = "cosy",
                                          a = 1 / (ac[["d"]] - 1)))
  if (identical(cls, "cortime")) return(NULL)
  list(map = "levinson")
}

#' A prior on a transformed parameter: the user's density, plus the map
#' that takes the internal vector to the parameter the density is
#' written about.
#'
#' @noRd
trans_dist <- function(inner, trans) {
  structure(list(kind = "trans", inner = inner, trans = trans),
            class = "frmtmb_prior")
}

#' Internal vector -> the natural parameters a transformed prior is
#' written about. AD-safe.
#'
#' @noRd
ac_trans_value <- function(th, tr) {
  if (identical(tr$map, "identity")) return(th)
  if (identical(tr$map, "box")) return(tr$lo + (tr$hi - tr$lo) / (1 + exp(-th)))
  if (identical(tr$map, "bounded")) {
    return(tr$lo + (tr$hi - tr$lo) / (1 + exp(-th[1])))
  }
  if (identical(tr$map, "cosy")) {
    return(-tr$a + (1 + tr$a) / (1 + exp(-th[1])))
  }
  autocor_levinson(autocor_pacf(th))
}

#' Log absolute determinant of that map's Jacobian, so the density the
#' user wrote on the natural scale stays a density once carried onto the
#' internal one.
#'
#' `th -> pacf` is elementwise, contributing `-3/2 log(1 + th^2)` each.
#' The Levinson step that extends order `k - 1` to `k` rewrites the
#' earlier coefficients as `(I - pac_k J) phi`, with `J` the exchange
#' matrix; `J` has eigenvalue `+1` with multiplicity `ceiling(m/2)` and
#' `-1` with multiplicity `floor(m/2)` at size `m`, which gives that
#' step's determinant in closed form. The new coordinate is `pac_k`
#' itself and contributes 1. `test-priors-autocor-classes.R` checks the
#' whole expression against a numeric Jacobian.
#'
#' @noRd
ac_trans_logjac <- function(th, tr) {
  if (identical(tr$map, "identity")) return(0)
  if (identical(tr$map, "box")) {
    s <- 1 / (1 + exp(-th))
    return(sum(log(tr$hi - tr$lo) + log(s) + log(1 - s)))
  }
  if (identical(tr$map, "bounded")) {
    # d rho / d theta = (hi - lo) p (1 - p), the same form as cosy's
    s <- 1 / (1 + exp(-th[1]))
    return(log(tr$hi - tr$lo) + log(s) + log(1 - s))
  }
  if (identical(tr$map, "cosy")) {
    s <- 1 / (1 + exp(-th[1]))
    return(log(1 + tr$a) + log(s) + log(1 - s))
  }
  pac <- autocor_pacf(th)
  lj <- -1.5 * sum(log(1 + th * th))
  n <- length(th)
  if (n > 1L) {
    for (k in 2:n) {
      m <- k - 1L
      lj <- lj + ceiling(m / 2) * log(1 - pac[k]) +
        floor(m / 2) * log(1 + pac[k])
    }
  }
  lj
}

#' A natural-scale bound as a bound on the internal parameter. Only a
#' MONOTONE scalar map can carry one: a higher-order ARMA coefficient is
#' a function of several internal parameters at once, so no box in
#' internal space is the box the user asked for.
#'
#' A bound AT the end of the parameter's own interval holds nothing back,
#' since the map never reaches that end, so it is no bound at all
#' (`-Inf` or `Inf`). That is what the prior table lists there, as brms's
#' does, and a table passed back as `prior =` must fit.
#'
#' @noRd
ac_bound_theta <- function(v, tr, ac, cls, what) {
  if (identical(tr$map, "identity")) return(v)
  ends <- switch(tr$map, bounded = , box = c(tr$lo, tr$hi),
                 cosy = c(-tr$a, 1), c(-1, 1))
  # an end is computed (1 / an eigenvalue for sar()) and carries a few
  # ulps, so a bound typed at it, ub = 1 for a row-standardized W, is
  # that end within the snap autocor_bound_chart() applies
  at_end <- function(e) {
    abs(v - e) <= 64 * .Machine$double.eps * max(1, abs(e))
  }
  if (identical(what, "lb") && at_end(ends[1L])) return(-Inf)
  if (identical(what, "ub") && at_end(ends[2L])) return(Inf)
  if (tr$map %in% c("bounded", "box")) {
    if (v <= tr$lo || v >= tr$hi) {
      frm_stop("class = \"", cls, "\" ", what, " = ", v, " is outside ",
               "the interval of ", ac[["label"]], ", (",
               format(tr$lo, digits = 15), ", ",
               format(tr$hi, digits = 15), ")", call. = FALSE)
    }
    return(stats::qlogis((v - tr$lo) / (tr$hi - tr$lo)))
  }
  if (identical(tr$map, "cosy")) {
    a <- tr$a
    if (v <= -a || v >= 1) {
      frm_stop("class = \"cosy\" ", what, " = ", v, " is outside the window ",
               "a compound-symmetric correlation of ", ac[["d"]],
               " time points can occupy, (", format(-a), ", 1)",
               call. = FALSE)
    }
    return(stats::qlogis((v + a) / (1 + a)))
  }
  if (abs(v) >= 1) {
    frm_stop("class = \"", cls, "\" ", what, " = ", v,
             " is outside (-1, 1), which is the whole range a first-order ",
             cls, " coefficient can take", call. = FALSE)
  }
  v / sqrt(1 - v * v)
}

#' A priorlist (or anything `as_priorlist()` reads) resolved against a
#' fit: entries plus bounds.
#'
#' @noRd
resolve_prior_input <- function(fit, prior) {
  # the argument boundaries translate a brms prior object already; this
  # covers the internal callers that reach the resolver directly
  prior <- as_priorlist(prior)
  if (is.null(prior)) {
    return(list(entries = list(), lower = c(), upper = c()))
  }
  resolve_priorlist(fit, prior)
}

# --- the fit route: prior entries and bounds onto the parameters ------
#
# Reached from frm() (MAP / regularized ML), par_template() and
# frm_simulate() without going through frm_sample(), so this stays in
# core when the sampling surface leaves.

#' The centering offset of one entry, evaluated on the tape: a single
#' number, `means_X'b` over the coefficients the offset names.
#'
#' @noRd
entry_offset <- function(e, pars) {
  # `shift` is a constant, the change of scale between the parameter
  # held and the one the density is about (a gp() length scale on
  # brms's scaled inputs)
  sh <- e[["shift"]] %||% 0
  o <- e$offset
  if (is.null(o)) return(sh)
  sum(pars[[o$comp]][o$idx] * o$w) + sh
}

#' AD-safe negative log prior over resolved per-parameter entries
#' (each: comp, idx, dist, scale, and optionally link/offset; see
#' prior_logdens).
#'
#' @noRd
neg_log_prior_fn <- function(entries) {
  function(pars) {
    nlp <- 0
    for (e in entries) {
      nlp <- nlp - sum(prior_logdens(pars[[e$comp]][e$idx], e$dist,
                                     e$scale, e$link,
                                     entry_offset(e, pars)))
    }
    nlp
  }
}

#' Named bound specs -> full-length vectors over the outer parameters.
#'
#' @noRd
resolve_bounds <- function(fit, lower, upper) {
  nm <- outer_par_names(fit)
  mk <- function(x, fill) {
    out <- rep(fill, length(nm))
    if (is.null(x)) return(out)
    if (is.null(names(x)) || any(names(x) == "")) {
      frm_stop("Bounds must be named numeric vectors over parameter ",
               "names, e.g. c(x = 0)", call. = FALSE)
    }
    # the paren-tolerant addressing of confint(parm =), so a name copied
    # out of a hypothesis() expression works here too, plus the bare
    # name of an intercept-only nonlinear parameter: bounds on an ODE
    # model are written against the parameters of the dynamics (la),
    # not against their design-matrix spelling (la_(Intercept))
    pos <- apply_nlpar_alias(fit, names(x), match_par_name(names(x), nm))
    if (anyNA(pos)) {
      frm_stop("Unknown parameter(s) in bounds: ",
               paste(names(x)[is.na(pos)], collapse = ", "), ". Available: ",
               paste(nm, collapse = ", "),
               " (parentheses may be dropped, and intercept-only nonlinear ",
               "parameters may be named bare)", call. = FALSE)
    }
    out[pos] <- as.numeric(x)
    out
  }
  list(lower = mk(lower, -Inf), upper = mk(upper, Inf))
}

#' A prior's `resp` as frmtmb names the response: brms's Stan name of a
#' response (`brms_stan_name()`, `Ya` for `Y_a`) maps to it, and a name
#' that is already frmtmb's, or that matches nothing, is kept.
#'
#' @noRd
resp_from_stan_name <- function(spec, resp) {
  rn <- names(spec$responses)
  if (resp %in% rn) return(resp)
  hit <- match(resp, brms_stan_name(rn))
  if (is.na(hit)) resp else rn[hit]
}

# Custom-family checking, and the downstream-package glue: emmeans,
# marginaleffects, lme4::getME.
#
# The sampling surface that used to sit between them left for the
# frmtmb.sample package. The prior and bound
# machinery the FIT route reaches - frm(), par_template() and
# frm_simulate() - was already in R/priors.R rather than here, which is
# what let that cut miss this file's prior code entirely.

#' Check a custom family's log-density for AD safety
#'
#' Tapes the family's `lpdf` on test values and compares the AD gradient
#' against central finite differences. A mismatch usually means the lpdf
#' uses operations the tape cannot see (base `matrix()`/`c()` on
#' advectors, branching on parameter values, `min`/`max`, clamping).
#'
#' It differentiates with respect to the DPAR VALUES, and it supplies no
#' linear predictors, so a density that reads the linear-predictor scale
#' through [frmtmb-robust-dpars] is checked here on its fallback path
#' only. That path is the plain arithmetic, and the plain arithmetic is
#' what saturates. This function cannot reach the other path: `dpars`
#' must name exactly the family's own distributional parameters, so a
#' `.eta_<dpar>` entry is refused rather than taped. Call the lpdf
#' yourself on a list that carries one; [frmtmb-robust-dpars] shows how.
#'
#' @param family A `frmtmb_family` (from [frmtmb_family()] /
#'   [custom_family()]).
#' @param y A response vector of test data.
#' @param dpars Named list of numeric test values, one entry per dpar
#'   (each of length 1 or `length(y)`).
#' @param aterms Named list of addition-term values (e.g. `trials`).
#' @param tol Maximum relative gradient error.
#' @return Invisibly `TRUE`; signals an error on failure.
#' @seealso [frmtmb_family()] for the family this checks, and
#'   [frmtmb-robust-dpars] for the path this check cannot reach
#' @examples
#' set.seed(1)
#' y <- rpois(50, 3)
#'
#' # a hand-written poisson: check it before fitting anything with it
#' ok <- custom_family(
#'   "my_poisson", dpars = "mu", links = list(mu = "log"),
#'   lpdf = function(y, dpars, aterms) {
#'     y * log(dpars$mu) - dpars$mu - lgamma(y + 1)
#'   },
#'   type = "discrete"
#' )
#' check_custom_family(ok, y = y, dpars = list(mu = rep(2.5, 50)))
#'
#' # base matrix() strips the advector class, so the tape sees constants
#' # and the gradient is silently wrong. The check catches it.
#' bad <- custom_family(
#'   "bad", dpars = "mu", links = list(mu = "log"),
#'   lpdf = function(y, dpars, aterms) {
#'     m <- matrix(dpars$mu, ncol = 1)
#'     y * log(m[, 1]) - m[, 1] - lgamma(y + 1)
#'   },
#'   type = "discrete"
#' )
#' try(check_custom_family(bad, y = y, dpars = list(mu = rep(2.5, 50))))
#' @export
check_custom_family <- function(family, y, dpars, aterms = list(),
                                tol = 1e-4) {
  if (!inherits(family, "frmtmb_family")) {
    frm_stop("check_custom_family() needs a family made by ",
             "custom_family() or frmtmb_family(), not ", arg_desc(family),
             call. = FALSE)
  }
  check_positive(tol, "tol")
  if (!setequal(names(dpars), family[["dpars"]])) {
    frm_stop("`dpars` must supply test values for exactly: ",
             paste(family[["dpars"]], collapse = ", "), call. = FALSE)
  }
  f <- function(p) -sum(family[["lpdf"]](y, p, aterms))
  v0 <- f(lapply(dpars, as.numeric))
  if (!is.finite(v0)) {
    frm_stop("lpdf is not finite at the test values", call. = FALSE)
  }
  obj <- tryCatch(
    RTMB::MakeADFun(f, dpars, silent = TRUE),
    error = function(e) {
      frm_stop("Failed to tape the lpdf: ", conditionMessage(e),
               ". Typical cause: base matrix()/c() stripping the advector ",
               "class, or branching on parameter values", call. = FALSE)
    }
  )
  if (abs(obj$fn(obj$par) - v0) > 1e-8 * max(1, abs(v0))) {
    frm_stop("Taped lpdf disagrees with its plain-numeric value (",
             format(obj$fn(obj$par)), " vs ", format(v0), "): the lpdf uses ",
             "operations that behave differently on the AD tape (base ",
             "matrix()/c() on advectors are the usual culprits)",
             call. = FALSE)
  }
  g <- as.vector(obj$gr(obj$par))
  p0 <- obj$par
  h <- 1e-6 * pmax(abs(p0), 1)
  fd <- vapply(seq_along(p0), function(i) {
    pp <- p0; pp[i] <- pp[i] + h[i]
    pm <- p0; pm[i] <- pm[i] - h[i]
    (obj$fn(pp) - obj$fn(pm)) / (2 * h[i])
  }, numeric(1))
  rel <- abs(g - fd) / pmax(abs(fd), 1)
  if (any(rel > tol)) {
    frm_stop("AD gradient disagrees with finite differences (max relative ",
             "error ", format(max(rel), digits = 3), ")", call. = FALSE)
  }
  invisible(TRUE)
}

# marginaleffects support: the four extension generics plus the
# class-whitelist option set in .onLoad. A prediction reads the
# random-effect modes, and get_coef() carries them, so the delta method
# holds their uncertainty, as fitted() does; lme4's and glmmTMB's
# convention holds them fixed, which was off on most mixed fits
# (interop_re_part()).

#' marginaleffects on frmtmb fits
#'
#' frmtmb registers the methods that marginaleffects needs:
#' `get_coef()`, `set_coef()`, `get_vcov()` and `get_predict()`. So
#' `predictions()`, `comparisons()`, `slopes()`, `hypotheses()` and
#' their `avg_` forms work on a `frmtmb_fit`. The standard errors come
#' from the delta method, which marginaleffects applies with a
#' numerical Jacobian.
#'
#' @section The parameters marginaleffects perturbs:
#' `get_coef()` gives every estimated coefficient, then the parameters
#' that a prediction reads outside them: the thresholds and `cs()`
#' coefficients of an ordinal model, and the free coordinates of each
#' `mo()` simplex. If a `mo()` term has a category that no row is in,
#' the data do not determine its simplex. Then `get_coef()` gives the
#' cumulative weights at the categories that rows are in
#' (`zeta<j>_cum<c>`), which the data determine. A prediction at an
#' empty category gets a standard error of `NaN`, with one warning per
#' fit, as `fitted()` gives it. The other standard errors stay finite.
#' A `mo()` term on one value is 0 on every row, so no prediction reads
#' its coefficient, and that coefficient gets a variance of 0 in
#' `get_vcov()`.
#'
#' On a fit with a group-level term, a smooth, `gp()` or `hsgp()`,
#' `get_coef()` then gives the group-level effects at their estimated
#' modes, under the names [frm_lp_basis()] gives them
#' (`b.<term>.<level>.<coef>`), and the covariance parameters that a
#' field's coefficients read (`theta.<name>`, as for an exact `gp()`, whose
#' field is `sdgp L z`). A prediction reads the modes, as [fitted()] does.
#' Under `re_formula = NA` the group-level effects are not in
#' `get_coef()`; the coefficients of a smooth stay, because `re_formula`
#' does not drop a smooth. Inside `hypotheses()` called on the fit itself,
#' a test of the model's own coefficients, `get_coef()` and `get_vcov()` give
#' the population-level and distributional ones alone, as `hypotheses()`
#' reads those of a `brmsfit`: `"b2 = 0"` names the same coefficient as
#' before, and `joint = TRUE` tests those coefficients and no group-level
#' effect. A function given as `hypothesis` is not such a test: it gets the
#' model, and what it returns is differentiated with the group-level effects
#' in, as the same call outside `hypotheses()` is. A latent residual's
#' values are not in `get_coef()`, though under
#' `cov = TRUE` a new row continues from them: there is one per fitted row,
#' which would cost one prediction each, and the warning of class
#' `frmtmb_interop_se_part` names the latent residual on such a fit.
#'
#' On a fit with a random slope whose column is far from zero against
#' its spread (a centered block of the autoscale plan), `get_coef()`
#' gives the same parameters in other coordinates: those of the model
#' with the column centered, each scaled by its standard error and
#' shifted to 2048, named `centered.<name>`. `get_vcov()` gives their
#' correlation matrix, and `set_coef()` maps them back. In the model's
#' own coordinates the product of marginaleffects' numerical Jacobian
#' with the whole covariance loses the digits that the column's loads
#' cancel, and at a calendar year's sd of 0.1 the standard errors of
#' `predictions()` were 1.7e-4 to 2.6e-4 off. A matrix given as `vcov`
#' over the model's coordinates is carried into these; one over the
#' rows of `get_vcov(fit)` is read as given. `hypotheses()` on the fit's
#' own coefficients keeps the model's coordinates.
#'
#' marginaleffects takes its Jacobian with one prediction per parameter,
#' so the time grows with the number of levels. On a poisson `(1 + x | g)`
#' fit with 40 rows per level, `avg_slopes()` took 0.30 s at 30 levels and
#' 16.3 s at 500 levels, where it took 0.03 s and 0.09 s with the
#' group-level effects held fixed. `vcov = FALSE` gives the estimates alone,
#' at the cost of a few predictions, and `re_formula = NA` drops the
#' group-level effects from `get_coef()`.
#'
#' @section The vcov argument:
#' marginaleffects passes its `vcov` argument to `get_vcov()`:
#' \describe{
#'   \item{`TRUE` or `NULL`}{The model-based covariance (the default).}
#'   \item{`FALSE`}{No standard errors.}
#'   \item{A matrix}{A covariance over `get_coef()`, matched by its
#'     names. An unnamed matrix is read in the order of `get_coef()`,
#'     with marginaleffects' warning. A matrix over the whole outer
#'     parameter vector, as `vcov(fit, full = TRUE)` and
#'     `vcov_cluster(full = TRUE)` give it, is cut down to the rows of
#'     `get_coef()`. A REML fit has no fixed effects in that vector, so
#'     such a matrix is refused there. If the matrix has no finite
#'     value in a row of `get_coef()`, as `vcov(fit, full = TRUE)` has
#'     for a parameter the fit does not determine, a warning names the
#'     row: every standard error is then `NaN`. On a fit whose
#'     `get_coef()` holds group-level effects, a matrix over the outer
#'     vector is carried into them: their block is their covariance given
#'     the outer parameters plus the given matrix carried through the
#'     modes' derivative in those parameters, as the default carries the
#'     model's own. A matrix over the rows of `get_vcov(fit)` is read as
#'     given. A matrix over the coefficients alone holds the effects at
#'     their modes, with a warning of class `frmtmb_interop_se_part`.}
#'   \item{A function}{A function of the fit that returns one of these
#'     matrices.}
#'   \item{`"HC0"`}{The sandwich with each row as its own cluster
#'     (`vcov_cluster(type = "CR0")`).}
#'   \item{`"HC1"` or `"stata"`}{HC0 times `n / (n - k)`, as for
#'     `lm()`, with `k` the number of population-level coefficients
#'     (those of every linear predictor but the distributional
#'     parameters') plus the steps of each `mo()` simplex that the data
#'     determine; a `mo()` term on one value counts nothing, as `lm()`
#'     does not count a column it aliases. So `k` is the column count of
#'     `lm()` on `factor()` of the `mo()` variable. marginaleffects maps
#'     `"stata"` to HC1 for `lm()`.}
#'   \item{A one-sided formula, `~ g`}{The cluster sandwich over `g`,
#'     `vcov_cluster(type = "CR1")`, with the factor `G / (G - 1)`.}
#' }
#' On a fit with a group-level term, `"HC0"` and `"HC1"` are refused
#' (each row is its own cluster, which every grouping level crosses), so
#' the sandwich there is a cluster formula over a grouping factor the
#' effects nest in, `~ g`. It covers the outer parameters, and it is carried
#' into the group-level effects as a matrix over the outer vector is: only
#' the part of their variance that comes from the outer parameters becomes
#' robust, and their conditional variance given those parameters stays
#' model-based.
#' The bread of these sandwiches is the inverse of the observed
#' information. `sandwich::vcovHC()` and `vcovCL()` use the expected
#' information of a glm. The two are equal for a gaussian model and for
#' a glm with its canonical link, so there `"HC0"` equals
#' `vcovHC(type = "HC0")`, and `~ g` equals `vcovCL()` for a glm (for
#' `lm()`, `vcovCL()` also multiplies by `(n - 1) / (n - k)`). For
#' another link they differ: on 300 rows of a `Gamma(link = "log")`
#' model, the standard error of the slope is 1.128 times
#' `vcovHC()`'s. The sandwiches are formed on the directions the data
#' determine, so they stay finite where the default covariance does: on
#' a fit with an empty `mo()` category, a `mo()` term on one value or a
#' variance at its boundary.
#'
#' The other strings that marginaleffects knows are refused, each with
#' its reason. `"HC2"` to `"HC5"` and `"robust"` (which
#' marginaleffects maps to HC3) weight each row by its leverage, the
#' diagonal of a hat matrix, which frmtmb does not compute. `"HAC"`,
#' `"NeweyWest"` and `"kernHAC"` need one time order over all the rows,
#' and the time variable of `ar()`, `ma()` or `arma()` orders the rows
#' within each group only; with such a term, `~ g` over its grouping
#' variable is the sandwich robust to dependence within each series.
#' `"satterthwaite"` and `"kenward-roger"` are denominator degrees of
#' freedom for a linear mixed model fitted by REML. `vcov_cluster()`
#' refuses a fit whose random effects cross the clusters, and so
#' `"HC0"` and `"HC1"` refuse such a fit too. Under a residual
#' correlation term (`ar()`, `ma()`, `arma()`, either form, `cosy()` or
#' `unstr()`) the density of a series is joint, or its rows' means read
#' its earlier residuals, so a series must sit inside one cluster:
#' `~ g` over the term's grouping variable, or over one it is nested in,
#' works, and `"HC0"`, `"HC1"`, `"stata"` and a clustering that splits a
#' series are refused. `fcor()` and `sar()` are one density over every
#' row, so every sandwich is refused under them; `vcov = TRUE` gives the
#' model-based standard errors, and [frm_bootstrap()] is the route to a
#' robust one.
#'
#' @section What the standard error holds:
#' marginaleffects forms a standard error from the parameters `get_coef()`
#' holds, by the delta method. With the group-level effects and the field
#' parameters among them, `get_vcov()` gives the joint covariance of the
#' fixed effects, the variance parameters and the predicted effects, which is
#' the covariance [fitted.frmtmb_fit()] and `frm_linpred(se.fit = TRUE)`
#' read. So the standard error of a level from `predictions()` is
#' `fitted()`'s `Est.Error`, and an average, a slope or a contrast holds the
#' same uncertainty. On 168 fits with `(1 | g)` or `(1 + x | g)` on four
#' families, the standard errors of 2016 levels were within 1e-5 of
#' `fitted()`'s, and those of `avg_predictions()`, `avg_slopes()` and
#' `avg_comparisons()` were within 25 percent of the standard deviation of
#' 150 draws from the joint covariance on 164 of the fits. On the other 4,
#' a contrast of a group-level covariate at 8 groups, the delta method
#' itself is that far from the draws.
#'
#' Through 0.79.1 `get_coef()` held the population-level and distributional
#' coefficients alone, and the standard error held the group-level effects
#' and a smooth's coefficients fixed. On the same 168 fits,
#' `avg_predictions()` was more than 25 percent too wide on 77 percent of
#' them (median 2.03 times) and `avg_slopes()` on 52 percent (median 1.30
#' times); on a `gp()` field every level read one value.
#'
#' What no parameter holds is left out, with a warning of class
#' `frmtmb_interop_se_part` that names it:
#'
#' * A `me()` term. Every row reads as a new row, whose latent value brms draws
#'   from `N(x, sdx)`. The standard error of a level reads 0.07 where
#'   [frm_linpred()] reads 1.11. A slope, a contrast or a test of a coefficient
#'   on an identity link needs no such draw and is right: -0.491, standard
#'   error 0.0485. `get_vcov()` warns.
#' * A latent residual (an autocorrelation term on a family with no residual).
#'   A new row's latent value is in no parameter, and the fitted latents it
#'   continues from under `cov = TRUE` are left out of `get_coef()` (see
#'   above). `get_vcov()` warns.
#' * A fit whose objective integrates the group-level effects out
#'   (`quadrature = TRUE` or `importance =`). Its covariance has no rows for
#'   them, so they are held at their modes, as `fitted()` holds them, and says.
#'   `get_vcov()` warns.
#' * A grouping level the fit did not see (`allow_new_levels = TRUE`), and an
#'   exact `gp()` at a position the fit did not see. `fitted()` adds the
#'   block's variance and the field's kriging variance there. `get_predict()`
#'   warns once per call, from the first prediction of the Jacobian, which
#'   marginaleffects does not muffle, and counts the rows of each kind. A
#'   kriging variance below 1e-4 of the field's own variance is not counted;
#'   at the data and between data points it was below 1e-7 in the cases
#'   measured, and the level's standard error equals `fitted()`'s to 4
#'   digits there.
#' * A matrix passed as `vcov` that covers the coefficients alone (see
#'   above).
#'
#' On the response scale of a `me()` fit, the estimate is the mean over the
#' draw, as [fitted.frmtmb_fit()] reads it. `vcov = FALSE` gives the estimates
#' alone, with no standard error and no warning.
#'
#' marginaleffects' Jacobian is a finite difference; `fitted()` and
#' [frm_lp_basis()] differentiate exactly. Far from its data an exact `gp()`
#' is strongly curved in its length scale, and the two part: on a
#' `gp(x) + (1 | g)` fit with data on 0 to 6, the forward difference read
#' 0.9996, 1.0217, 1.0749, 1.0232 and 0.6265 times `fitted()`'s standard
#' error at x = 7, 8, 9, 10 and 12, and `numderiv = "fdcenter"` read 1.0006,
#' 1.0081, 1.2061, 1.1244 and 0.6441, no closer. Read a level there from
#' `fitted()`. A slope of an exact `gp()` at a small step `eps` reads the
#' field's nugget, which grows as `1 / eps`: on one fit with `x` on 0 to 6
#' its standard error was 0.0308 at the default step and at `eps = 1e-3`,
#' 0.0328 at `1e-4` and 0.1124 at `1e-5`, for the same estimate.
#'
#' @section brms's prediction arguments:
#' `re_formula`, `allow_new_levels`, `dpar` (also under brms's name
#' `nlpar`) and `resp` go to [frm_linpred()], as they go to brms's
#' prediction for a `brmsfit`. `re_formula = NA` or `~ 0` gives the
#' population-level prediction, and `NULL` (the default) keeps every
#' group-level effect. The arguments that marginaleffects passes for
#' other model classes and frmtmb does not take are refused by name:
#' lme4's `re.form` and `allow.new.levels`, brms's `sample_new_levels`,
#' `ndraws`, `draw_ids` and `incl_autocor`, and glmmTMB's `zitype`.
#' marginaleffects 1.0.0 keeps a fixed
#' list of the arguments that it knows for each model class, and a
#' package cannot add to that list. So marginaleffects warns that
#' `re_formula` is "not known to be supported" for a `frmtmb_fit`, and
#' then passes it on. The argument has its effect.
#'
#' @name frmtmb-marginaleffects
#' @return This page documents the marginaleffects methods and returns
#'   nothing.
#' @seealso [frmtmb-emmeans], [vcov_cluster()], [fitted()] and
#'   [frm_lp_basis()], which give the same delta-method standard errors
#'   with an analytic Jacobian.
#' @examples
#' \donttest{
#' if (requireNamespace("marginaleffects", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- data.frame(x = rnorm(120), g = factor(rep(1:12, each = 10)))
#'   d$y <- 1 + 0.5 * d$x + rnorm(12)[d$g] + rnorm(120)
#'   fit <- frm(y ~ x + (1 | g), data = d)
#'   nd <- data.frame(x = c(-1, 1), g = factor(1, levels = 1:12))
#'   # the standard error holds the group-level effects, as fitted() does
#'   marginaleffects::predictions(fit, newdata = nd)
#'   fitted(fit, newdata = nd)
#'   # population-level predictions; marginaleffects warns that it does not
#'   # know re_formula for this class, and passes it on
#'   suppressWarnings(marginaleffects::predictions(fit, newdata = nd,
#'                                                 re_formula = NA))
#'   # a cluster-robust covariance
#'   fit0 <- frm(y ~ x, data = d)
#'   marginaleffects::avg_slopes(fit0, variables = "x", vcov = ~ g)
#' }
#' }
NULL

#' The parameter vector every delta-method seam perturbs, and its
#' names.
#'
#' It is every estimated coefficient plus the parameters an ordinal fit
#' keeps outside `beta` and `betad`: the thresholds and the `cs()`
#' coefficients, on their INTERNAL scale and under the template's names
#' (`tau_raw_1`, `bcs1_1`).
#'
#' They have to be here. marginaleffects builds its Jacobian by
#' perturbing `get_coef()` one entry at a time and re-predicting, so a
#' parameter the vector leaves out contributes nothing to the standard
#' error, and an ordinal prediction depends on the thresholds. Measured
#' on `bf(ord ~ x) + cumulative()`, `avg_slopes()` reported 0.00029 for
#' the middle category where `MASS::polr` reports 0.02016, a factor of
#' 69, on a point estimate that agreed to five decimals.
#'
#' A `mo()` simplex is a parameter of the same kind: a prediction at an
#' interior category reads its coordinates. Through 0.75.0 they were
#' left out, so `predictions()` on `y ~ mo(k) + z` at k = 2 and 3 gave
#' standard errors of 0.0846 and 0.1035 where the exact ones (the
#' `factor(k)` linear model) are 0.1220 and 0.1142. `simplex = FALSE`
#' gives the vector without them, for the readers that report
#' coefficients rather than differentiate predictions (`dfbeta()`,
#' insight).
#'
#' A simplex with a category no row is in (`se_mo_gaps()`) is carried
#' as the cumulative weights at the interior categories that rows are
#' in, `<zeta>_cum<c>`, and not as its chart coordinates
#' (`interop_mo_gaps()`): those are what the data determine, so their
#' covariance is finite, and a prediction at an empty category gets
#' `NaN` from `set_coef()` alone.
#'
#' @noRd
interop_coef_names <- function(model, simplex = TRUE) {
  nm <- estimated_coef_names(model)
  tpl <- model$frame[["par_template"]]
  gaps <- if (simplex) interop_mo_gaps(model) else list()
  for (cp in interop_extra_comps(model, simplex)) {
    g <- gaps[[cp]]
    v <- if (!is.null(g)) {
      paste0(cp, "_cum", g$obs, recycle0 = TRUE)
    } else {
      names(tpl[[cp]])
    }
    if (is.null(v)) {
      v <- paste0(cp, "_", seq_along(tpl[[cp]]), recycle0 = TRUE)
    }
    nm <- c(nm, v)
  }
  nm
}

#' @noRd
interop_coef_vector <- function(model, simplex = TRUE) {
  est <- model$estimates
  bd <- est[["betad"]]
  if (length(model$frame[["betad_fixed_idx"]])) {
    bd <- bd[-model$frame[["betad_fixed_idx"]]]
  }
  v <- c(est[["beta"]], bd)
  gaps <- if (simplex) interop_mo_gaps(model) else list()
  for (cp in interop_extra_comps(model, simplex)) {
    g <- gaps[[cp]]
    v <- c(v, if (!is.null(g)) {
      cumsum(mo_simplex(est[[cp]], g$mi[["chart"]]))[g$obs]
    } else {
      as.numeric(est[[cp]])
    })
  }
  stats::setNames(unname(v), interop_coef_names(model, simplex))
}

#' The `mo()` simplexes of the interop vector that have a category no
#' row is in (`se_mo_gaps()`), keyed by their template component: the
#' term, its empty interior categories `gap`, and the interior
#' categories rows are in, `obs`.
#'
#' At an empty category `c` the weights `w_c` and `w_(c + 1)` enter
#' every row only through their sum, so the chart coordinates are not
#' determined and their covariance is `NaN`. The cumulative weight
#' `S_c = w_1 + ... + w_c` at an observed category moves no prediction
#' along that direction, so `S_obs` is determined, and its covariance
#' from the fit's covariance conditional on the lost directions
#' (`cov_fixed_prop`) is the one `fitted()` reads. marginaleffects
#' perturbs `S_obs`; `set_coef()` sets `S` at an empty category to
#' `NaN`, so a prediction there is `NaN` under every perturbation and
#' so is its standard error, while every other one is finite.
#'
#' @noRd
interop_mo_gaps <- function(model) {
  out <- list()
  cps <- interop_extra_comps(model)
  for (g in se_mo_gaps(model)) {
    cp <- g$mi[["zeta"]]
    if (!cp %in% cps || !is.null(out[[cp]])) next
    out[[cp]] <- list(mi = g$mi, gap = g$gap,
                      obs = setdiff(seq_len(g$mi[["D"]] - 1L), g$gap))
  }
  out
}

#' Positions in the interop vector of the coefficients of `mo()` terms
#' with one category (`D = 0`). Such a term is 0 on every row of the
#' data and of every new data set the term accepts, so no prediction
#' reads the coefficient, and the data do not determine it.
#'
#' @noRd
interop_mo_const <- function(model) {
  tpl <- model$frame[["par_template"]]
  nb <- length(tpl[["beta"]])
  keep <- setdiff(seq_along(tpl[["betad"]]), model$frame[["betad_fixed_idx"]])
  pos <- integer(0)
  for (lp in model$frame[["linpreds"]] %||% list()) {
    for (mi in lp[["mo"]] %||% list()) {
      if (!identical(as.integer(mi[["D"]]), 0L)) next
      i <- lp[["idx"]][mi[["col"]]]
      pos <- c(pos, switch(lp[["par"]] %||% "",
                           beta = i,
                           betad = nb + match(i, keep),
                           NA_integer_))
    }
  }
  pos[!is.na(pos)]
}

#' The positions in the outer parameter vector (`map`, as
#' `outer_par_map()` gives it) of the coefficients of `mo()` terms on one
#' value (`interop_mo_const()`). Empty under REML, where the
#' population-level coefficients are not outer parameters.
#'
#' @noRd
mo_const_outer_pos <- function(fit, map = outer_par_map(fit)) {
  tpl <- fit$frame[["par_template"]]
  keep <- setdiff(seq_along(tpl[["betad"]]), fit$frame[["betad_fixed_idx"]])
  pos <- integer(0)
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    for (mi in lp[["mo"]] %||% list()) {
      if (!identical(as.integer(mi[["D"]]), 0L)) next
      i <- lp[["idx"]][mi[["col"]]]
      at <- switch(lp[["par"]] %||% "",
                   beta = which(map$comp == "beta")[i],
                   betad = which(map$comp == "betad")[match(i, keep)],
                   NA_integer_)
      pos <- c(pos, at)
    }
  }
  pos[!is.na(pos)]
}

#' The template components the interop vector carries beyond the
#' coefficients: an ordinal fit's extras, then, with `simplex`, the
#' coordinates of every `mo()` simplex that the fit estimates.
#'
#' @noRd
interop_extra_comps <- function(model, simplex = TRUE) {
  out <- ord_extra_comps(model)
  if (!simplex) return(out)
  tpl <- model$frame[["par_template"]]
  mo <- character(0)
  for (lp in model$frame[["linpreds"]] %||% list()) {
    for (mi in lp[["mo"]] %||% list()) mo <- c(mo, mi[["zeta"]])
  }
  mo <- unique(mo)
  # only coordinates the outer vector holds have a covariance
  rn <- tryCatch(names(model$opt$par), error = function(e) NULL)
  mo <- mo[vapply(mo, function(cp) length(tpl[[cp]]) > 0L &&
                    (is.null(rn) || cp %in% rn), NA)]
  c(out, setdiff(mo, out))
}

#' The covariance of `interop_coef_vector()`.
#'
#' `vcov_estimated()` when there is nothing outside the coefficients,
#' so the matrix every other fit gets is unchanged, bit for bit.
#' Otherwise the joint matrix `hypothesis()` already assembles, cut
#' down to these rows and put in this order.
#'
#' `Vfull`, a covariance over the whole outer parameter vector in
#' `vcov(full = TRUE)`'s order (a sandwich), is cut down and carried to
#' the same coordinates instead of the fit's own. `Vfull_p` is the same
#' matrix before the rows of the lost parameters were set to `NaN`
#' (`cluster_sandwich_full()`), which the carrying of a simplex with an
#' empty category reads, as the default reads `cov_fixed_prop`.
#'
#' Two kinds of `mo()` term change the fit's own matrix. A simplex with
#' an empty category is carried to its cumulative weights at the
#' observed categories (`interop_mo_gaps()`). A one-category term's
#' coefficient gets a covariance of 0, not `NaN`: no prediction reads
#' it, and marginaleffects forms `J V J'` itself, where a `NaN` makes
#' every standard error `NaN` although that column of `J` is 0.
#'
#' @noRd
interop_vcov <- function(model, simplex = TRUE, Vfull = NULL,
                         Vfull_p = NULL) {
  se_flush_deferred(model)
  cps <- interop_extra_comps(model, simplex)
  const <- if (simplex) interop_mo_const(model) else integer(0)
  gaps <- if (simplex) interop_mo_gaps(model) else list()
  nm <- interop_coef_names(model, simplex)
  zero_const <- function(V) {
    V[const, ] <- 0
    V[, const] <- 0
    V
  }
  if (!is.null(Vfull)) {
    om <- outer_par_map(model)
    if (nrow(Vfull) != length(om$comp)) {
      frm_stop("the covariance does not cover the outer parameter vector ",
               "(", nrow(Vfull), " rows for ", length(om$comp), ")",
               call. = FALSE)
    }
    pc <- list(comp = om$comp, V = Vfull, Vp = Vfull_p %||% Vfull)
  } else {
    V0 <- vcov_estimated(model)
    if (!length(cps)) return(zero_const(V0))
    pc <- tryCatch(suppressWarnings(hyp_par_cov(
      model, extra = setdiff(cps, ord_extra_comps(model)))),
      error = keep_missing(NULL))
    if (is.null(pc)) return(zero_const(V0))
  }
  ord <- unlist(lapply(c("beta", "betad", cps),
                       function(cp) which(pc$comp == cp)))
  rc <- pc$comp[ord]
  # the rows each component gives: a gap simplex its observed
  # categories, every other component its own
  n_rows <- sum(!rc %in% names(gaps)) +
    sum(vapply(gaps, function(g) length(g$obs), 0L))
  if (n_rows != length(nm)) {
    if (is.null(Vfull)) return(zero_const(V0))
    frm_stop("the covariance does not line up with get_coef()",
             call. = FALSE)
  }
  if (!length(gaps)) {
    V <- as.matrix(pc$V[ord, ord, drop = FALSE])
    dimnames(V) <- list(nm, nm)
    return(zero_const(V))
  }
  # rows of the fit's chart coordinates become rows of the cumulative
  # weights S_obs: V_S = G Vp G', with Vp the covariance conditional on
  # the lost directions, which S_obs does not move along
  shown <- diag(as.matrix(pc$V[ord, ord, drop = FALSE]))
  G <- matrix(0, length(nm), length(ord))
  keep_nan <- logical(length(nm))
  # which rows are cumulative weights, and the source row of every other
  srow <- logical(length(nm))
  src <- integer(length(nm))
  i <- 0L
  j <- 1L
  while (j <= length(ord)) {
    cp <- rc[j]
    g <- gaps[[cp]]
    if (is.null(g)) {
      i <- i + 1L
      G[i, j] <- 1
      src[i] <- j
      keep_nan[i] <- !is.finite(shown[j])
      j <- j + 1L
      next
    }
    cols <- j + seq_len(sum(rc == cp)) - 1L
    Js <- mo_gap_cum_jacobian(model, cp, g)
    rows <- i + seq_along(g$obs)
    G[rows, cols] <- Js
    srow[rows] <- TRUE
    i <- i + length(g$obs)
    j <- max(cols) + 1L
  }
  Vp <- as.matrix(pc$Vp[ord, ord, drop = FALSE])
  V <- G %*% Vp %*% t(G)
  V <- (V + t(V)) / 2
  # a parameter the fit lost for another reason keeps its NaN
  V[keep_nan, ] <- NaN
  V[, keep_nan] <- NaN
  dimnames(V) <- list(nm, nm)
  V <- zero_const(V)
  # The conditional covariance can itself be NaN, on a fit that lost
  # another direction as well (a (mo(x) | g) gap fit at cor = 1, seed
  # 23): then every entry was NaN, silently. Fall back to the
  # covariance shown, with the simplex rows NaN, and say why, as 0.76.0
  # did on every gap fit.
  if (!all(is.finite(V[!keep_nan, !keep_nan]))) {
    # by index, not through G: a product with a NaN entry is NaN even
    # where G is 0
    Vs <- matrix(NaN, length(nm), length(nm), dimnames = list(nm, nm))
    k <- src[!srow]
    Vs[!srow, !srow] <- as.matrix(pc$V[ord, ord, drop = FALSE])[k, k]
    # a user's matrix is warned about by interop_vcov_checked()
    if (is.null(Vfull)) mo_gap_lost_warning(model, names(gaps))
    V <- zero_const(Vs)
  }
  V
}

#' The Jacobian of the cumulative weights at a gap simplex's observed
#' categories (`interop_mo_gaps()`) in its chart coordinates: the rows
#' `get_coef()` carries for that simplex, as functions of the rows the
#' fit's covariance has.
#'
#' @noRd
mo_gap_cum_jacobian <- function(model, cp, g) {
  z <- model$estimates[[cp]]
  Jw <- RTMB::MakeTape(function(x) mo_simplex(x, g$mi[["chart"]]),
                       z)$jacobian(z)
  Js <- apply(Jw, 2L, cumsum)
  matrix(Js, nrow = nrow(Jw))[g$obs, , drop = FALSE]
}

#' The warning of `get_vcov()` on a fit with an empty `mo()` category
#' whose covariance on the determined directions could not be formed,
#' because the fit lost another direction as well: the simplex rows are
#' `NaN`, so every standard error marginaleffects forms is.
#'
#' @noRd
mo_gap_lost_warning <- function(fit, zeta) {
  cache <- fit$cache
  if (is.environment(cache) && isTRUE(cache[["warned_nan_mo_lost"]])) {
    return(invisible())
  }
  if (is.environment(cache)) assign("warned_nan_mo_lost", TRUE, envir = cache)
  frm_warning(
    "get_vcov(): a mo() term of this fit has a category that no row is ",
    "in, and the fit lost another direction as well, so the covariance ",
    "of its simplex (", paste(zeta, collapse = ", "), ") on the ",
    "directions the data determine could not be formed. Its rows are ",
    "NaN, and so is every standard error marginaleffects forms on this ",
    "fit. fitted(), predict() and emmeans give NaN only where a ",
    "prediction moves along a lost direction", call. = FALSE,
    class = "frmtmb_cov_products")
  invisible()
}

#' A factor `K` of the coefficient covariance, `V = K K'`, where the fit
#' holds its covariance as one (se_reparam_cov(), or sdr_unwhiten()'s
#' joint factor under REML); NULL otherwise.
#' `extra = FALSE` gives the rows of vcov_estimated(), `TRUE` those of
#' interop_vcov(), in the same order and with the same names. A caller
#' that inverts `V` reads `K` instead (root_inv_quad()): on a degree-8
#' raw polynomial solve() of the whole matrix stops as computationally
#' singular, and at degree 6 it loses 6e-4 of a Cook's distance.
#'
#' @noRd
coef_vcov_root <- function(model, extra = TRUE, simplex = TRUE) {
  integ <- model$REML || isTRUE(model$control$profile)
  # an integrated beta's rows are the joint factor's, which a fit with a
  # centered block takes on its centered tape (sdr_joint_of())
  sdr <- tryCatch(if (integ) sdr_joint_of(model) else sdr_of(model),
                  error = keep_missing(NULL))
  if (integ && isTRUE(sdr$joint_lossy)) joint_lossy_warn(model)
  # under REML the coefficients are rows of the joint factor
  # (sdr_unwhiten()), in the joint precision's order
  root <- if (integ) sdr$joint_root else sdr$cov_fixed_root
  if (is.null(root)) return(NULL)
  rn <- rownames(if (integ) sdr$jointPrecision else sdr$cov.fixed)
  # rows of chart coordinates are not rows of cumulative weights
  # (interop_mo_gaps())
  if (extra && simplex && length(interop_mo_gaps(model))) return(NULL)
  cps <- c("beta", "betad", if (extra) interop_extra_comps(model, simplex))
  ord <- unlist(lapply(cps, function(cp) which(rn == cp)))
  nm <- if (extra) interop_coef_names(model, simplex) else
    estimated_coef_names(model)
  if (length(ord) != length(nm) || nrow(root) != length(rn)) return(NULL)
  K <- root[ord, , drop = FALSE]
  rownames(K) <- nm
  K
}

#' The parameters a prediction reads beyond `interop_coef_vector()`: the
#' group-level effects `b` and, for a block whose coefficients are a
#' function of its covariance parameters (an exact `gp()`'s `sd L z`, an
#' `rr` block's loadings), those `theta`.
#'
#' marginaleffects forms `J V J'` over `get_coef()`, so a parameter left
#' out of it is held at its estimate. Through 0.79.1 these were left out,
#' and the standard error of `avg_predictions()` was off by more than 25
#' percent on 77 percent of 168 mixed fits, `avg_slopes()` on 52 percent.
#' With them, the delta method reads
#' the joint covariance of the fixed effects, the variance parameters and
#' the predicted effects, which is what `fitted()` and
#' `frm_linpred(se.fit = TRUE)` read.
#'
#' Left out: a latent residual's `b`, one per fitted row. marginaleffects
#' passes every row as new, and a new row reads them only under
#' `cov = TRUE`, through the conditional mean it continues from; holding
#' them in would cost one prediction per fitted row, and on a measured
#' fit the SEs moved by 1 to 6 percent, so they stay out and
#' `interop_warn_se_part()` names the latent
#' residual on such a fit; a group-level term under
#' `re_formula = NA` (a smooth's coefficients stay, as `re_formula` does
#' not drop a smooth); and every `b` of a fit whose objective integrates
#' them out (quadrature or importance), which has no covariance for them.
#' `NULL` when nothing is added.
#'
#' @noRd
interop_re_part <- function(model, dots = list()) {
  blocks <- model$frame[["re_blocks"]] %||% list()
  if (!length(blocks) || !interop_has_b(model)) return(NULL)
  keep_re <- re_form_keeps(dots[["re_formula"]])
  # a row at a level the fit did not see reads the mean over that level's
  # effect (fitted_me_moments()), which reads its block's theta
  new_lv <- isTRUE(dots[["allow_new_levels"]])
  b_idx <- integer(0)
  th_idx <- integer(0)
  for (bk in blocks) {
    cs <- bk[["covstruct"]]
    if (identical(cs, "latres")) next
    if (!keep_re && !cs %in% c("smooth", "gp", "hsgp")) next
    b_idx <- c(b_idx, bk[["b_idx"]])
    if (block_reads_theta(bk) ||
          (new_lv && !cs %in% c("smooth", "gp", "hsgp"))) {
      th_idx <- c(th_idx, bk[["theta_idx"]])
    }
  }
  th_idx <- sort(unique(th_idx))
  b_idx <- sort(unique(b_idx))
  if (!length(b_idx)) return(NULL)
  comp <- c(rep("theta", length(th_idx)), rep("b", length(b_idx)))
  idx <- c(th_idx, b_idx)
  list(comp = comp, idx = idx, names = interop_re_names(model, comp, idx))
}

#' Whether the objective holds `b` as its inner parameters, one per
#' effect, so that the joint covariance has a row for each.
#'
#' @noRd
interop_has_b <- function(model) {
  env <- tryCatch(model$obj$env, error = function(e) NULL)
  if (is.null(env)) return(FALSE)
  rnd <- names(env$par)[env$random]
  sum(rnd == "b") == length(model$estimates[["b"]]) &&
    length(model$estimates[["b"]]) > 0L
}

#' Whether a block's coefficients read its covariance parameters, as
#' `expand_b()` reads them.
#'
#' @noRd
block_reads_theta <- function(bk) {
  cs <- bk[["covstruct"]]
  if (cs %in% c("gp", "rr")) return(TRUE)
  block_expands(bk) && isTRUE(cs_entry(cs)[["expand"]][["uses_theta"]])
}

#' The names of `interop_re_part()`'s entries: `frm_lp_basis()`'s
#' `coef_names`, `b.<term>.<level>.<coef>` and `theta.<name>`, unique
#' against the coefficient names before them.
#'
#' @noRd
interop_re_names <- function(model, comp, idx) {
  tpl <- model$frame[["par_template"]]
  lb <- b_coef_labels(model)
  if (length(lb) != length(tpl[["b"]])) {
    lb <- as.character(seq_along(tpl[["b"]]))
  }
  lt <- names(tpl[["theta"]])
  if (length(lt) != length(tpl[["theta"]])) {
    lt <- as.character(seq_along(tpl[["theta"]]))
  }
  isb <- comp == "b"
  nm <- character(length(idx))
  nm[isb] <- paste0("b.", lb[idx[isb]])
  nm[!isb] <- paste0("theta.", lt[idx[!isb]])
  before <- interop_coef_names(model)
  make.unique(c(before, nm))[length(before) + seq_along(nm)]
}

#' The rows of the joint covariance (`rn`, its component names) that give
#' each entry of `interop_coef_vector()`, as a matrix `M`: that vector's
#' covariance is `M V M'`. A selection, except for a `mo()` simplex with
#' an empty category, whose rows are the cumulative weights. `NULL` when
#' the two do not line up.
#'
#' @noRd
interop_joint_map <- function(model, rn) {
  gaps <- interop_mo_gaps(model)
  nm <- interop_coef_names(model)
  M <- matrix(0, length(nm), length(rn))
  i <- 0L
  for (cp in c("beta", "betad", interop_extra_comps(model))) {
    pos <- which(rn == cp)
    g <- gaps[[cp]]
    if (is.null(g)) {
      if (i + length(pos) > length(nm)) return(NULL)
      M[cbind(i + seq_along(pos), pos)] <- 1
      i <- i + length(pos)
      next
    }
    Js <- mo_gap_cum_jacobian(model, cp, g)
    if (ncol(Js) != length(pos) || i + nrow(Js) > length(nm)) return(NULL)
    M[i + seq_len(nrow(Js)), pos] <- Js
    i <- i + nrow(Js)
  }
  if (i != length(nm)) return(NULL)
  M
}

#' The joint covariance over every parameter, fixed and random, with the
#' outer block replaced by `Vf`, a covariance over the outer parameter
#' vector (a sandwich): the random block is the inner one plus `Vf`
#' carried into the effects, `Qrr^-1 + J Vf J'` with
#' `J = -Qrr^-1 Qrf`, as `joint_cov_repair()` carries the model's own.
#' `NULL` when the fit has no joint precision, `Vf` does not cover the
#' outer vector, or the inner block has more rows than
#' `frmtmb.latres_dense_rows` (as `get_joint_cov()` refuses a dense latent
#' block), so that the caller says the effects are held.
#'
#' Only the outer part, `J Vf J'`, follows `Vf`; the conditional part
#' `Qrr^-1` stays the model's. The inverse is dense, `n x n` over the inner
#' rows, hence the guard; at 1000 rows of `(1 + x | g)` it took 0.02 s, and
#' `predictions(vcov = ~ g)` spent 15.8 of its 19.5 s in `vcov_cluster()`.
#'
#' @noRd
interop_joint_from_outer <- function(model, Vf) {
  Q <- tryCatch(joint_precision(model), error = keep_missing(NULL))
  if (is.null(Q)) return(NULL)
  p <- nrow(Q)
  r <- model$obj$env$random
  f <- setdiff(seq_len(p), r)
  if (!length(r) || length(f) != nrow(Vf)) return(NULL)
  if (length(r) > getOption("frmtmb.latres_dense_rows", 20000L)) return(NULL)
  # a fit with a centered tape carries Vf in the centered coordinates and
  # maps the whole back exactly (interop_joint_centered())
  Vc <- tryCatch(interop_joint_centered(model, Vf, rownames(Q)),
                 error = keep_missing(NULL))
  if (!is.null(Vc)) return(Vc)
  # the inverse below is in the user's coordinates, which a centered fit's
  # reader check measures (joint_reader_check())
  joint_reader_check(model, sdr_joint_of(model), Q)
  Wrr <- tryCatch(as.matrix(Matrix::solve(Q[r, r, drop = FALSE])),
                  error = function(e) NULL)
  if (is.null(Wrr) || !all(is.finite(Wrr))) return(NULL)
  J <- -Wrr %*% as.matrix(Q[r, f, drop = FALSE])
  JV <- J %*% Vf
  V <- matrix(0, p, p, dimnames = list(rownames(Q), rownames(Q)))
  V[r, r] <- Wrr + tcrossprod(JV, J)
  V[r, f] <- JV
  V[f, r] <- t(JV)
  V[f, f] <- Vf
  list(V = V, names = rownames(Q))
}

#' interop_joint_from_outer() for a fit whose joint precision was taken on
#' its centered tape (`joint_center`, sdr_joint_of()): `Vf` carried into
#' the centered coordinates, `Vfc = K_f^-1 Vf K_f^-T`, the joint
#' covariance formed there from the centered precision,
#' `[Qc_rr^-1 + Jc Vfc Jc', Jc Vfc; ., Vfc]` with `Jc = -Qc_rr^-1 Qc_rf`,
#' and mapped back exactly, `K Vc K'`. NULL without a centered map.
#'
#' The inverse of the inner block in the user's coordinates gave
#' predictions(vcov = ~ g) SEs 160 to 220 percent off at a year's sd of
#' 0.01, with no warning.
#'
#' @noRd
interop_joint_centered <- function(model, Vf, names) {
  jc <- sdr_joint_of(model)$joint_center
  if (is.null(jc)) return(NULL)
  p <- length(names)
  r <- jc$r
  f <- jc$f
  # [[ ]]: `jc$K` partly matches `Ki` where `K` is absent
  if (is.null(jc[["K"]]) || nrow(jc[["K"]]) != p ||
        length(f) != nrow(Vf)) {
    return(NULL)
  }
  Kif <- as.matrix(jc$Ki[f, f, drop = FALSE])
  Vfc <- Kif %*% as.matrix(Vf) %*% t(Kif)
  Qc <- jc$Qc
  L <- Matrix::Cholesky(Matrix::forceSymmetric(Qc[r, r, drop = FALSE]))
  Wc <- as.matrix(Matrix::solve(L, Matrix::Diagonal(length(r))))
  Jc <- -as.matrix(Matrix::solve(L, Qc[r, f, drop = FALSE]))
  JV <- Jc %*% Vfc
  Vc <- matrix(0, p, p)
  Vc[r, r] <- Wc + tcrossprod(JV, Jc)
  Vc[r, f] <- JV
  Vc[f, r] <- t(JV)
  Vc[f, f] <- Vfc
  # K is block diagonal and sparse
  V <- as.matrix(jc[["K"]] %*% Vc %*% Matrix::t(jc[["K"]]))
  # the outer block is the caller's own
  V[f, f] <- as.matrix(Vf)
  if (!all(is.finite(V))) return(NULL)
  dimnames(V) <- list(names, names)
  list(V = (V + t(V)) / 2, names = names)
}

#' `V0`, a covariance over `interop_coef_vector()`, with the rows of
#' `interop_re_part()` added from the joint covariance: the model's own
#' (`get_joint_cov()`), or one carried from `Vf` over the outer vector
#' (`interop_joint_from_outer()`). The block over the coefficients stays
#' `V0`, so their standard errors are `vcov()`'s and every reader of
#' coefficients alone is unchanged.
#'
#' Attribute `held` names what the result leaves out: "re" when the
#' effects could not be added, so marginaleffects holds them at their
#' modes.
#'
#' @noRd
interop_vcov_re <- function(model, V0, dots = list(), Vf = NULL) {
  rp <- interop_re_part(model, dots)
  if (is.null(rp)) return(V0)
  held <- function(why) {
    attr(V0, "held") <- why
    V0
  }
  jc <- if (is.null(Vf)) {
    tryCatch(get_joint_cov(model), error = function(e) NULL)
  } else {
    interop_joint_from_outer(model, Vf)
  }
  if (is.null(jc$V) || is.null(jc$names)) return(held("re"))
  rn <- jc$names
  pos <- list(b = which(rn == "b"), theta = which(rn == "theta"))
  if (length(pos$b) != length(model$estimates[["b"]]) ||
        (any(rp$comp == "theta") &&
           length(pos$theta) != length(model$estimates[["theta"]]))) {
    return(held("re"))
  }
  isb <- rp$comp == "b"
  apos <- integer(length(rp$idx))
  apos[isb] <- pos$b[rp$idx[isb]]
  apos[!isb] <- pos$theta[rp$idx[!isb]]
  M <- interop_joint_map(model, rn)
  if (is.null(M) || nrow(M) != nrow(V0)) return(held("re"))
  Vj <- jc$V
  C <- M %*% as.matrix(Vj[, apos, drop = FALSE])
  A <- as.matrix(Vj[apos, apos, drop = FALSE])
  # a coefficient no prediction reads (a one-value mo() term) has 0 in V0
  # and keeps it here; a row V0 lost keeps its NaN
  const <- interop_mo_const(model)
  C[const, ] <- 0
  C[!is.finite(diag(as.matrix(V0))), ] <- NaN
  nm <- c(rownames(V0), rp$names)
  V <- rbind(cbind(as.matrix(V0), C), cbind(t(C), (A + t(A)) / 2))
  dimnames(V) <- list(nm, nm)
  V
}

#' Whether this call is inside `marginaleffects::hypotheses()` called on a
#' `frmtmb_fit` itself: a test of the model's own coefficients, the
#' default joint test (`joint = TRUE`) among them.
#'
#' marginaleffects gives `get_coef()` and `get_vcov()` no argument that
#' says which kind of call they serve. Its joint test calls both with no
#' argument at all (`joint_test()`), exactly as a prediction's Jacobian
#' calls `get_coef()`, so with the group-level effects in `get_coef()` the
#' default joint test was a Wald test that the 24 modes of a `(1 + x | g)`
#' fit are 0 (F 328 on 27 df, against 15.4 on 3).
#' The `internal_call` key reaches
#' `get_coef()` from `avg_slopes()` only, not from `predictions()` or
#' `avg_comparisons()`, so it cannot key the effects in. `hypotheses()` and
#' its `model` argument are marginaleffects' exported interface, so the
#' frame of that function is read instead: matched by identity, not by
#' name.
#'
#' A function given as `hypothesis` is not such a test: marginaleffects hands
#' it the model and differentiates whatever it returns, `avg_predictions(x)`
#' for one, so there the effects stay in. Held fixed, that standard error was
#' 1.774 where the call alone reads 0.143.
#'
#' @noRd
interop_in_hypotheses <- function() {
  hyp <- tryCatch(getExportedValue("marginaleffects", "hypotheses"),
                  error = function(e) NULL)
  if (is.null(hyp)) return(FALSE)
  for (i in rev(seq_len(sys.nframe()))) {
    if (!identical(sys.function(i), hyp)) next
    m <- tryCatch(get("model", envir = sys.frame(i), inherits = FALSE),
                  error = function(e) NULL)
    if (!inherits(m, "frmtmb_fit")) next
    h <- tryCatch(get("hypothesis", envir = sys.frame(i), inherits = FALSE),
                  error = function(e) NULL)
    return(!is.function(h))
  }
  FALSE
}

#' The coordinates marginaleffects differentiates in on a fit whose
#' joint precision was taken on its centered tape (`joint_center`,
#' sdr_joint_of()): `u = a0 + D^-1 M^-1 (v - v_hat)`, with `v` the vector
#' get_coef() gives in the user's coordinates, `M` its rows of the exact
#' map `K` (each level's effects by its block's `T`, the coefficients by
#' the outer map), and `D` the standard errors of `M^-1 v`. Their
#' covariance is the correlation matrix of the centered coordinates,
#' formed from the centered precision itself, and every `u` is `a0` at
#' the estimates, so marginaleffects' step, `sqrt(eps) |u|`, is the same
#' share of each standard error (3e-5 at `a0` = 2048).
#'
#' In the user's coordinates its product `J V J'` of a finite-difference
#' `J` with the whole matrix lost the digits the cancellation of a year's
#' loads multiplies: predictions() SEs 1.7e-4 to 2.6e-4 off the twin's at
#' a year's sd of 0.1, which a gate on one cancellation per fit refused
#' with averages accurate to 1e-7.
#' The centered coordinates alone were no better: marginaleffects
#' steps by `sqrt(eps)` of a value, and a prediction formed in the user's
#' coordinates carries the year's rounding, so the step has to be a share
#' of the standard error (in-sample SEs within
#' 8.3e-6 down to a sd of 0.01, gaussian and poisson).
#'
#' `list(names, cnames, M, Mi, D, Vc, vhat)`, or NULL, and the user's
#' coordinates are kept, where the fit has no centered map, in a test of
#' the coefficients themselves (interop_in_hypotheses()), where a `mo()`
#' term changes the vector's rows, where the map mixes a row of the
#' vector with one outside it, where the centered covariance disagrees
#' with vcov() on a coefficient's variance by more than 1e-6 (a rescued
#' outer covariance), or where the in-sample loads still cancel in these
#' coordinates by more than interop_center_kappa_max. Kept in the fit's
#' cache for the rows asked for.
#'
#' @noRd
interop_centered <- function(model, dots = list()) {
  if (interop_in_hypotheses()) return(NULL)
  rp <- interop_re_part(model, dots)
  nm <- c(interop_coef_names(model), rp$names)
  cache <- model$cache
  hits <- if (is.environment(cache)) cache$interop_centered else NULL
  for (h in hits) if (identical(h$names, nm)) return(h$ic)
  ic <- tryCatch(interop_centered0(model, rp, nm), error = keep_missing(NULL))
  if (is.environment(cache)) {
    cache$interop_centered <- c(hits, list(list(names = nm, ic = ic)))
  }
  ic
}

#' @noRd
interop_centered0 <- function(model, rp, nm) {
  sdr <- sdr_joint_of(model)
  jc <- sdr$joint_center
  if (is.null(jc) || length(interop_mo_gaps(model)) ||
        length(interop_mo_const(model))) {
    return(NULL)
  }
  rn <- names(model$obj$env$par)
  pos <- unlist(lapply(c("beta", "betad", interop_extra_comps(model)),
                       function(cp) which(rn == cp)))
  nc <- length(pos)
  if (nc != length(interop_coef_names(model))) return(NULL)
  if (!is.null(rp)) {
    isb <- rp$comp == "b"
    rpos <- integer(length(rp$idx))
    rpos[isb] <- which(rn == "b")[rp$idx[isb]]
    rpos[!isb] <- which(rn == "theta")[rp$idx[!isb]]
    pos <- c(pos, rpos)
  }
  if (length(pos) != length(nm) || anyNA(pos) || anyDuplicated(pos)) {
    return(NULL)
  }
  K <- jc[["K"]]
  if (is.null(K)) return(NULL)
  M <- as.matrix(K[pos, pos, drop = FALSE])
  if (length(pos) < nrow(K)) {
    off <- K[pos, -pos, drop = FALSE]
    if (length(off) && max(abs(off)) > 1e-12 * max(abs(M))) return(NULL)
  }
  Mi <- as.matrix(jc$Ki[pos, pos, drop = FALSE])
  if (max(abs(M %*% Mi - diag(length(pos)))) > 1e-8) return(NULL)
  L <- Matrix::Cholesky(Matrix::forceSymmetric(jc$Qc))
  E <- Matrix::sparseMatrix(i = pos, j = seq_along(pos), x = 1,
                            dims = c(nrow(K), length(pos)))
  Vc <- as.matrix(Matrix::solve(L, E))[pos, , drop = FALSE]
  Vc <- (Vc + t(Vc)) / 2
  D <- sqrt(diag(Vc))
  if (!all(is.finite(Vc)) || !all(is.finite(D)) || any(D <= 0)) return(NULL)
  # the coefficients' variances are vcov()'s
  ci <- seq_len(nc)
  v_user <- rowSums((M[ci, , drop = FALSE] %*% Vc) * M[ci, , drop = FALSE])
  v0 <- diag(as.matrix(interop_vcov(model)))
  if (length(v0) != nc || !all(is.finite(v0)) ||
        max(abs(v_user - v0) / v0) > 1e-6) {
    return(NULL)
  }
  Vu <- Vc / outer(D, D)
  Lr <- joint_probe_rows_of(model, rn)
  if (is.null(Lr) || ncol(Lr) != length(rn)) return(NULL)
  Au <- (Lr[, pos, drop = FALSE] %*% M) * rep(D, each = nrow(Lr))
  Au <- Au[rowSums(Au != 0) > 0, , drop = FALSE]
  if (!nrow(Au)) return(NULL)
  kap <- max(rowSums((abs(Au) %*% abs(Vu)) * abs(Au)) /
               rowSums((Au %*% Vu) * Au))
  if (!is.finite(kap) || kap > interop_center_kappa_max) return(NULL)
  est <- model$estimates
  vhat <- interop_coef_vector(model)
  if (!is.null(rp)) {
    extra <- numeric(length(rp$idx))
    extra[isb] <- est[["b"]][rp$idx[isb]]
    extra[!isb] <- est[["theta"]][rp$idx[!isb]]
    vhat <- c(vhat, extra)
  }
  list(names = nm, cnames = paste0("centered.", nm), M = M, Mi = Mi, D = D,
       Vc = Vc, vhat = unname(vhat), kappa = kap)
}

#' The value of every coordinate of interop_centered() at the estimates.
#'
#' @noRd
interop_center_a0 <- 2048

#' The largest cancellation of the in-sample loads in the coordinates of
#' interop_centered() that they are kept for: there marginaleffects'
#' relative error in its Jacobian, about 1e-8, stays below 1e-5 of a
#' standard error.
#'
#' @noRd
interop_center_kappa_max <- 1e3

#' The entry of interop_centered() whose coordinates are named `cn`, as
#' marginaleffects hands them to set_coef(), or NULL.
#'
#' @noRd
interop_centered_named <- function(model, cn) {
  if (is.null(cn) || !is.environment(model$cache)) return(NULL)
  for (h in model$cache$interop_centered) {
    if (!is.null(h$ic) && identical(h$ic$cnames, cn)) return(h$ic)
  }
  NULL
}

#' @exportS3Method marginaleffects::get_coef
get_coef.frmtmb_fit <- function(model, ...) {
  # Exempt: marginaleffects reaches this through its numderiv machinery
  # with `variables`, `numderiv` and `internal_call` in the dots, and
  # NEITHER static call-site count saw it, because the call is assembled
  # rather than written out. Guarding it broke avg_slopes(), slopes(),
  # avg_comparisons() and hypotheses(). A count of zero written call
  # sites is not evidence here.
  v <- interop_coef_vector(model)
  dots <- list(...)
  # hypotheses() on the model's own coefficients reads them alone, as
  # hypotheses() on a brmsfit reads its population-level draws; the
  # positions "b1", "b2" are the same either way
  if (interop_in_hypotheses()) return(v)
  rp <- interop_re_part(model, dots)
  if (!is.null(rp)) {
    est <- model$estimates
    extra <- numeric(length(rp$idx))
    isb <- rp$comp == "b"
    extra[isb] <- est[["b"]][rp$idx[isb]]
    extra[!isb] <- est[["theta"]][rp$idx[!isb]]
    v <- c(v, stats::setNames(extra, rp$names))
  }
  # on a fit with a centered block, coordinates without the cancellation
  # of the column's units (interop_centered())
  ic <- interop_centered(model, dots)
  if (!is.null(ic) && identical(ic$names, names(v))) {
    return(stats::setNames(rep(interop_center_a0, length(v)), ic$cnames))
  }
  v
}

#' @exportS3Method marginaleffects::set_coef
set_coef.frmtmb_fit <- function(model, coefs, ...) {
  # Exempt: marginaleffects reaches this through its numderiv machinery
  # with `variables`, `numderiv` and `internal_call` in the dots, and
  # NEITHER static call-site count saw it, because the call is assembled
  # rather than written out. Guarding it broke avg_slopes(), slopes(),
  # avg_comparisons() and hypotheses(). A count of zero written call
  # sites is not evidence here.
  # coordinates of interop_centered(), back to the user's
  ic <- interop_centered_named(model, names(coefs))
  if (!is.null(ic)) {
    u <- as.numeric(coefs) - interop_center_a0
    coefs <- stats::setNames(ic$vhat + drop(ic$M %*% (ic$D * u)), ic$names)
  }
  tpl <- model$frame[["par_template"]]
  nb <- length(tpl[["beta"]])
  model$estimates[["beta"]][] <- coefs[seq_len(nb)]
  off <- nb
  if (!is.null(tpl[["betad"]])) {
    keep <- setdiff(seq_along(tpl[["betad"]]), model$frame[["betad_fixed_idx"]])
    model$estimates[["betad"]][keep] <- coefs[nb + seq_along(keep)]
    off <- off + length(keep)
  }
  # the ordinal extras and the mo() simplexes, in interop_coef_vector()
  # order; without these a perturbation of a threshold or of a simplex
  # never reached the prediction
  gaps <- interop_mo_gaps(model)
  for (cp in interop_extra_comps(model)) {
    g <- gaps[[cp]]
    if (!is.null(g)) {
      # the cumulative weights the predictions read (mo_col_values()),
      # NaN at an empty category, which the vector does not carry
      k <- length(g$obs)
      S <- cumsum(mo_simplex(model$estimates[[cp]], g$mi[["chart"]]))
      S[g$gap] <- NaN
      S[g$obs] <- coefs[off + seq_len(k)]
      ov <- model[["mo_cum_override"]] %||% list()
      ov[[cp]] <- S
      model[["mo_cum_override"]] <- ov
      off <- off + k
      next
    }
    k <- length(model$estimates[[cp]])
    model$estimates[[cp]][] <- coefs[off + seq_len(k)]
    off <- off + k
  }
  # the group-level effects and the theta their coefficients read
  # (interop_re_part()), by name where they have names: get_coef() leaves
  # them out under re_formula = NA, and hypotheses() leaves them all out
  if (length(coefs) > off) {
    rest <- coefs[-seq_len(off)]
    rp <- interop_re_part(model)
    k <- if (!is.null(names(rest)) && !is.null(rp)) {
      match(names(rest), rp$names)
    }
    if (is.null(k) || anyNA(k)) {
      rp <- interop_re_part(model, list(...))
      k <- seq_along(rest)
    }
    if (is.null(rp) || length(rest) > length(rp$idx)) {
      frm_stop("set_coef(): ", length(coefs), " values for a fit whose ",
               "get_coef() has ", off, " coefficients and ",
               length(rp$idx), " group-level parameters", call. = FALSE)
    }
    isb <- rp$comp[k] == "b"
    model$estimates[["b"]][rp$idx[k][isb]] <- unname(rest[isb])
    model$estimates[["theta"]][rp$idx[k][!isb]] <- unname(rest[!isb])
  }
  model
}

#' What the standard error from `marginaleffects` does not hold, said once per
#' call.
#'
#' It forms `J V J'` over `get_coef()`. Since the group-level effects joined
#' that vector (`interop_re_part()`), what is left is a variance in no
#' parameter: the draw of a new row's `me()` value or latent residual, which
#' `get_vcov()` cannot tell by row, as every row reads as new. It cannot be a
#' refusal: a slope, a contrast or a test of a coefficient is right on a `me()`
#' term with an identity link (z -0.491, se 0.0485).
#' And the group-level effects of a
#' fit whose objective integrates them out, which has no covariance for them,
#' or whose joint covariance could not be formed (`held`, from
#' `interop_vcov_re()`).
#'
#' @noRd
interop_warn_se_part <- function(model, dots, held = NULL) {
  cs <- vapply(model$frame[["re_blocks"]] %||% list(),
               function(bk) bk[["covstruct"]], "")
  field <- cs %in% c("smooth", "gp", "hsgp")
  grp <- !field & cs != "latres"
  reads_re <- any(field) || (any(grp) && re_form_keeps(dots[["re_formula"]]))
  omits <- c(
    if (!is.null(model$frame[["me"]])) {
      "the draw of a new row's me() value"
    },
    if (any(cs == "latres")) {
      paste0("the draw of a new row's latent residual, and under cov = TRUE ",
             "the fitted latent values it continues from")
    },
    if (reads_re && !interop_has_b(model)) {
      paste0("the group-level effects and smooth coefficients, which an ",
             "objective with quadrature = TRUE or importance = integrates ",
             "out, so it has no covariance for them")
    } else if (reads_re && identical(held, "re")) {
      paste0("the group-level effects and smooth coefficients, whose ",
             "joint covariance could not be formed")
    })
  if (!length(omits)) return(invisible(NULL))
  frm_warning("marginaleffects forms its standard errors from the parameters ",
              "get_coef() holds. It holds fixed ",
              paste(omits, collapse = ", and "),
              ". The standard error of a level from predictions(), or of an ",
              "average of levels, can be too wide or too narrow, and on a ",
              "log or logit link a slope or contrast can be off too. A test ",
              "of a coefficient is not affected. frm_linpred(newdata = , ",
              "se.fit = TRUE) and fitted(newdata = ) give a level's standard ",
              "error. vcov = FALSE gives the estimates alone, with no ",
              "standard error", call. = FALSE,
              class = "frmtmb_interop_se_part")
  invisible(NULL)
}

#' @exportS3Method marginaleffects::get_vcov
get_vcov.frmtmb_fit <- function(model, vcov = NULL, ...) {
  # marginaleffects passes its `vcov =` argument here. Through 0.76.0
  # this method ignored it, so a user's matrix, "HC3" or a cluster
  # formula gave the model-based standard errors without a message
  # (doubling the matrix left them unchanged where lm() gives sqrt(2)).
  if (isFALSE(vcov)) return(NULL)
  dots <- list(...)
  # the coordinates get_coef() gave on a fit with a centered block
  ic <- interop_centered(model, dots)
  if (!is.null(vcov) && !isTRUE(vcov)) {
    # a matrix over get_vcov()'s own rows is in its coordinates already
    cn <- if (is.matrix(vcov)) colnames(vcov)
    if (!is.null(ic) && !is.null(cn) && setequal(cn, ic$cnames) &&
          !anyDuplicated(cn)) {
      i <- match(ic$cnames, colnames(vcov))
      V <- vcov[i, i, drop = FALSE]
      dimnames(V) <- list(ic$cnames, ic$cnames)
      interop_rows_arm(model)
      return(V)
    }
    V <- interop_user_vcov(model, vcov, dots)
    k <- if (!is.null(ic)) match(rownames(V), ic$names)
    # rows of the map that reach outside those the matrix covers (a
    # matrix over the coefficients alone leaves out the effects)
    if (length(k) && !anyNA(k) && length(k) < length(ic$names) &&
          any(ic$Mi[k, -k] != 0)) {
      k <- NA
    }
    if (length(k) && !anyNA(k)) {
      # carried in: a variance keeps its digits up to the cancellation of
      # the map, 1e-16 (c / s)^2 for a column at c with sd s
      Mk <- ic$Mi[k, k, drop = FALSE]
      V <- (Mk %*% as.matrix(V) %*% t(Mk)) / outer(ic$D[k], ic$D[k])
      V <- (V + t(V)) / 2
      dimnames(V) <- list(ic$cnames[k], ic$cnames[k])
    } else if (!is.null(ic) || centered_mfx_refused(model)) {
      # in the user's coordinates the product of a whole covariance with
      # marginaleffects' numerical Jacobian loses its digits past
      # centered_cancellation_max: vcov = ~ g SEs were up to 2.1 times off
      # with no warning
      interop_nan_warning(model, "get_vcov()", "marginaleffects_user",
                          "marginaleffects forms")
      V[] <- NaN
    }
    # a user's covariance holds no new level's variance either
    if (!interop_in_hypotheses()) interop_rows_arm(model)
    return(V)
  }
  if (!is.null(ic)) {
    # the correlation matrix of the centered coordinates, from the
    # centered precision itself (interop_centered())
    V <- ic$Vc / outer(ic$D, ic$D)
    V <- (V + t(V)) / 2
    dimnames(V) <- list(ic$cnames, ic$cnames)
    interop_warn_se_part(model, dots, NULL)
    interop_rows_arm(model)
    return(V)
  }
  # NOT vcov(model): that is brms's population-level block since item
  # 2.6f, and it has neither the rows nor the names of get_coef(), which
  # is the vector marginaleffects perturbs. A covariance one row short
  # of the coefficient vector is the wrong matrix, not a differently
  # named one; the standard errors of avg_slopes() moved measurably
  # when the two disagreed.
  # A mo() simplex with an empty category is in the coordinates the data
  # determine (interop_mo_gaps()), so this matrix is finite there and a
  # prediction at the empty category gets NaN from set_coef().
  # The group-level effects follow the coefficients (interop_vcov_re()),
  # except in a test of the coefficients themselves, which reads none of
  # what the warning names
  if (interop_in_hypotheses()) {
    V <- interop_vcov(model)
  } else {
    V <- interop_vcov_re(model, interop_vcov(model), dots)
    interop_warn_se_part(model, dots, attr(V, "held"))
    attr(V, "held") <- NULL
    interop_rows_arm(model)
  }
  # marginaleffects forms J V J' from this matrix itself, with J taken
  # by finite differences, and it cannot be handed a factor instead. On
  # every fit whose covariance is held as a factor (se_reparam_cov()),
  # not only where the product itself loses its digits: the true
  # cancellation |J| |V| |J|' / J V J' was 3e10 to 1.7e11 on a binomial
  # with mixed scales (kappa 4e11), and it multiplied the error of the
  # numerical J, so predictions() SEs were 4.8 to 15.1 times the exact
  # ones with no warning
  if (cov_held_as_factor(model, cancel = !interop_in_hypotheses())) {
    interop_nan_warning(model, "get_vcov()", "marginaleffects",
                        "marginaleffects forms")
    V[] <- NaN
  }
  V
}

#' The warning of `get_predict()` when a prediction marginaleffects
#' differentiates reads a `mo()` category that no row is in, once per
#' fit: its standard error is `NaN`, as `fitted()` gives it.
#'
#' @noRd
mo_gap_nan_warning <- function(fit, n_nan, n) {
  cache <- fit$cache
  if (is.environment(cache) && isTRUE(cache[["warned_nan_mo_gap"]])) {
    return(invisible())
  }
  if (is.environment(cache)) assign("warned_nan_mo_gap", TRUE, envir = cache)
  frm_warning(
    n_nan, " of ", n, " predictions read a mo() category that no row is ",
    "in. The data do not determine a prediction there, so ",
    "marginaleffects gives it a standard error of NaN, as fitted() does; ",
    "the other standard errors are kept", call. = FALSE,
    class = "frmtmb_cov_products")
  invisible()
}

#' The covariance a user hands marginaleffects as `vcov =`, in the
#' coordinates of `get_coef()`, with marginaleffects' meaning for each
#' spelling where frmtmb has one.
#'
#' - A matrix over `get_coef()`, aligned by its names as marginaleffects
#'   aligns one for any model (an unnamed one is taken in order, with
#'   marginaleffects' warning).
#' - A matrix over the whole outer parameter vector, as
#'   `vcov(fit, full = TRUE)` or `vcov_cluster(full = TRUE)` returns it,
#'   cut down to `get_coef()`'s rows (`interop_vcov(Vfull =)`). Under
#'   REML that vector has no fixed effects, so it is refused there.
#' - A function of the fit that returns one of these.
#' - `"HC0"`: the sandwich with each row its own cluster
#'   (`vcov_cluster(type = "CR0")`), White's HC0. `"HC1"` and `"stata"`,
#'   which marginaleffects maps to HC1 for `lm()`: HC0 times
#'   `n / (n - k)`, with `k` the population-level coefficients and the
#'   determined steps of each `mo()` simplex (`interop_hc1_k()`).
#' - A one-sided formula `~ g`: the cluster sandwich over `g`, with
#'   `sandwich::vcovCL()`'s default adjustment `G / (G - 1)` for a glm
#'   (`vcov_cluster(type = "CR1")`).
#'
#' The sandwiches are formed on the directions the data determine
#' (`cluster_sandwich_full()`), so a fit with an empty `mo()` category,
#' a one-value `mo()` term or a variance at its boundary keeps finite
#' standard errors wherever the default covariance does. A result with
#' `NaN` in a row of `get_coef()` warns, naming the rows.
#'
#' Every other string is refused with its reason (`interop_vcov_refusal()`).
#'
#' The group-level effects join each of these as they join the default
#' (`interop_vcov_re()`): a covariance over the outer vector, a sandwich
#' among them, is carried into the effects; a matrix over `get_vcov()`'s
#' rows is read as given. A matrix over the coefficients alone has nothing
#' to carry, so marginaleffects holds the effects at their modes, and a
#' warning says so (`interop_user_re()`).
#'
#' @noRd
interop_user_vcov <- function(model, vcov, dots = list()) {
  nm <- interop_coef_names(model)
  if (is.function(vcov)) {
    out <- tryCatch(vcov(model), error = function(e) {
      frm_stop("The function given as vcov = stopped: ",
               conditionMessage(e), call. = FALSE)
    })
    if (!is.matrix(out)) {
      frm_stop("The function given as vcov = must return a matrix",
               call. = FALSE)
    }
    vcov <- out
  }
  sandwich_of <- function(cl, type, mult = 1) {
    cs <- cluster_sandwich_full(model, resolve_cluster(model, cl), type)
    interop_user_re(model, interop_vcov_checked(model, Vfull = mult * cs$V,
                                                Vfull_p = mult * cs$Vp),
                    dots, Vf = mult * cs$Vp)
  }
  if (inherits(vcov, "formula")) return(sandwich_of(vcov, "CR1"))
  if (is.character(vcov) && length(vcov) == 1L) {
    v <- toupper(vcov)
    n <- model$frame[["n_obs"]]
    if (identical(v, "HC0")) return(sandwich_of(seq_len(n), "CR0"))
    if (v %in% c("HC1", "STATA")) {
      k <- interop_hc1_k(model)
      return(sandwich_of(seq_len(n), "CR0", n / (n - k)))
    }
    interop_vcov_refusal(vcov)
  }
  if (!is.matrix(vcov) || !is.numeric(vcov) || nrow(vcov) != ncol(vcov)) {
    frm_stop("vcov = must be TRUE, FALSE, a square numeric matrix, a ",
             "function returning one, \"HC0\", \"HC1\" or a one-sided ",
             "formula", call. = FALSE)
  }
  cn <- colnames(vcov)
  on <- outer_par_labels(model)
  # the whole outer vector by its names, or unnamed when its size is not
  # also get_coef()'s (an unnamed matrix of that size is read in
  # get_coef()'s order below, as marginaleffects reads one)
  full <- nrow(vcov) == length(on) &&
    (identical(cn, on) || (is.null(cn) && length(on) != length(nm)))
  if (full) {
    if (model$REML || isTRUE(model$control$profile)) {
      frm_stop("vcov = a matrix over the outer parameter vector: this fit ",
               "is ", if (model$REML) "REML" else "profiled", ", which ",
               "integrates the fixed effects out, so that vector has no ",
               "rows for them. Give a matrix over get_coef() (",
               paste(nm, collapse = ", "), "), such as a multiple of ",
               "get_vcov(fit)", call. = FALSE)
    }
    return(interop_user_re(model, interop_vcov_checked(model, Vfull = vcov),
                           dots, Vf = vcov))
  }
  # a matrix over get_vcov()'s rows, the group-level ones among them
  re_nm <- interop_re_part(model)$names
  all_nm <- c(nm, re_nm)
  if (length(re_nm) && nrow(vcov) == length(all_nm) && !is.null(cn) &&
        setequal(cn, all_nm) && !anyDuplicated(cn) &&
        (is.null(rownames(vcov)) || identical(rownames(vcov), cn))) {
    i <- match(all_nm, cn)
    V <- vcov[i, i, drop = FALSE]
    dimnames(V) <- list(all_nm, all_nm)
    return(V)
  }
  if (nrow(vcov) != length(nm)) {
    frm_stop("vcov = has ", nrow(vcov), " rows, but get_coef() has ",
             length(nm), " coefficients (", paste(nm, collapse = ", "),
             ") and the outer parameter vector ", length(on), ". Give a ",
             "matrix over one of these, such as a multiple of ",
             "get_vcov(fit) or vcov(fit, full = TRUE)", call. = FALSE)
  }
  if (is.null(cn)) {
    frm_warning("The supplied `vcov` matrix has no column names, so it is ",
                "assumed to be in the same order as the model ",
                "coefficients", call. = FALSE)
    dimnames(vcov) <- list(nm, nm)
    return(interop_user_re(model, vcov, dots))
  }
  rn <- rownames(vcov)
  if (!setequal(cn, nm) || anyDuplicated(cn) ||
        (!is.null(rn) && !identical(rn, cn))) {
    frm_stop("The names of vcov = (", paste(cn, collapse = ", "), ") are ",
             "not those of get_coef() (", paste(nm, collapse = ", "), ")",
             call. = FALSE)
  }
  i <- match(nm, cn)
  V <- vcov[i, i, drop = FALSE]
  dimnames(V) <- list(nm, nm)
  interop_user_re(model, V, dots)
}

#' A user's covariance over `get_coef()`'s coefficients, `V`, with the
#' group-level effects added where they can be: carried from `Vf`, the
#' user's covariance over the outer vector, into the effects
#' (`interop_vcov_re()`). Without `Vf` there is nothing to carry them
#' from, and a warning of class `frmtmb_interop_se_part` says that
#' marginaleffects holds them at their estimates, as it did for every
#' `vcov` through 0.79.1.
#'
#' @noRd
interop_user_re <- function(model, V, dots, Vf = NULL) {
  if (interop_in_hypotheses() || is.null(interop_re_part(model, dots))) {
    return(V)
  }
  out <- if (is.null(Vf)) structure(V, held = "re") else {
    interop_vcov_re(model, V, dots, Vf = Vf)
  }
  if (!is.null(attr(out, "held"))) {
    attr(out, "held") <- NULL
    why <- if (is.null(Vf)) {
      "the covariance given covers the coefficients of get_coef() alone"
    } else {
      paste0("the covariance given could not be carried into the ",
             "group-level effects: the fit has no joint precision, or more ",
             "inner rows than options(frmtmb.latres_dense_rows = ) allows ",
             "a dense block")
    }
    frm_warning("vcov =: ", why, ", so marginaleffects holds the group-level ",
                "effects and smooth coefficients at their estimates, and the ",
                "standard error of a level or an average can be too wide or ",
                "too narrow. A covariance over the outer parameters ",
                "(vcov(fit, full = TRUE), vcov_cluster(full = TRUE)), a ",
                "cluster sandwich ~ g or a matrix over the rows of ",
                "get_vcov(fit) carries them", call. = FALSE,
                class = "frmtmb_interop_se_part")
  }
  out
}

#' `interop_vcov(Vfull =)`, warning when the result has `NaN` in a row of
#' `get_coef()`: marginaleffects forms `J V J'` from the whole matrix, so
#' one such row makes every standard error `NaN`. A user's
#' `vcov(fit, full = TRUE)` holds `NaN` in the rows of the parameters the
#' fit lost, which `get_vcov(fit)` and the sandwich spellings do not.
#'
#' @noRd
interop_vcov_checked <- function(model, Vfull, Vfull_p = NULL) {
  V <- interop_vcov(model, Vfull = Vfull, Vfull_p = Vfull_p)
  bad <- rownames(V)[!is.finite(diag(V))]
  if (length(bad)) {
    frm_warning("vcov =: the covariance has no finite value for ",
                paste(bad, collapse = ", "), ", which the fit does not ",
                "determine, so every standard error marginaleffects forms ",
                "from it is NaN. vcov = \"HC0\", \"HC1\", ~ g and the ",
                "default (TRUE) are formed on the directions the data ",
                "determine", call. = FALSE)
  }
  V
}

#' The `k` of HC1's `n / (n - k)`: the population-level coefficients
#' (`beta`), as `sandwich` counts the columns of a linear model's
#' design. A `mo()` term of those predictors adds the steps of its
#' simplex that the data determine, so `y ~ mo(x)` on four categories
#' counts as `lm(y ~ factor(x))` does; a one-value term counts nothing,
#' as `lm()` does not count a column it aliases.
#'
#' @noRd
interop_hc1_k <- function(model) {
  nb <- length(model$frame[["par_template"]][["beta"]])
  k <- nb - sum(interop_mo_const(model) <= nb)
  gaps <- se_mo_gaps(model)
  gz <- vapply(gaps, function(g) g$mi[["zeta"]], "")
  for (lp in model$frame[["linpreds"]] %||% list()) {
    if (!identical(lp[["par"]], "beta")) next
    for (mi in lp[["mo"]] %||% list()) {
      if (mi[["D"]] < 2L) next
      ng <- sum(lengths(lapply(gaps[gz == mi[["zeta"]]], `[[`, "gap")))
      k <- k + (mi[["D"]] - 1L) - ng
    }
  }
  k
}

#' The refusal of a `vcov =` string that frmtmb has no meaning for, with
#' the reason for each.
#'
#' @noRd
interop_vcov_refusal <- function(vcov) {
  v <- toupper(vcov)
  why <- if (v %in% c("HC2", "HC3", "HC4", "HC4M", "HC5", "ROBUST")) {
    paste0("It weights each row by its leverage, the diagonal of a hat ",
           "matrix, which frmtmb does not compute",
           if (identical(v, "ROBUST")) {
             " (marginaleffects maps \"robust\" to \"HC3\" for lm())"
           })
  } else if (v %in% c("HAC", "NEWEYWEST", "KERNHAC")) {
    paste0("It weights the products of row scores by their distance in ",
           "ONE time order over all the rows, and frmtmb keeps no such ",
           "order: the time variable of ar(), ma() or arma() orders the ",
           "rows within each group only. With such a term, a cluster ",
           "formula over its grouping variable, vcov = ~ g, gives the ",
           "sandwich that is robust to dependence within each series")
  } else if (v %in% c("SATTERTHWAITE", "KENWARD-ROGER")) {
    paste0("It is a denominator degrees of freedom for a linear mixed ",
           "model fitted by REML, which frmtmb does not compute")
  } else if (identical(v, "OPG")) {
    paste0("It inverts the outer product of the scores alone, which ",
           "frmtmb does not offer; vcov = \"HC0\" is the sandwich with the ",
           "observed information")
  } else {
    "marginaleffects has no such spelling for a frmtmb fit"
  }
  frm_stop("vcov = \"", vcov, "\" is not defined for a frmtmb fit. ", why,
           ". marginaleffects takes TRUE, FALSE, a matrix or a function ",
           "returning one, \"HC0\", \"HC1\" (or \"stata\"), and a cluster ",
           "formula such as ~ g", call. = FALSE)
}

#' Is the covariance of `fit` held as a factor that a product of the
#' whole matrix cannot carry (se_reparam_cov(), or sdr_unwhiten() for an
#' integrated beta)? A factor taken on a centered tape (a random slope's
#' column far from zero, attribute `centered`) is refused only where its
#' whole matrix measurably loses digits on the fit's own rows
#' (root_lossy()), or where marginaleffects' numerical Jacobian cannot
#' carry the product to four digits (centered_mfx_refused()). Refused on
#' its presence alone, marginaleffects' predictions() were NaN on every
#' row of an age slope of ratio 4.
#' get_vcov() asks only where it keeps the user's coordinates
#' (interop_centered()). Without `cancel` (a test of the coefficients
#' themselves, which loads one coefficient or the combination the user
#' wrote, not the in-sample rows) a centered factor is not refused: a
#' test of the slope was NaN at a year's sd of 0.1, and within 1e-8 of
#' the twin's without the refusal.
#'
#' @noRd
cov_held_as_factor <- function(fit, cancel = TRUE) {
  sdr <- tryCatch(sdr_joint_of(fit), error = keep_missing(NULL))
  roots <- list(sdr$cov_fixed_root, sdr$joint_root)
  # a test of the coefficients reads their block alone
  if (!cancel) {
    roots <- if (fit$REML || isTRUE(fit$control$profile)) roots[2L] else
      roots[1L]
  }
  roots <- Filter(Negate(is.null), roots)
  if (!length(roots)) return(FALSE)
  any(vapply(roots, function(r) {
    if (!isTRUE(attr(r, "centered"))) return(TRUE)
    # a centered factor's whole matrix carries each entry to its digits,
    # and a test reads the entries its combination names
    cancel && (root_lossy(fit, r) || centered_mfx_refused(fit))
  }, NA))
}

#' The warning of an interop method that hands another package a
#' covariance of NaN: `who` forms its standard errors from the whole
#' matrix, which on this fit it cannot do in double precision, and the
#' routes named are right. At every call of marginaleffects' get_vcov(),
#' whose every NaN result is a call's NaN standard errors (said once per
#' fit, a second predictions() was NaN in silence); once per fit for
#' the other keys.
#'
#' @noRd
interop_nan_warning <- function(fit, what, key, who) {
  cache <- fit$cache
  flag <- paste0("warned_nan_", key)
  if (!startsWith(key, "marginaleffects")) {
    if (is.environment(cache) && isTRUE(cache[[flag]])) return(invisible())
    if (is.environment(cache)) assign(flag, TRUE, envir = cache)
  }
  frm_warning(
    what, ": ", who, " standard errors from the whole covariance this ",
    "returns. This fit holds that covariance as a factor (its fixed ",
    "design is ill-conditioned, or a random slope's column is far ",
    "from zero), and a product of the whole matrix loses its ",
    "digits. So the covariance returned is NaN, and so are those ",
    "standard errors. ", cov_routes_right(), call. = FALSE,
    class = "frmtmb_cov_products")
  invisible()
}

#' The sentence that names the routes that form products of the
#' covariance from its factor and are right on such a fit.
#'
#' @noRd
cov_routes_right <- function() {
  paste0("These routes use the factor and are right: fitted(), ",
         "predict(), frm_linpred(), conditional_effects(), hypothesis() ",
         "(also with vcov = vcov_cluster(full = TRUE)), emmeans, VarCorr(), ",
         "frm_lp_basis() through its V_root, cooks.distance(), and the ",
         "Wald rules of anova() on frm_multiple() fits")
}

#' `predict_on()` run on the rows asked for and on marginaleffects'
#' padding rows apart, the two put back in the rows' order: a vector, or
#' a matrix with one row per row.
#'
#' @noRd
me_pad_apart <- function(predict_on, newdata, asked) {
  pa <- predict_on(newdata[asked, , drop = FALSE])
  pp <- predict_on(newdata[!asked, , drop = FALSE])
  if (is.matrix(pa)) {
    out <- matrix(NA_real_, nrow(newdata), ncol(pa),
                  dimnames = list(NULL, colnames(pa)))
    out[asked, ] <- pa
    out[!asked, ] <- pp
    return(out)
  }
  out <- numeric(nrow(newdata))
  out[asked] <- pa
  out[!asked] <- pp
  out
}

#' @exportS3Method marginaleffects::get_predict
get_predict.frmtmb_fit <- function(model, newdata, type = "response",
                                   ...) {
  type <- if (identical(type, "link")) "link" else "response"
  # brms's arguments, which marginaleffects passes on in the dots:
  # `re_formula` (NULL keeps every group-level effect, NA or ~ 0 none),
  # `allow_new_levels`, `dpar` (also for brms's `nlpar`) and `resp`.
  # Through 0.76.0 every one was dropped here, so
  # predictions(re_formula = NA) returned the conditional predictions.
  dots <- list(...)
  me_refuse_dots(names(dots))
  # a univariate fit does not read it, whichever reader is next
  dots["resp"] <- list(resp_read(model, dots[["resp"]]))
  dpar <- dots[["dpar"]] %||% dots[["nlpar"]]
  latres_refuse_newdata(model, newdata)
  # the rows asked for whose mean is infinite (their marginaleffects rowid)
  na_inf <- new.env(parent = emptyenv())
  na_inf$rows <- integer(0)
  predict_on <- function(newdata) {
    p <- frm_linpred(model, newdata = newdata, type = type,
                     dpar = dpar, resp = dots[["resp"]],
                     re_formula = dots[["re_formula"]],
                     allow_new_levels = isTRUE(dots[["allow_new_levels"]]))
    # the expected response over a new row's me() value and latent
    # residual, as fitted() and brms's posterior_epred() read it
    if (type == "response") {
      read_mean <- function(r, value) {
        anl <- isTRUE(dots[["allow_new_levels"]])
        # refused below, in the words of an average, which would drop it
        mm <- withCallingHandlers(
          fitted_me_moments(model, newdata, dots[["re_formula"]], r, dpar,
                            anl, mean_only = TRUE),
          frmtmb_mean_not_finite = function(w) {
            if (!inherits(w, "frmtmb_mean_unsettled")) {
              invokeRestart("muffleWarning")
            }
          })
        if (is.null(mm)) {
          return(latres_fitted_mean(model, newdata, dots[["re_formula"]], r,
                                    dpar, anl, value))
        }
        if (any(mm$inf)) {
          rid_ <- newdata[["rowid"]]
          if (!is.numeric(rid_) || length(rid_) != length(mm$inf)) {
            rid_ <- seq_along(mm$inf)
          }
          na_inf$rows <- union(na_inf$rows, rid_[mm$inf & rid_ > 0])
        }
        attributes(mm$mean) <- attributes(value)
        mm$mean
      }
      # with no `resp` the frame holds every response, and each has its
      # own load
      rns <- names(model$spec$responses)
      if (is.null(dots[["resp"]]) && length(rns) > 1L &&
            identical(colnames(p), rns)) {
        for (r in rns) p[, r] <- read_mean(r, p[, r])
      } else {
        p <- read_mean(dots[["resp"]], p)
      }
    }
    p
  }
  # Under cov = FALSE the mean of a new row reads the rows before it in
  # its group, and marginaleffects' padding (below) copies one row's time
  # into a row per factor level, so with the factor as the term's group
  # the padded rows repeat a time of the rows asked for, and the series
  # they form would be read as one. The padding is predicted on its own.
  rid0 <- newdata[["rowid"]]
  p <- if (length(arma_cond_resp(model)) && is.numeric(rid0) &&
             any(rid0 < 0) && any(rid0 > 0)) {
    me_pad_apart(predict_on, newdata, rid0 > 0)
  } else {
    predict_on(newdata)
  }
  # marginaleffects pads new data with a row for each level of a factor
  # and marks those rows with a negative rowid, which it drops again by
  # that rowid. Numbering the rows afresh kept them: predictions() with
  # a factor column of 8 levels on 3 rows returned 11 rows.
  rid <- newdata[["rowid"]]
  if (is.null(rid) || length(rid) != NROW(p)) rid <- seq_len(NROW(p))
  interop_rows_check(model, newdata, dots, rid > 0)
  if (length(na_inf$rows)) interop_mean_na_stop(na_inf$rows, sum(rid > 0))
  if (!is.null(model[["mo_cum_override"]]) && anyNA(p)) {
    # the rows asked for, not the padding
    asked <- rid > 0
    mo_gap_nan_warning(model, sum(is.na(as.matrix(p)[asked, 1L])),
                       sum(asked))
  }
  if (is.matrix(p)) {
    # A categorical outcome predicts a DISTRIBUTION per row (an ordinal
    # family's K category probabilities, a multinomial's D cell means),
    # so one newdata row is several predictions. marginaleffects keys
    # those with a `group` column and repeats the rowid; without it the
    # flattened matrix was handed back as n * K unrelated rows numbered
    # 1..nK, which silently misaligns every downstream contrast.
    g <- colnames(p) %||% as.character(seq_len(ncol(p)))
    return(data.frame(
      rowid = rep(rid, times = ncol(p)),
      group = rep(g, each = nrow(p)),
      estimate = as.numeric(p)
    ))
  }
  data.frame(rowid = rid, estimate = as.numeric(p))
}

#' The refusal of a marginaleffects call where rows `rows` (of the `n`
#' asked for) have an infinite expected response, which `fitted()` reads
#' as NA (fitted_me_moments()). marginaleffects 1.0.0 averages with
#' `na.rm = TRUE` and keeps the rows of a comparison whose estimate is
#' not NA, so an NA cannot carry into an average: over three rows, one of
#' them a new level of a lognormal's `sigma ~ (1 | g)`,
#' `avg_predictions()` read 2.368463, the mean of the other two, where
#' the exact average is infinite. So the call is refused: a finite
#' number there would be wrong.
#'
#' @noRd
interop_mean_na_stop <- function(rows, n) {
  rows <- sort(rows)
  frm_stop("Of the ", n, " rows marginaleffects predicts, ", length(rows),
           if (length(rows) == 1L) " (row " else " (rows ",
           paste(utils::head(rows, 10L), collapse = ", "),
           if (length(rows) > 10L) ", ...", ") ",
           if (length(rows) == 1L) "has" else "have",
           " an infinite expected response: a lognormal's mean exp(mu + ",
           "sigma^2 / 2) over a normal draw on sigma (a me() value, a ",
           "latent or a new level) diverges in the draw's far tail, and ",
           "fitted() reads NA there. marginaleffects would leave such a ",
           "row out of an average, a comparison or a slope and report the ",
           "other rows as if they were all. Drop those rows, give them a ",
           "level the fit saw, or predict with re_formula = NA",
           call. = FALSE, class = "frmtmb_interop_mean_na")
}

#' The rows of `newdata` whose expected response is infinite under the
#' prediction arguments `dots` (`re_formula`, `allow_new_levels`, `dpar`,
#' `resp`), as `get_predict()` reads them; `integer(0)` where none is,
#' or where the rows cannot be read here (`get_predict()` reads them
#' again).
#'
#' @noRd
interop_inf_rows <- function(model, newdata, dots) {
  tryCatch({
    resp <- resp_read(model, dots[["resp"]])
    dpar <- dots[["dpar"]] %||% dots[["nlpar"]]
    rns <- if (is.null(resp)) names(model$spec$responses) else resp
    inf <- rep(FALSE, nrow(newdata))
    for (r in rns) {
      # get_predict() reads the rows again and says what it finds there;
      # said here too, each warning would come twice
      mm <- suppressWarnings(
        fitted_me_moments(model, newdata, dots[["re_formula"]], r, dpar,
                          isTRUE(dots[["allow_new_levels"]]),
                          mean_only = TRUE))
      if (length(mm$inf)) inf <- inf | rep_len(mm$inf, nrow(newdata))
    }
    which(inf)
  }, error = function(e) integer(0))
}

#' The `type` of the predictions(), comparisons() or slopes() call this
#' runs under, read from that call's frame, or NULL.
#'
#' @noRd
interop_call_type <- function() {
  fns <- lapply(c("predictions", "comparisons", "slopes"), function(f) {
    tryCatch(getExportedValue("marginaleffects", f),
             error = function(e) NULL)
  })
  for (i in rev(seq_len(sys.nframe()))) {
    fn <- sys.function(i)
    if (any(vapply(fns, identical, NA, fn))) {
      return(get0("type", envir = sys.frame(i), inherits = FALSE))
    }
  }
  NULL
}

#' The refusal of `interop_mean_na_stop()`, said before marginaleffects
#' predicts. `get_predict()` refuses as well, but marginaleffects runs
#' its first prediction inside `get_predict_error()`, whose
#' `myTryCatch()` catches the error and stops again with its own text
#' ("Unable to compute predicted values with this model") and the class
#' lost; from here the error reaches the caller as it is. A response-scale
#' call only: on the link scale nothing is infinite. Where `newdata` is
#' not a data frame yet (a datagrid() still to build), `get_predict()`'s
#' refusal is the one that stops.
#'
#' @exportS3Method marginaleffects::sanitize_model_specific
#' @noRd
sanitize_model_specific.frmtmb_fit <- function(model, ...) {
  dots <- list(...)
  nd <- dots[["newdata"]]
  if (is.data.frame(nd) && nrow(nd) &&
        !identical(interop_call_type(), "link")) {
    rows <- interop_inf_rows(model, nd, dots)
    if (length(rows)) interop_mean_na_stop(rows, nrow(nd))
  }
  NextMethod()
}

#' Arm the row check of `get_predict()` (`interop_rows_check()`) on a fit
#' whose prediction can read a variance in no parameter: a grouping level
#' the fit did not see, or an exact `gp()` at a position it did not see.
#' `get_vcov()` arms it, once per marginaleffects call that forms a
#' standard error, and keeps the estimates it was called at.
#'
#' The check runs at the first `get_predict()` whose parameters differ from
#' those estimates: a call of the Jacobian. A call at the estimates can be
#' marginaleffects' estimate pass, which `comparisons()` makes after
#' `get_vcov()` and inside `get_predict_error()`, whose `myTryCatch()`
#' muffles every warning; warning there, the check said nothing from
#' `avg_slopes()` or `avg_comparisons()`.
#' The Jacobian's calls are not muffled.
#'
#' @noRd
interop_rows_arm <- function(model) {
  cache <- model$cache
  if (!is.environment(cache)) return(invisible())
  cs <- vapply(model$frame[["re_blocks"]] %||% list(),
               function(bk) bk[["covstruct"]], "")
  cache[["mfx_rows_armed"]] <- any(cs != "latres")
  cache[["mfx_rows_at"]] <- model$estimates
  invisible()
}

#' The share of an unseen position's kriging variance, relative to the
#' field's own variance, below which `interop_rows_check()` does not
#' count the row. marginaleffects forms a slope from a prediction at
#' `x + eps`, an unseen position whose kriging variance is of the order
#' of `eps^2` and whose omission moves no standard error it reports.
#'
#' @noRd
interop_krig_share <- 1e-4

#' The warning of `get_predict()`, once per armed call
#' (`interop_rows_arm()`), when rows marginaleffects predicts read a
#' variance that no parameter of `get_coef()` holds: a grouping level the
#' fit did not see (`allow_new_levels = TRUE`), whose effect `fitted()`
#' gives the block's variance, or an exact `gp()` at a position the fit did
#' not see, whose field `fitted()` gives its kriging variance. The
#' standard error marginaleffects forms leaves it out. `asked` marks the
#' rows asked for, not marginaleffects' padding.
#'
#' @noRd
interop_rows_check <- function(model, newdata, dots, asked) {
  cache <- model$cache
  if (!is.environment(cache) || !isTRUE(cache[["mfx_rows_armed"]]) ||
        identical(model$estimates, cache[["mfx_rows_at"]])) {
    return(invisible())
  }
  cache[["mfx_rows_armed"]] <- FALSE
  rr <- tryCatch(re_resolve(model, dots[["re_formula"]], "marginaleffects"),
                 error = function(e) NULL)
  if (is.null(rr) || is.null(newdata)) return(invisible())
  fit <- rr$fit
  use_re <- re_form_keeps(rr$re_formula)
  anl <- isTRUE(dots[["allow_new_levels"]])
  n <- nrow(newdata)
  nl <- logical(n)
  kr <- logical(n)
  th <- fit$estimates[["theta"]]
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    ed <- tryCatch(suppressWarnings(
      lp_eta_design(fit, lp, newdata, use_re, anl)),
      error = function(e) NULL)
    if (is.null(ed) || ed[["n"]] != n) next
    ev <- lp_extra_var(fit, ed, use_re)
    for (b in ev$new_levels) nl[b$nas] <- TRUE
    for (sp in ed[["sm_parts"]]) {
      if (is.null(sp$extra_var)) next
      v0 <- sd_floored(th[sp$bk[["theta_idx"]][1L]])^2
      kr <- kr | sp$extra_var > interop_krig_share * v0
    }
  }
  nl <- nl & asked
  kr <- kr & asked
  if (!any(nl) && !any(kr)) return(invisible())
  what <- c(
    if (any(nl)) {
      paste0(sum(nl), " read a grouping level the fit did not see, whose ",
             "effect has the block's variance")
    },
    if (any(kr)) {
      paste0(sum(kr), " read an exact gp() at a position the fit did not ",
             "see, whose field has a kriging variance")
    })
  frm_warning("Of the ", sum(asked), " rows marginaleffects predicts, ",
              paste(what, collapse = ", and "), ". No parameter of ",
              "get_coef() holds that variance, so the standard error of a ",
              "level, an average, a slope or a contrast leaves it out",
              if (any(kr)) {
                paste0(", and far from the data the finite-difference ",
                       "Jacobian of an exact gp() is itself unreliable")
              },
              ". fitted(newdata = ) and frm_linpred(newdata = , ",
              "se.fit = TRUE) add it", call. = FALSE,
              class = "frmtmb_interop_se_part")
  invisible()
}

#' Refuse, by name, the prediction arguments marginaleffects passes on
#' for other model classes and frmtmb does not honor. marginaleffects
#' warns "not known to be supported" for every argument of a
#' `frmtmb_fit`, `re_formula` included, so an argument that was dropped
#' looked the same as one that works: lme4's `re.form = NA` returned the
#' conditional predictions.
#'
#' @noRd
me_refuse_dots <- function(nms) {
  why <- c(
    re.form = "lme4's spelling; frmtmb takes brms's re_formula =",
    allow.new.levels = paste0("lme4's spelling; frmtmb takes brms's ",
                              "allow_new_levels ="),
    random.only = "lme4's; frmtmb has no such prediction",
    include_random = "frmtmb has no such argument; use re_formula =",
    sample_new_levels = paste0("it chooses how a posterior draw meets an ",
                               "unseen level, and a maximum-likelihood ",
                               "prediction has no draws"),
    ndraws = "a maximum-likelihood fit has no posterior draws",
    draw_ids = "a maximum-likelihood fit has no posterior draws",
    incl_autocor = paste0("frm_linpred() has no switch for the residual ",
                          "correlation terms"),
    zitype = "glmmTMB's; use dpar = (for example dpar = \"zi\")")
  bad <- intersect(nms, names(why))
  if (!length(bad)) return(invisible(NULL))
  frm_stop("marginaleffects passed ", bad[1L], " =, which frmtmb's ",
           "prediction does not take: ", why[[bad[1L]]],
           call. = FALSE)
}

# --- emmeans ----------------------------------------------------------
# Registered in .onLoad. The user-facing account is the frmtmb-emmeans
# help topic below; the notes here are about how the pieces fit.

#' emmeans support
#'
#' frmtmb registers [emmeans::emmeans()] support for `frmtmb_fit`
#' objects. The arguments that select what is averaged are brms's:
#' `dpar`, `nlpar`, `resp`, `epred` and `re_formula`, with brms's
#' defaults. Give them to `emmeans()` or `ref_grid()` directly, and
#' emmeans passes them on.
#'
#' @section What is averaged:
#' \describe{
#'   \item{default}{The linear predictor of `mu`, on the link scale,
#'     at the population level (`re_formula = NA`).}
#'   \item{`dpar = "sigma"`}{The linear predictor of that
#'     distributional parameter, on its own link scale.}
#'   \item{`nlpar = "a"`}{The linear predictor of that nonlinear
#'     parameter. It is linear in its own coefficients, so the basis is
#'     the usual design, coefficients and covariance.}
#'   \item{`resp = "y1"`}{One response of a multivariate fit.}
#'   \item{no `resp` on a multivariate fit}{Every response, stacked as
#'     the multivariate factor `rep.meas` whose levels are the response
#'     names. This is brms's layout. Average over it, condition on it
#'     (`by = "rep.meas"`) or compare its levels with `contrast()`.}
#'   \item{`epred = TRUE`}{The expected value of the response, as
#'     [fitted()] reports it, on the response scale.}
#'   \item{`re_formula = NULL`}{Keeps the group-level effects. The
#'     grouping factors join the reference grid, so the marginal mean
#'     averages over their observed levels, as in brms.}
#' }
#'
#' @section How the uncertainty is computed:
#' brms computes each marginal mean from the posterior draws. frmtmb uses
#' the Wald covariance of the estimates instead. For a linear predictor
#' with only parametric terms, the basis is emmeans's usual one: the
#' design at the reference grid, the coefficients and their
#' covariance. Otherwise the basis has brms's shape: one column per
#' grid point, the predictions at the grid as the estimates, and the
#' covariance `J V J'`, where `V` is the joint covariance of the
#' estimates and `J` is the Jacobian of the grid predictions that
#' [frm_lp_basis()] computes. That route is used for a nonlinear
#' predictor, for `epred = TRUE`, for `re_formula` other than `NA`,
#' and for a predictor with a `s()`, `t2()`, `gp()`, `mo()` or `mi()`
#' term. For a linear predictor it is exact. For a nonlinear
#' predictor or the expected response it is the delta method.
#'
#' @section Scales and averaging:
#' emmeans averages the grid estimates with linear weights. For the
#' default route that is the average of linear predictors, as for any
#' generalized linear model. With `epred = TRUE` it is the average of
#' the predicted means, which is how brms marginalizes the expected
#' response. `type = "response"` applies the inverse link of the
#' selected predictor once, after the average. As in brms, a
#' predictor's `offset()` terms are included at the grid's values of
#' their variables, which are held at their means like other covariates
#' unless `at =` sets them; on the design route this is emmeans's own
#' `.offset.` column. An offset inside a nonlinear parameter's formula
#' is left out of the body's emmean, as brms leaves it out, and the
#' expected response (`epred = TRUE`) includes every offset once. One
#' divergence, on purpose: over the responses of a multivariate fit,
#' with no `resp =`, each response gets its own offset. brms has one
#' `.offset.` column for the whole grid, so it adds one response's
#' offset to every response.
#' With `epred = TRUE` there is no link to apply, because the estimates
#' are already on the response scale, so `type = "response"` changes
#' nothing. A
#' nonlinear `mu` is reported on its link scale, where the body's value
#' lives; `type = "response"` applies the family's inverse link to it.
#' A response transformation such as `log(y)` is detected for `mu` and
#' for `epred = TRUE` only, since it does not apply to a
#' distributional or nonlinear parameter.
#'
#' An ordinal fit is averaged on its latent scale, which is emmeans's
#' `mode = "latent"` convention for `clm`-like models. The thresholds
#' are not in the basis, so the means carry no threshold offset and
#' `type = "response"` does not transform them. Contrasts are not
#' affected by the offset.
#'
#' @section Refusals:
#' A refusal names its reason. emmeans hides an error that
#' `recover_data()` raises behind "Perhaps a 'data' or 'params'
#' argument is needed", so frmtmb returns the reason as text instead,
#' which emmeans reports as the error. Refused:
#' \itemize{
#'   \item `dpar` and `nlpar` together, and a name the model does not
#'     have (brms refuses both).
#'   \item `epred = TRUE` for an ordinal or categorical family, whose
#'     expected response is a distribution over categories. Use the
#'     latent predictor, or [frm_linpred()] with `type = "response"`.
#'   \item No `resp` on a multivariate fit whose responses have
#'     different links, since the stacked predictors would be on
#'     different scales. brms refuses this too. Name one response, or
#'     use `epred = TRUE`.
#'   \item A grid that holds an integer `mo()` variable at a value that
#'     is not a whole number, such as emmeans's default, the mean. The
#'     model has no value between two categories. brms refuses this
#'     too. Give the value with `at = list(x = 3)`, or with
#'     `cov.reduce = list(x = function(v) round(median(v)))`, which
#'     holds `x` at the value [conditional_effects()] holds it at and
#'     leaves every other covariate at its mean. A function given as
#'     `cov.reduce` without a name applies to every numeric covariate.
#' }
#'
#' An exact `gp()` term predicted at a position the fit did not see adds
#' the field's conditional covariance across the grid to the covariance
#' of the grid predictions, as brms's draws of the field carry it. Two
#' grid rows at one position load one residual, so a contrast between
#' them is the coefficient part alone.
#'
#' @section New rows of a model with me():
#' The reference grid holds a new row of a `me()` term, with its noisy variable
#' and its SD at the grid's values. brms's draws take the latent value from
#' `N(x, sdx)`. Here the estimate reads the value at `x` and `SE` adds that
#' draw's variance, so it is not coefficient uncertainty alone. A contrast here
#' answers for two new rows, each with its own measurement error, as brms's
#' draws do, so it carries both draws, even in a variable the term does not
#' read: 0.97 on a coefficient with a standard error of 0.05, as brms's HPD
#' interval of width 3.77 does. For the effect of a variable, that is not the
#' reading: use the coefficient or `frm_curve(contrast = )` for `z`, and
#' [frm_curve_deriv()] for `x`. With `epred = TRUE` the interval emmeans builds
#' is symmetric about the estimate, where brms's is not: 2.99 with `SE` 1.79
#' against an HPD interval of 0.67 to 7.98.
#'
#' @section Divergence from brms:
#' For a nonlinear `mu` without `nlpar`, the brms reference grid holds
#' only the covariates of the nonlinear body. frmtmb also puts in the
#' covariates of the nonlinear parameters' own formulas, so that
#' emmeans averages over them rather than holding them at an unstated
#' value.
#' @name frmtmb-emmeans
#' @return This page documents the emmeans methods and returns nothing.
#'   `emmeans()` on a `frmtmb_fit` returns an `emmGrid` object.
#' @seealso [frm_lp_basis()] for the Jacobian behind the delta method,
#'   and [fitted()] for the expected response.
#' @examples
#' \donttest{
#' if (requireNamespace("emmeans", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- data.frame(f = factor(rep(c("a", "b", "c"), 40)),
#'                   x = runif(120))
#'   d$y <- 1 + as.numeric(d$f) + 2 * d$x + rnorm(120, 0, 0.3)
#'   d$z <- as.numeric(d$f) + rnorm(120)
#'
#'   # a nonlinear model: one of its parameters, then the whole mean
#'   fnl <- frm(bf(y ~ a + b * x, a ~ f, b ~ 1, nl = TRUE), data = d)
#'   emmeans::emmeans(fnl, "f", nlpar = "a")
#'   emmeans::emmeans(fnl, "f")
#'   pairs(emmeans::emmeans(fnl, "f", epred = TRUE))
#'
#'   # a multivariate model: one response, then both as rep.meas
#'   fmv <- frm(mvbf(bf(y ~ f), bf(z ~ f)), data = d)
#'   emmeans::emmeans(fmv, "f", resp = "y")
#'   emmeans::emmeans(fmv, ~ f | rep.meas)
#' }
#' }
NULL

#' brms's `validate_resp()`: `resp` names responses of the fit, and
#' `NULL` means all of them. Refused in brms's words.
#'
#' @noRd
brms_validate_resp <- function(object, resp) {
  all_resp <- names(object$spec$responses)
  if (is.null(resp)) return(all_resp)
  if (!is.character(resp) || !length(resp) || anyNA(resp) ||
        !all(resp %in% all_resp)) {
    frm_stop("Invalid argument 'resp'. Valid response variables are: ",
             paste0("'", all_resp, "'", collapse = ", "), call. = FALSE)
  }
  unique(resp)
}

#' Resolve brms's emmeans arguments against a fit.
#'
#' Called twice per grid, by `recover_data()` and by `emm_basis()`, so
#' both see the same predictor. `route` is `"design"` when every
#' selected predictor is linear with parametric terms only and the
#' prediction is at the population level; there the design basis is
#' exact and is what every fit got before these arguments existed.
#' Anything else takes the `"grid"` route through `frm_lp_basis()`.
#'
#' @noRd
emm_target <- function(object, resp = NULL, dpar = NULL, nlpar = NULL,
                       re_formula = NA, epred = FALSE, warn = FALSE) {
  if (identical(dpar, "mean")) {
    # brms's deprecated spelling of epred = TRUE, honored the same way
    if (warn) {
      frm_warning("dpar = 'mean' is deprecated. Please use epred = TRUE ",
                  "instead.", call. = FALSE)
    }
    epred <- TRUE
    dpar <- NULL
  }
  check_flag(epred, "epred")
  check_re_form(re_formula)
  emm_check_name(dpar, "dpar")
  emm_check_name(nlpar, "nlpar")
  if (!is.null(dpar) && !is.null(nlpar)) {
    frm_stop("'dpar' and 'nlpar' cannot be specified at the same time.",
             call. = FALSE)
  }
  resp <- brms_validate_resp(object, resp_read(object, resp))
  # re_resolve() refuses a term that matches no group-level term of the
  # fit, rather than reading a misspelled factor as "drop them all"
  use_re <- re_form_keeps(
    re_resolve(object, re_formula, "emmeans")$re_formula)
  targets <- lapply(resp, emm_target_one, object = object, dpar = dpar,
                    nlpar = nlpar, epred = epred)
  names(targets) <- resp
  # a design basis over the shared coefficients has no column for a cs() term
  cs_K1 <- if (epred) {
    rep(0L, length(targets))
  } else {
    vapply(targets, `[[`, 1L, "cs_K1")
  }
  design <- !epred && !use_re && !any(cs_K1 > 0L) &&
    all(vapply(targets, function(t) emm_is_design(t$lp), NA))
  # emmeans has one .offset. column for the whole grid, which would add
  # one response's offset to every response; the grid route adds each
  # response its own
  if (design && length(targets) > 1L &&
        any(vapply(targets, function(t) {
          length(attr(t$lp[["terms"]], "offset")) > 0L
        }, NA))) {
    design <- FALSE
  }
  misc <- list()
  if (!epred) {
    links <- vapply(targets, `[[`, "", "link")
    if (length(unique(links)) > 1L) {
      frm_stop("emmeans without resp = stacks the responses of a ",
               "multivariate fit on one scale, and these have different ",
               "links (", paste0(resp, ": ", links, collapse = ", "),
               "). Name one response with resp =, or use epred = TRUE ",
               "for the response scale", call. = FALSE)
    }
    misc <- targets[[1L]]$misc
  }
  if (length(resp) > 1L || any(cs_K1 > 0L)) {
    # brms names the layers of the array it reshapes, and numbers them when
    # it has no names; a cs() response has K - 1 layers
    misc$ylevs <- list(rep.meas = if (length(resp) == 1L) {
      as.character(seq_len(cs_K1))
    } else {
      unlist(Map(function(r, k) {
        if (k > 0L) paste0(r, seq_len(k)) else r
      }, resp, cs_K1), use.names = FALSE)
    })
  }
  list(resp = resp, targets = targets, epred = epred,
       re_formula = re_formula, use_re = use_re,
       route = if (design) "design" else "grid", misc = misc)
}

#' @noRd
emm_check_name <- function(x, arg) {
  if (!is.null(x) && (!is.character(x) || length(x) != 1L || is.na(x))) {
    frm_stop("`", arg, "` must be a single name, not ", arg_desc(x),
             call. = FALSE)
  }
  invisible(x)
}

#' The predictor one response contributes, with brms's refusals for a
#' name the model does not have.
#'
#' @noRd
emm_target_one <- function(object, r, dpar, nlpar, epred) {
  rspec <- object$spec$responses[[r]]
  fam <- rspec$family
  where <- if (length(object$spec$responses) > 1L) {
    paste0(" for response '", r, "'")
  } else ""
  if (epred) {
    emm_check_epred_family(rspec, where)
    # the nonlinear parameters reach the mean only through a dpar's
    # body, which frm_lp_basis() differentiates as a whole
    return(list(resp = r, rspec = rspec,
                dpars = setdiff(names(rspec$dpars), rspec$nlpars)))
  }
  own_dpars <- setdiff(names(rspec$dpars), rspec$nlpars)
  nm <- if (!is.null(nlpar)) {
    if (!nlpar %in% rspec$nlpars) {
      frm_stop("Non-linear parameter '", nlpar, "' is not part of the ",
               "model", where, ". Supported parameters are: ",
               if (length(rspec$nlpars)) {
                 paste0("'", rspec$nlpars, "'", collapse = ", ")
               } else "none, since the model has no nonlinear formula",
               call. = FALSE)
    }
    nlpar
  } else if (!is.null(dpar)) {
    # a nonlinear parameter is reachable by dpar = too, the way
    # frm_linpred() and fitted() reach it
    if (!dpar %in% names(rspec$dpars)) {
      frm_stop("Distributional parameter '", dpar, "' is not part of the ",
               "model", where, ". Supported parameters are: ",
               paste0("'", own_dpars, "'", collapse = ", "), call. = FALSE)
    }
    dpar
  } else if ("mu" %in% names(rspec$dpars)) {
    "mu"
  } else {
    frm_stop("emmeans needs dpar =", where, ": family '",
             fam[["family"]], "' has no parameter named mu. Name one ",
             "of: ", paste0("'", own_dpars, "'", collapse = ", "),
             call. = FALSE)
  }
  lp <- object$frame[["linpreds"]][[linpred_key(r, nm)]]
  if (is.null(lp)) {
    frm_stop("'", nm, "'", where, " is fixed to a constant, so it has no ",
             "predictor for emmeans to average", call. = FALSE)
  }
  link <- lp[["link"]][["name"]] %||% "identity"
  # an ordinal location is latent: its inverse link maps no threshold
  # to anything, so there is no response scale to transform to. An
  # ordinal mixture's mu1, mu2, ... are each a component's location
  latent <- identical(fam[["type"]], "ordinal") &&
    (nm == "mu" || (!is.null(fam[["mix"]][["ord"]]) &&
                      nm %in% fam[["primary_dpars"]]))
  misc <- if (latent) {
    list()
  } else {
    emm_link_misc(if (nm == "mu") fam[["family"]] else "", lp[["link"]])
  }
  # no parameter named on a cs() term: every threshold's own predictor, as
  # brms's posterior_linpred() has them; dpar = "mu" is the shared part
  cs_K1 <- if (is.null(dpar) && is.null(nlpar) && length(lp[["cs"]])) {
    length(object$estimates[[lp[["cs"]][[1L]]$par]])
  } else {
    0L
  }
  list(resp = r, rspec = rspec, name = nm, lp = lp,
       link = if (latent) "latent" else link, misc = misc, cs_K1 = cs_K1)
}

#' The expected response is one number per grid row, or refused.
#'
#' @noRd
emm_check_epred_family <- function(rspec, where) {
  fam <- rspec$family
  if (isTRUE(fam[["type"]] %in% c("ordinal", "categorical"))) {
    frm_stop("emmeans(epred = TRUE) is refused", where, ": family '",
             fam[["family"]], "' predicts a distribution over the ",
             "categories, not one mean per row, and no delta method for ",
             "the category probabilities is built. Average the latent ",
             "predictor instead (leave epred unset, or name dpar =), or ",
             "use frm_linpred(type = \"response\") or ",
             "conditional_effects() for the probabilities", call. = FALSE)
  }
  if (!is.null(fam_structure(fam)[["fitted_mean"]])) {
    frm_stop("emmeans(epred = TRUE) is refused", where, ": the mean of ",
             "family '", fam[["family"]], "' conditions on the whole ",
             "observed response sequence, so a reference grid row has none",
             call. = FALSE)
  }
  if (is.null(fam[["post"]]$mean_fn) && !"mu" %in% names(rspec$dpars)) {
    frm_stop("emmeans(epred = TRUE) is refused", where, ": family '",
             fam[["family"]], "' declares no mean. Name a parameter with ",
             "dpar = instead", call. = FALSE)
  }
  invisible(NULL)
}

#' emmeans's link labels for one predictor. A link R's `make.link()`
#' knows goes by name, as brms passes it; any other is handed over as
#' the link object itself, which emmeans accepts, because a name it
#' does not know fails only later, at `type = "response"`.
#'
#' @noRd
emm_link_misc <- function(family, link) {
  nm <- link[["name"]] %||% "identity"
  misc <- emmeans::.std.link.labels(list(family = family, link = nm),
                                    list())
  if (!is.null(misc$tran) &&
      !nm %in% c("logit", "probit", "cauchit", "cloglog", "log", "sqrt",
                 "1/mu^2", "inverse")) {
    misc$tran <- list(linkfun = link[["linkfun"]],
                      linkinv = link[["linkinv"]],
                      mu.eta = link[["mu_eta"]],
                      valideta = function(eta) TRUE, name = nm)
  }
  misc
}

#' Whether the design basis is exact for a predictor: linear, and
#' every term parametric. A smooth's, a gp()'s, a mo()'s and an mi()'s
#' contribution is not in the fixed-effect terms, and a design built
#' from those terms alone left it out of the means without a word.
#'
#' @noRd
emm_is_design <- function(lp) {
  is.null(lp[["nl_body"]]) && !length(lp[["smooths"]]) &&
    !length(lp[["gps"]]) && !length(lp[["mo"]]) && !length(lp[["mi"]]) &&
    !length(lp[["me"]])
}

#' The predictors a grid-route prediction reads: every covariate of the
#' selected predictor and of the parameters its body reaches, the
#' grouping factors when `re_formula` keeps them, and for the
#' expected response the addition terms its mean reads (trials,
#' truncation bounds), which brms's grid holds too.
#'
#' @noRd
emm_grid_vars <- function(object, t, tg) {
  rspec <- t$rspec
  r <- t$resp
  lps <- if (tg$epred) {
    lapply(t$dpars, function(d) {
      object$frame[["linpreds"]][[linpred_key(r, d)]]
    })
  } else {
    list(t$lp)
  }
  v <- character(0)
  for (lp in Filter(Negate(is.null), lps)) {
    v <- c(v, ce_plot_vars(object, rspec, lp, r))
    for (lpk in emm_reach(object, rspec, lp, r)) {
      for (gi in lpk[["gps"]] %||% list()) {
        v <- c(v, unlist(lapply(c(gi$exprs, gi[["by"]][["expr"]]),
                                all.vars)))
      }
      # A smooth indexed by a grouping factor is rebuilt at EVERY
      # re_formula, so the grid has to carry its factor whatever
      # `use_re` says, and the mean is then averaged over that factor's
      # levels. `ce_plot_vars()` leaves it out on purpose (it is not a
      # curve to draw), which left emmeans() refusing the fit for want
      # of a column once re_formula = NA stopped dropping the term.
      for (si in lpk[["smooths"]] %||% list()) {
        if (!is.null(si[["group_var"]])) v <- c(v, si[["group_var"]])
      }
      # a cs() term's variable lives with the term, not in `terms`
      for (ct in lpk[["cs"]] %||% list()) {
        v <- c(v, all.vars(ct[["expr"]] %||%
                             str2lang(sub("^cs", "", ct[["label"]]))))
      }
      # a me() term reads its noisy variable, its SD and its level at every
      # grid row, as brms's grid holds them
      for (mt in lpk[["me"]] %||% list()) {
        for (k in mt$terms) {
          tm <- object$frame[["me"]]$terms[[k]]
          v <- c(v, all.vars(tm$x), all.vars(tm$sdx), tm$gr)
        }
      }
      if (tg$use_re) {
        gv <- emm_group_vars(rspec, lpk[["dpar"]])
        # a factor whose terms re_formula drops would only multiply the
        # grid by levels that change nothing
        if (inherits(tg$re_formula, "formula")) {
          gv <- intersect(gv, all.vars(tg$re_formula))
        }
        v <- c(v, gv)
      }
    }
  }
  if (tg$epred) {
    skip <- c("cens", "cens_y2", "se_sigma", "mi", "mi_sd", "weights")
    for (nm in setdiff(names(rspec$aterms), skip)) {
      v <- c(v, all.vars(rspec$aterms[[nm]]))
    }
  }
  # a body also names parameters and constants, which are not columns;
  # the base frame, because `z` of `poly(z, 2)` is not a model-frame
  # column and the grid has to hold it
  intersect(unique(v), names(ce_base_frame(object)))
}

#' A predictor and every predictor its nonlinear body reaches.
#'
#' @noRd
emm_reach <- function(object, rspec, lp, r, seen = character(0)) {
  out <- list(lp)
  if (is.null(lp[["nl_body"]])) return(out)
  reach <- c(lp[["nl_pars"]] %||% rspec$nlpars, lp[["nl_dpar_refs"]])
  for (np in setdiff(reach, seen)) {
    lpn <- object$frame[["linpreds"]][[linpred_key(r, np)]]
    if (!is.null(lpn)) {
      out <- c(out, emm_reach(object, rspec, lpn, r, c(seen, np)))
    }
  }
  out
}

#' The grouping variables of one parameter's group-level terms, read
#' the way `nonpredictor_frame_vars()` reads them.
#'
#' @noRd
emm_group_vars <- function(rspec, dpar) {
  dp <- rspec$dpars[[dpar]]
  out <- character(0)
  for (rt in dp[["re"]] %||% list()) {
    out <- c(out, if (is.null(rt$mm)) all.vars(rt$bar[[3L]]) else
                    rt$mm$gvars)
  }
  for (ft in dp[["fieldterms"]] %||% list()) {
    out <- c(out, all.vars(ft[["gr"]]))
  }
  out
}

#' The terms emmeans builds its reference grid from.
#'
#' @noRd
emm_terms <- function(object, tg) {
  if (tg$route == "design" && length(tg$targets) == 1L) {
    # the offset stays in the terms: emmeans then puts it in the grid's
    # .offset. column and adds it at the grid's value, which is how
    # brms's emmeans() includes it (its basis is offset = FALSE)
    # with the fit's frozen bases, which emmeans evaluates the grid's
    # offset and covariates through
    return(patch_predvars(
      stats::delete.response(tg$targets[[1L]]$lp[["terms"]]),
      object$frame[["predvar_map"]]))
  }
  vars <- if (tg$route == "design") {
    unlist(lapply(tg$targets, function(t) {
      all.vars(stats::delete.response(t$lp[["terms"]]))
    }))
  } else {
    unlist(lapply(tg$targets, emm_grid_vars, object = object, tg = tg))
  }
  vars <- unique(vars)
  rhs <- if (length(vars)) {
    Reduce(function(a, b) call("+", a, b), lapply(vars, as.name))
  } else 1
  f <- stats::as.formula(call("~", rhs))
  environment(f) <- tg$targets[[1L]]$rspec$formula_env %||% globalenv()
  stats::terms(f)
}

#' The call emmeans reads a response transformation from: it takes the
#' formula in the call's first argument and reads any function on its
#' left-hand side as a transformation. A transformation applies to the
#' location and to the expected response of one response, so only
#' those get a formula; brms passes a bare call("brms") everywhere
#' else, and so does this.
#'
#' The formula is `<response> ~ 1`, not the fit's own call. The fit's
#' formula carries brms's addition terms on the left, and emmeans read
#' `y | weights(w)` as a transformation named "|.weights", which
#' mislabeled the scale and made `type = "response"` a no-op with a
#' note.
#'
#' @noRd
emm_call <- function(object, tg) {
  own <- length(tg$targets) == 1L &&
    (tg$epred || identical(tg$targets[[1L]]$name, "mu"))
  if (!own) return(call("frm"))
  rspec <- tg$targets[[1L]]$rspec
  f <- stats::as.formula(call("~", rspec$resp_expr, 1),
                         env = rspec$formula_env %||% globalenv())
  as.call(list(as.name("frm"), formula = f))
}

#' @exportS3Method emmeans::recover_data
recover_data.frmtmb_fit <- function(object, ..., data = NULL, resp = NULL,
                                    dpar = NULL, nlpar = NULL,
                                    re_formula = NA, epred = FALSE) {
  # No require_fit_packages() here, though the other methods have one:
  # emmeans would discard it, as it discards every error raised here.
  # emm_basis.frmtmb_fit(), which emmeans calls outside try(), refuses a
  # fit with a missing part by the package's name.
  #
  # emmeans calls this inside try() and replaces whatever it raises with
  # "Perhaps a 'data' or 'params' argument is needed", which names
  # neither the reason nor the fix. A character value is emmeans's own
  # way for recover_data() to refuse: ref_grid() stops with that text.
  # So a refusal is returned, not raised. The class of the condition is
  # lost on that route, and no value can carry it: tryCatch() turns a
  # character condition into a simpleError.
  # With `data` given, ref_grid() calls this outside try(), so
  # there the condition is raised as it is, class and all.
  run <- function() {
    tg <- emm_target(object, resp = resp, dpar = dpar, nlpar = nlpar,
                     re_formula = re_formula, epred = epred)
    # The grid holds the variables a transform reads (`z` of
    # `poly(z, 2)`), as brms's grid and lm()'s hold them; the model
    # frame has only the transformed columns, so emmeans found no `z`.
    emmeans::recover_data(emm_call(object, tg), emm_terms(object, tg),
                          na.action = NULL,
                          data = data %||% ce_base_frame(object), ...)
  }
  if (!is.null(data)) return(run())
  tryCatch(run(), error = function(e) conditionMessage(e))
}

#' @exportS3Method emmeans::emm_basis
emm_basis.frmtmb_fit <- function(object, trms, xlev, grid, ..., resp = NULL,
                                 dpar = NULL, nlpar = NULL, re_formula = NA,
                                 epred = FALSE) {
  require_fit_packages(object)
  autocor_check_dpar(object, dpar)
  tg <- emm_target(object, resp = resp, dpar = dpar, nlpar = nlpar,
                   re_formula = re_formula, epred = epred, warn = TRUE)
  # a nonlinear body's parameters keep their offsets out, as brms's
  # grid cannot see them; the selected predictor keeps its own
  if (!tg$epred) object <- emm_drop_offsets(object, tg)
  # The design route hands emmeans X and the coefficients' covariance
  # for it to form X V X', which on an ill-conditioned design loses
  # every digit; the grid route forms G V G' here,
  # through the covariance's factor (jc_quad()); a REML or profile fit
  # holds it as the joint factor (sdr_unwhiten()), where the design route
  # was 1.6e-4 off frm_linpred()
  # a centered fit fills `joint_root` at its first joint reader, so the
  # route must not hang on the call order; but forming that joint cost
  # 2.5 to 3.6 s at 3000 groups, and a
  # centered fit's `cov_fixed_root` already decides the route, so the
  # joint is formed only where nothing else does
  sdr <- tryCatch(sdr_of(object), error = keep_missing(NULL))
  held <- !is.null(sdr$cov_fixed_root) || !is.null(sdr$joint_root)
  if (!held && !is.null(sdr$joint_pending)) {
    sdr <- tryCatch(sdr_joint_of(object), error = keep_missing(NULL))
    held <- !is.null(sdr$cov_fixed_root) || !is.null(sdr$joint_root)
  }
  b <- if (tg$route == "design" && !held) {
    emm_basis_design(object, tg, xlev, grid)
  } else {
    emm_basis_grid(object, tg, grid)
  }
  list(X = b$X, bhat = b$bhat, nbasis = matrix(NA), V = b$V,
       dffun = function(k, dfargs) Inf, dfargs = list(), misc = tg$misc)
}

#' The fit with the `offset()` terms of every linear predictor except
#' the selected ones taken out of the prediction. brms adds a selected
#' predictor's offset back through emmeans's `.offset.` column, which on
#' the grid route is the offset `frm_lp_basis()` already includes; an
#' offset inside a nonlinear parameter's formula never reaches brms's
#' reference grid, so a nonlinear body's emmean leaves it out.
#'
#' @noRd
emm_drop_offsets <- function(object, tg) {
  lps <- object$frame[["linpreds"]]
  keep <- vapply(tg$targets, function(t) linpred_key(t$resp, t$name), "")
  for (k in setdiff(names(lps), keep)) {
    tt <- lps[[k]][["terms"]]
    if (length(attr(tt, "offset"))) {
      attr(tt, "offset") <- NULL
      lps[[k]][["terms"]] <- tt
    }
  }
  object$frame[["linpreds"]] <- lps
  object
}

#' The design basis: each selected predictor's fixed-effect design at the
#' grid, block diagonal over the responses so the rows are the grid once
#' per response, response slowest, which is where emmeans puts
#' `rep.meas`.
#'
#' @noRd
emm_basis_design <- function(object, tg, xlev, grid) {
  Xs <- list()
  bh <- list()
  pos <- list()
  for (t in tg$targets) {
    lp <- t$lp
    # the fit's frozen bases: scale(z) and poly(z, 2) at a grid value
    # take the training center and coefficients, not the grid's
    trm <- patch_predvars(stats::delete.response(lp[["terms"]]),
                          object$frame[["predvar_map"]])
    xl <- xlev_for(xlev, trm)
    m <- stats::model.frame(trm, grid, na.action = stats::na.pass,
                            xlev = xl)
    X <- stats::model.matrix(trm, m, contrasts.arg = lp[["contrasts"]])
    # The fitted design is not always model.matrix()'s: an ordinal family
    # drops the intercept (the K-1 thresholds take its place), and a
    # rank-deficient fit drops aliased columns. Select the fitted columns
    # by name, or the basis is not conformable with bhat and emmeans
    # fails with "Non-conformable elements in reference grid".
    pn <- lp[["param_colnames"]][seq_len(lp[["n_param_cols"]])]
    if (!identical(colnames(X), pn)) {
      keep <- match(pn, colnames(X))
      if (anyNA(keep)) {
        frm_stop("emmeans support cannot rebuild the fitted design: ",
                 "column(s) ", paste(pn[is.na(keep)], collapse = ", "),
                 " are missing from the reference grid", call. = FALSE)
      }
      X <- X[, keep, drop = FALSE]
    }
    idx <- lp[["idx"]][seq_len(lp[["n_param_cols"]])]
    Xs[[t$resp]] <- X
    bh[[t$resp]] <- object$estimates[[lp[["par"]]]][idx]
    pos[[t$resp]] <- emm_vcov_pos(object, lp[["par"]], idx)
  }
  nr <- vapply(Xs, nrow, 1L)
  nc <- vapply(Xs, ncol, 1L)
  X <- matrix(0, sum(nr), sum(nc))
  for (k in seq_along(Xs)) {
    X[sum(nr[seq_len(k - 1L)]) + seq_len(nr[k]),
      sum(nc[seq_len(k - 1L)]) + seq_len(nc[k])] <- Xs[[k]]
  }
  colnames(X) <- unlist(lapply(Xs, colnames), use.names = FALSE)
  p <- unlist(pos, use.names = FALSE)
  # vcov_estimated(), not vcov(): these positions index the estimated
  # coefficient vector, and vcov() is brms's population-level block. A
  # coefficient fixed to a constant has no row there and no variance.
  Vall <- vcov_estimated(object)
  V <- matrix(0, length(p), length(p))
  ok <- !is.na(p)
  V[ok, ok] <- Vall[p[ok], p[ok], drop = FALSE]
  # A coefficient the Hessian lost is NaN in V, and emmeans skips the
  # zero entries of a grid row, so exactly the rows that use it get a
  # NaN standard error. Say so once, as a prediction does.
  lost <- sdr_of(object)$se_lost
  if (length(lost)) {
    gone <- !is.finite(diag(V))
    bad <- rowSums(X[, gone, drop = FALSE] != 0) > 0
    # asym_laplace()'s refusal by name is the only loss: its words
    if (all(lost == ald_se_reason)) attr(bad, "nocurv") <- bad
    se_pred_warn(bad)
  }
  list(X = X, bhat = unname(unlist(bh, use.names = FALSE)), V = V)
}

#' Rows of `vcov_estimated()` for a predictor's coefficients: beta
#' first, then the ESTIMATED betad entries in their own order. `NA`
#' marks a coefficient fixed to a constant.
#'
#' @noRd
emm_vcov_pos <- function(object, par, idx) {
  tpl <- object$frame[["par_template"]]
  if (par == "beta") return(idx)
  est <- setdiff(seq_along(tpl[["betad"]]), object$frame[["betad_fixed_idx"]])
  length(tpl[["beta"]]) + match(idx, est)
}

#' Refuse a reference grid that holds an integer `mo()` variable between
#' two categories. emmeans holds a numeric covariate at its mean, which a
#' `mo()` term does not define; brms 2.23.0 refuses it in
#' validate_newdata(). Holding it at `round(median())` instead, as
#' conditional_effects() does, would give a mean at a value that the
#' grid's own label does not name, so the refusal names the remedy.
#'
#' @noRd
emm_check_mo_grid <- function(object, nd) {
  for (lp in object$frame[["linpreds"]] %||% list()) {
    for (mi in lp[["mo"]] %||% list()) {
      if (!is.null(mi[["levels"]]) || !is.name(mi[["expr"]])) next
      v <- as.character(mi[["expr"]])
      x <- nd[[v]]
      if (!is.numeric(x)) next
      frac <- unique(x[is.finite(x) & x != round(x)])
      if (!length(frac)) next
      lo <- mo_min(mi)
      frm_stop("emmeans holds '", v, "' at ",
               paste(signif(frac, 7), collapse = ", "), ", but mo(", v,
               ") is defined at the whole numbers ", lo, " to ",
               lo + mi$D, " only (brms refuses this too). Give the ",
               "value: at = list(", v, " = ",
               round(stats::median(mi$codes + lo)), "), or cov.reduce = ",
               "list(", v, " = function(v) round(median(v)))",
               call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' The grid basis: `X` the identity over the grid (once per response),
#' `bhat` the predictions, `V = G Sigma G'` over the joint covariance.
#' Responses share coefficients only through a `|ID|` random-effect
#' block, and the joint covariance carries exactly that.
#'
#' @noRd
emm_basis_grid <- function(object, tg, grid) {
  nd <- as.data.frame(grid)
  emm_check_mo_grid(object, nd)
  parts <- lapply(tg$targets, function(t) {
    p <- if (tg$epred) {
      emm_epred_part(object, t, nd, tg$re_formula)
    } else {
      emm_lp_part(object, t$resp, if (t$cs_K1 == 0L) t$name, nd,
                  tg$re_formula)
    }
    emm_check_part(p, t$resp, length(tg$targets) > 1L)
    p
  })
  jc <- get_joint_cov(object)
  pos_all <- sort(unique(unlist(lapply(parts, `[[`, "pos"))))
  n <- vapply(parts, function(p) length(p$est), 1L)
  G <- matrix(0, sum(n), length(pos_all))
  off <- 0L
  for (p in parts) {
    rows <- off + seq_along(p$est)
    cols <- match(p$pos, pos_all)
    for (j in seq_along(cols)) {
      G[rows, cols[j]] <- G[rows, cols[j]] + p$G[, j]
    }
    off <- off + length(p$est)
  }
  V <- jc_quad(jc, G, pos_all)
  # the variance that is not coefficient uncertainty, an exact gp()'s
  # kriging residual at an unseen position, covaries across the grid
  # rows of one predictor, and the marginal means read it through V
  off <- 0L
  for (p in parts) {
    rows <- off + seq_along(p$est)
    V[rows, rows] <- V[rows, rows] + p$extra_cov
    off <- off + length(p$est)
  }
  # a grid row along a direction the Hessian lost has no variance
  lost_dir <- jc_nonest(jc, G, pos_all)
  V[lost_dir, ] <- NaN
  V[, lost_dir] <- NaN
  se_pred_warn(lost_dir)
  list(X = diag(sum(n)), bhat = unname(unlist(lapply(parts, `[[`, "est"))),
       V = (V + t(V)) / 2)
}

#' One predictor at the grid, through `frm_lp_basis()`, which tapes a
#' nonlinear body for its Jacobian.
#'
#' @noRd
emm_lp_part <- function(object, r, name, nd, re_formula) {
  b <- frm_lp_basis(object, newdata = nd, dpar = name, resp = r,
                    re_formula = re_formula, extra_cov = TRUE)
  list(est = unname(b$eta), G = as.matrix(b$A), pos = b$coef_pos,
       extra_cov = unname(as.matrix(b$extra_cov)), nonest = b$nonest)
}

#' The expected response at the grid and its Jacobian, by the chain rule
#' `predict_mean_se()` uses: the mean's gradient in each dpar's linear
#' predictor (`mean_eta_grad()`) times that predictor's Jacobian from
#' `frm_lp_basis()`. Unlike `predict_mean_se()` it keeps the whole
#' Jacobian rather than the diagonal of `G V G'`, and it reaches a
#' nonlinear dpar, whose Jacobian `frm_lp_basis()` tapes.
#'
#' @noRd
emm_epred_part <- function(object, t, nd, re_formula) {
  rspec <- t$rspec
  fam <- rspec$family
  bs <- list()
  dp <- list()
  links <- list()
  for (dnm in t$dpars) {
    lp <- object$frame[["linpreds"]][[linpred_key(t$resp, dnm)]]
    if (is.null(lp)) next
    bs[[dnm]] <- frm_lp_basis(object, newdata = nd, dpar = dnm,
                              resp = t$resp, re_formula = re_formula,
                              extra_cov = TRUE)
    links[[dnm]] <- lp[["link"]]
    dp[[dnm]] <- lp[["link"]]$linkinv(bs[[dnm]]$eta)
  }
  av <- aterms_for_newdata(rspec, nd)
  m <- response_mean(fam, dp, av)
  n <- nrow(nd)
  if (!is.numeric(m) || !is.null(dim(m)) || length(m) != n) {
    frm_stop("emmeans(epred = TRUE) is refused: the mean of family '",
             fam[["family"]], "' is not one number per grid row",
             call. = FALSE)
  }
  pos <- unique(unlist(lapply(bs, `[[`, "coef_pos")))
  G <- matrix(0, n, length(pos))
  # each dpar's extra covariance through the mean's gradient in that
  # dpar's eta; two dpars' kriging residuals are different fields
  E <- matrix(0, n, n)
  for (dnm in names(bs)) {
    g <- mean_eta_grad(fam, dp, av, dnm, links[[dnm]], bs[[dnm]]$eta)
    A <- as.matrix(bs[[dnm]]$A)
    cols <- match(bs[[dnm]]$coef_pos, pos)
    for (j in seq_along(cols)) {
      G[, cols[j]] <- G[, cols[j]] + g * A[, j]
    }
    E <- E + outer(g, g) * unname(as.matrix(bs[[dnm]]$extra_cov))
  }
  nonest <- Reduce(`|`, lapply(bs, `[[`, "nonest"), rep(FALSE, n))
  list(est = unname(as.numeric(m)), G = G, pos = pos, extra_cov = E,
       nonest = nonest)
}

#' A row the fit cannot estimate is refused rather than reported with an
#' estimate that is not one. A row carrying a kriging variance is not:
#' `frm_lp_basis(extra_cov = TRUE)` returns its covariance across the
#' grid, and `emm_basis_grid()` adds it to `V`.
#'
#' @noRd
emm_check_part <- function(p, r, several) {
  where <- if (several) paste0(" for response '", r, "'") else ""
  if (any(p$nonest) || !all(is.finite(p$est))) {
    frm_stop("emmeans cannot estimate every row of the reference grid",
             where, ": the fit is rank deficient there, or the prediction ",
             "is not finite. Restrict the grid with at = or by =",
             call. = FALSE)
  }
  invisible(NULL)
}

# --- lme4::getME ------------------------------------------------------
# Only the pieces that mean the same thing here. The vocabulary stays
# small on purpose: a name that would have to be faked (Lambdat, u, the
# lme4 sparse-Cholesky machinery) is worse than a name that errors,
# because downstream code cannot tell a wrong answer from a right one.

frmtmb_getME_vocab <- c("X", "Z", "Zt", "beta", "fixef", "b", "theta",
                        "lower", "sigma", "flist", "n_rtrms",
                        "n_rfacs")

#' Blocks that carry a real grouping factor. Smooths and Gaussian
#' processes are stored as random-effect blocks too, but their "levels"
#' are basis functions, so they have no factor to report.
#'
#' @noRd
getME_group_blocks <- function(object) {
  Filter(function(bk) {
    !bk[["covstruct"]] %in% c("smooth", "gp", "hsgp", "latres") &&
      !is.null(bk[["components"]][[1L]]$bar)
  }, object$frame[["re_blocks"]])
}

#' Labels for the random-effect coefficient vector, which is also the
#' column order of every Z: level-major within a block, one entry per
#' (level, term coefficient), the way lme4 labels Zt rows.
#'
#' @noRd
re_coef_labels <- function(frame) {
  if (!length(frame[["re_blocks"]])) return(character(0))
  unlist(lapply(frame[["re_blocks"]], function(bk) {
    lv <- bk[["levels"]] %||% as.character(seq_len(bk[["n_levels"]]))
    paste0(rep(lv,
               each = bk[["dim"]]), ".", rep(bk[["cnms"]], bk[["n_levels"]]))
  }), use.names = FALSE)
}

#' The grouping factors as they were at fit time, rebuilt from the
#' stored model frame the same way predict() rebuilds them for newdata.
#'
#' @noRd
getME_flist <- function(object) {
  out <- list()
  for (bk in getME_group_blocks(object)) {
    comp <- bk[["components"]][[1L]]
    # a multi-membership row belongs to several levels at once, so there
    # is no per-observation grouping factor to report; lme4's flist has
    # no representation for one, and returning the first member would
    # be a wrong answer rather than a missing one
    if (!is.null(comp$mm)) next
    lp <- object$frame[["linpreds"]][[comp$lp_key]]
    env <- object$spec$responses[[lp[["resp"]]]]$formula_env
    gv <- tryCatch(
      as.character(group_values(comp$bar[[3L]], object$frame[["data_frame"]],
                                env)),
      error = function(e) NULL
    )
    if (length(gv) != object$frame[["n_obs"]]) {
      frm_stop("getME(\"flist\"): cannot rebuild the grouping factor for `",
               bk[["term_label"]], "`", call. = FALSE)
    }
    nm <- bk[["group_name"]]
    if (is.null(out[[nm]])) out[[nm]] <- factor(gv, levels = bk[["levels"]])
  }
  out
}

#' Extract components of a fit, lme4 style
#'
#' A small [lme4::getME()] vocabulary, for downstream code written
#' against merMod objects. Registered on lme4's generic, so call it as
#' `lme4::getME(fit, "X")` or load lme4 first.
#'
#' Supported names:
#' \describe{
#'   \item{`"X"`}{Fixed-effect design matrix of the `mu` predictor.}
#'   \item{`"Z"`, `"Zt"`}{The sparse random-effect design of the `mu`
#'     predictor and its transpose. Columns (rows of `Zt`) span the
#'     whole random-effect coefficient vector, so a block belonging to
#'     another distributional parameter contributes zero columns here.}
#'   \item{`"beta"`, `"fixef"`}{The primary (`mu`-family) fixed-effect
#'     coefficients, named. Coefficients of auxiliary distributional
#'     parameters are a separate vector; use [fixef()] for all of them.}
#'   \item{`"b"`}{Conditional modes in coefficient space, aligned with
#'     the columns of `Z`. Reduced-rank (`rr()`) blocks are expanded
#'     through their loadings, so this is not the internal parameter
#'     vector.}
#'   \item{`"theta"`}{Covariance parameters on the internal
#'     (unconstrained) scale, as in `confint()`. These are not lme4's
#'     relative-covariance-factor entries.}
#'   \item{`"lower"`}{Lower bounds on `theta`. The internal
#'     parameterization is unbounded, so this is a vector of `-Inf`, not
#'     lme4's mixture of `0` and `-Inf`. Code that tests
#'     `theta == lower` to detect a singular fit will never fire; use
#'     [diagnose()] or [VarCorr()] instead.}
#'   \item{`"sigma"`}{Residual standard deviation
#'     ([sigma.frmtmb_fit()]).}
#'   \item{`"flist"`}{The grouping factors, one per distinct grouping
#'     variable. Smooth and Gaussian-process blocks are excluded: their
#'     levels are basis functions, not groups. There is no `"assign"`
#'     attribute.}
#'   \item{`"n_rtrms"`, `"n_rfacs"`}{Number of random-effect terms and
#'     of distinct grouping factors.}
#' }
#'
#' Multivariate fits have one design per response, so `"X"`, `"Z"` and
#' `"Zt"` need `resp`; the other names answer without it.
#'
#' @param object A `frmtmb_fit`.
#' @param name One or more names from the vocabulary above. A vector
#'   returns a named list.
#' @param resp Response name, for the design extractors on a
#'   multivariate fit.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return The requested component, or a named list when `name` names
#'   several.
#'
#' @srrstats {RE4.13} Predictor variables and their metadata are
#'   retrievable from the fitted object. `getME()` exposes the
#'   fixed-effect design `X`, the random-effect design `Z` carrying the
#'   row names of the input data, the grouping-factor structure, and the
#'   parameter vectors, using lme4's vocabulary; `model.matrix()` returns
#'   the design and `model.frame()` the stored model frame with its row
#'   names. The frame also keeps the `terms`, `xlevels`, and `contrasts`
#'   of each linear predictor, frozen at fit time and reapplied to
#'   `newdata`, plus the frozen bases of data-dependent terms such as
#'   `poly()` and `scale()`. A name outside the vocabulary errors and
#'   lists the accepted names.
#'
#' @examples
#' if (requireNamespace("lme4", quietly = TRUE)) {
#'   set.seed(1)
#'   dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#'   dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#'   fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#'   # the designs, for downstream code written against merMod objects
#'   dim(lme4::getME(fit, "X"))
#'   dim(lme4::getME(fit, "Zt"))
#'
#'   # a vector of names returns a named list
#'   str(lme4::getME(fit, c("n_rtrms", "n_rfacs", "sigma")))
#'
#'   # the conditional modes in coefficient space, aligned with Z
#'   head(lme4::getME(fit, "b"))
#'   # note: "lower" is all -Inf here, because the internal covariance
#'   # parameterization is unbounded. Use diagnose() to spot a singular
#'   # fit, not theta == lower.
#'   lme4::getME(fit, "lower")
#' }
#' @exportS3Method lme4::getME
getME.frmtmb_fit <- function(object, name, resp = NULL, ...) {
  frm_check_dots(...)
  if (missing(name) || !is.character(name) || !length(name)) {
    frm_stop("getME() needs one or more names: ",
             paste(frmtmb_getME_vocab, collapse = ", "), call. = FALSE)
  }
  bad <- setdiff(name, frmtmb_getME_vocab)
  if (length(bad)) {
    frm_stop("getME(): unknown name(s) ", paste(bad, collapse = ", "),
             ". Supported: ", paste(frmtmb_getME_vocab, collapse = ", "),
             call. = FALSE)
  }
  if (length(name) > 1L) {
    out <- lapply(name, function(nm) getME.frmtmb_fit(object, nm, resp))
    return(stats::setNames(out, name))
  }
  # find_linpred() raises the "disambiguate with resp =" error for a
  # multivariate fit, which is exactly the guard the designs need
  mu_lp <- function() find_linpred(object, resp, "mu")
  mu_Z <- function() {
    Z <- mu_lp()$Z
    if (is.null(Z)) {
      Z <- Matrix::sparseMatrix(i = integer(0), j = integer(0),
                                x = numeric(0),
                                dims = c(object$frame[["n_obs"]],
                                         object$frame[["n_c"]] %||% 0L))
    }
    dimnames(Z) <- list(rownames(object$frame[["data_frame"]]),
                        re_coef_labels(object$frame))
    Z
  }
  theta <- object$estimates[["theta"]] %||% numeric(0)
  names(theta) <- if (length(theta)) {
    paste0("theta_", seq_along(theta))
  }
  switch(
    name,
    X = mu_lp()$X,
    Z = mu_Z(),
    # forced before t(): an error while S4 dispatch evaluates the
    # argument is raised again as a plain simpleError, losing its class
    Zt = { z <- mu_Z(); Matrix::t(z) },
    beta = ,
    fixef = object$estimates[["beta"]],
    b = {
      bv <- coef_b(object) %||% numeric(0)
      stats::setNames(as.numeric(bv), re_coef_labels(object$frame))
    },
    theta = theta,
    lower = stats::setNames(rep(-Inf, length(theta)), names(theta)),
    sigma = sigma(object),
    flist = getME_flist(object),
    n_rtrms = length(getME_group_blocks(object)),
    n_rfacs = length(getME_flist(object))
  )
}

#' Set up a model formula
#'
#' Specifies a model with brms-compatible syntax. Distributional
#' parameters (dpars) can get their own formulas with the full predictor
#' grammar, or be fixed to constants:
#' `bf(y ~ x + (1 | g), sigma ~ z + (1 | g))`, `bf(y ~ x, sigma = 1)`.
#' Nonlinear formulas (`nl = TRUE`) and multivariate models (see
#' [mvbf()]) use the same grammar.
#'
#' The left-hand side accepts addition terms after `|`:
#' `y | weights(w) ~ ...` and `y | trials(n) ~ ...`. As in brms, an
#' addition term's argument is evaluated on the data rows, so it can be
#' an expression, as in `weights(w * 2)`, `trials(n + 1)` or
#' `trunc(lb = min(y) - 1)`, and a single value is used for every row.
#' Every variable an addition term reads must be a column of the data,
#' as brms requires: `trials(k)` or `weights(wt * k)` with `k` defined
#' only outside the data is refused by name. Predictions on newdata and
#' refits read the term again, and a value from outside the data may be
#' missing or different by then, most harmfully in `trials()`, where
#' the change would go unseen. Function calls such as `log()` are
#' allowed, and predictor formulas and `offset()` keep R's usual rule of
#' looking in the formula environment too. An expression that gives
#' `NA` on a row is refused, as brms refuses it.
#' `weights(w, scale = TRUE)` scales the weights to a mean of one, as
#' brms does. Weights multiply each row's log-likelihood. When every row
#' has a random effect of its own in `mu` (one level per row, or
#' `ar1(t + 0 | g)` with one row per cell) and the weights sum to more
#' than the number of rows, a family whose dispersion formula has an
#' intercept has no maximum likelihood, and [frm()] refuses the model
#' by name, unless a prior on the dispersion provably bounds it.
#' Every linear predictor accepts lme4-style random effects `(1 | g)`,
#' `(1 + x | g)`, `(x || g)`, and explicit covariance-structure wrappers
#' `us(x | g)` and `diag(x | g)`.
#'
#' Attach a family with `+`, for example `bf(y ~ x) + gaussian()`, or
#' pass one to [frm()]. A model that names no family is gaussian.
#'
#' @param formula The model formula for `mu`, or a formula `bf()`
#'   already built. Given one of those and nothing else, `bf()` returns
#'   it unchanged, as brms's `bf()` does; further arguments add to it.
#' @param ... Two-sided formulas for other dpars (the left-hand side
#'   names the dpar, e.g. `sigma ~ z`, or several sharing one
#'   right-hand side, e.g. `b1 + b2 ~ 1`), one-sided formulas named by
#'   their dpar (`sigma = ~ z`, the same formula), named scalars
#'   fixing a dpar to a constant on the response scale (e.g.
#'   `sigma = 1`), or a dpar equated to another of the same class, as
#'   `sigma1 = "sigma2"` in a mixture. See the section on equated
#'   parameters.
#' @param family Optional family; can also be attached with `+` or
#'   passed to [frm()], which uses `gaussian()` when nothing names one.
#' @param nl Nonlinear-formula flag: the main formula becomes a
#'   nonlinear expression of named parameters, each given its own
#'   `...` formula with the full predictor grammar. `NULL`, the default
#'   as in brms, means `FALSE` for a new formula and keeps the setting
#'   of a formula `bf()` already built. The body is R code on the tape,
#'   and it can call the functions of the Stan language that brms's own
#'   bodies call: `inv_logit()`, `logit()`, `inv_cloglog()`, `Phi()`,
#'   `square()`, `cbrt()`, `exp2()`, `pow()`, `inv()`, `inv_sqrt()`,
#'   `inv_square()`, `hypot()`, `log1m()`, `step()`, `log1p_exp()`,
#'   `log1m_exp()`, `log_diff_exp()`, `log_sum_exp()`, `log_inv_logit()`
#'   and `log1m_inv_logit()`, with Stan's values and derivatives. A function
#'   of the same name found from the formula's environment comes first,
#'   which includes the packages on the search path, except for
#'   `stats::step()`. `x^b` and `pow(x, b)` with `x = 0` on a row have Stan's
#'   gradient. On a family with
#'   several location parameters (`categorical()`, `multinomial()`,
#'   `dirichlet()` and the other simplex families, a `mixture()`), the
#'   one body is every location's, with one set of nonlinear parameters,
#'   as in brms. On an ordinal family the body is the latent predictor,
#'   and the thresholds stay.
#' @param center Whether the location formula's intercept is brms's
#'   class `"Intercept"`, a density on the intercept at the means of the
#'   predictors. `NULL`, the default, means `TRUE` for a new formula and
#'   keeps the setting of a formula `bf()` already built. `FALSE` makes
#'   the intercept an ordinary coefficient, class `"b"` with coef
#'   `"Intercept"`, as `0 + Intercept` in the formula does; see the
#'   section on brms's reserved `Intercept` below. It changes priors
#'   only: the likelihood and the maximum likelihood fit are the same.
#'   It applies to the location formula alone, as in brms; give a
#'   parameter formula its own with [lf()].
#' @param autocor A one-sided formula of autocorrelation terms, as in
#'   brms, e.g. `~ ar(week, subj)`. The terms are added to the location
#'   formula, so `bf(y ~ x, autocor = ~ ar(week, subj))` is
#'   `bf(y ~ x + ar(week, subj))`. With `nl = TRUE` this is the way to
#'   give a nonlinear model a term, since a body is evaluated and not
#'   read as terms. See [autocor-terms].
#' @param cmc Cell-mean coding, as in brms. `NULL`, the default, means
#'   `TRUE` for a new formula and keeps the setting of a formula `bf()`
#'   already built. With `TRUE`, R's rule applies: a formula without an
#'   intercept, `y ~ 0 + g`, gives a factor one column per level. With
#'   `FALSE`, the factor keeps its contrasts and only the intercept
#'   column goes, so `y ~ 0 + g` has the treatment columns `gb`, `gc`,
#'   and not `ga`; an ordered factor keeps its polynomial contrasts.
#'   The group-level terms of the formula follow the same rule:
#'   `(0 + g | h)` has the coefficients `gb`, `gc`, and so does each
#'   member of `(0 + g | mm(h1, h2))`. A formula with an intercept
#'   does not change. It applies to the location formula alone, as in
#'   brms; give a parameter formula its own with [lf()]. `cmc = FALSE` is
#'   refused on `ar1()`, `hetar1()`, `cs()`, `homcs()`, `toep()`,
#'   `homtoep()` and the distance structures `ou()`, `exp()`, `gau()`,
#'   `mat()`, which read one coefficient per level of their factor.
#' @return An object of class `frmtmb_formula`.
#' @section Equated parameters:
#' A named character string equates a distributional parameter to
#' another of the same class, as in brms: in
#' `bf(y ~ x, sigma1 = "sigma2") + mixture(gaussian(), gaussian())`,
#' the two components share one residual standard deviation. The model
#' has one parameter, `sigma2`, and `sigma1` takes its value. `sigma2`
#' is the name that [fixef()], `summary()` and [get_prior()] report and
#' that [set_prior()] addresses; [variables()] lists `sigma1` as well,
#' with the value of `sigma2`, as brms lists it as a transformed
#' parameter. The fit is the same as that of a hand-written model with
#' one shared parameter. A target that is reported as a coefficient on
#' its link scale, such as a transition cell of `frmtmb.latent::hmm()`,
#' has no natural value to repeat, and the equated name is then not
#' listed. [coef()] has no block for the equated parameter.
#'
#' brms's rules apply, with brms's messages. The two names must be of
#' the same class (`sigma1` and `sigma2`, not `sigma1` and `nu2`). A
#' location parameter (`mu1`) cannot be equated. The parameter on the
#' right cannot itself be fixed, equated or predicted by a formula. A
#' mixture's weights (`theta1`) cannot be equated: brms stops with an
#' internal error on this, and frmtmb refuses it. [lf()] takes the same
#' spelling, `bf(y ~ x) + lf(sigma1 = "sigma2")`.
#' @section brms's reserved `Intercept`:
#' In a formula without an intercept, `Intercept` is a reserved name, as
#' in brms: `y ~ 0 + Intercept + x` is the model `y ~ 1 + x`, with the
#' intercept as an ordinary population-level coefficient. Factors get
#' treatment contrasts, as they do beside an intercept. The likelihood
#' is the same, so a maximum likelihood fit is the same; what changes
#' is the prior. brms places a class `"Intercept"` prior at the means
#' of the predictors, and a class `"b"` prior on this coefficient at
#' zero, and so does frmtmb: `set_prior(..., class = "b")` reaches it,
#' `class = "Intercept"` does not. `bf(y ~ x, center = FALSE)` gives
#' the same model. The spelling works in every linear formula: the
#' location, a distributional parameter (`sigma ~ 0 + Intercept + z`)
#' and a nonlinear parameter (`a ~ 0 + Intercept + x`, where it changes
#' nothing, because brms never centers a nonlinear parameter).
#'
#' `Intercept` must be a term of its own; `Intercept:x` is refused.
#' An ordinal family refuses `0 + Intercept`, as brms does, because its
#' thresholds take the intercept's place. A data column named
#' `Intercept` must hold only ones in such a model, as brms requires;
#' in a formula with an intercept, `Intercept` is an ordinary variable.
#' Prediction needs no `Intercept` column in `newdata`.
#' @examples
#' # brms-style model formulas: attach a family with `+`
#' bf(y ~ x + (1 | g)) + gaussian()
#' # distributional parameters get their own formulas or constants
#' bf(y ~ x, sigma ~ x)
#' bf(y ~ x, shape = 2) + Gamma()
#' # nonlinear models declare parameter formulas and nl = TRUE
#' bf(y ~ a * exp(-b * x), a ~ 1, b ~ 1 + (1 | g), nl = TRUE)
#' # an intercept that a class "b" prior reaches; the two are one model
#' bf(y ~ 0 + Intercept + x)
#' bf(y ~ x, center = FALSE)
#' # treatment contrasts without the intercept column
#' bf(y ~ 0 + g, cmc = FALSE)
#' # a mixture whose components share one standard deviation
#' bf(y ~ x, sigma1 = "sigma2") + mixture(gaussian(), gaussian())
#' @srrstats {G2.0} Inputs expected to be single-valued are asserted to be
#'   so. A distributional parameter fixed to a constant must satisfy
#'   `is.numeric(d) && length(d) == 1L`; the tuning arguments of the
#'   special terms (`gp()`, `rr()`, `car()`, `mm()`, `gr()`) go through
#'   one validator that errors with the argument name and the length it
#'   received when a scalar was expected.
#' @srrstats {G2.1} Inputs are asserted to be of the expected type.
#'   `formula` must inherit from `"formula"` and errors otherwise; the
#'   special-term validator requires finite numeric tuning values; and
#'   multipliers in a `mo()` or `mi()` interaction must be numeric, with
#'   character and factor columns both refused rather than coerced to
#'   all-`NA` and surfacing later as an optimizer failure.
#' @section Missing values under `mi()`:
#' `bf(y | mi() ~ x)` takes a response with missing values, for the 14
#' continuous families brms takes it for. What [frm()] does with a value
#' depends on whether another density reads it:
#'
#' \describe{
#'   \item{No density in the objective reads it}{It integrates to 1, so it
#'     leaves the objective. The fit is the complete-case one, exactly. A
#'     reader whose own density has left does not read: `z | mi() ~ mi(y)` with
#'     `z` missing where `y` is takes both rows out, and a reader's weight of 0
#'     does not read. The row stays in the frame and predicts;
#'     `fit$estimates$miss` has no entry for it.}
#'   \item{A density reads it}{(a predictor's `mi(y)`, `mi(sd)`, a
#'     `cov = FALSE` autocorrelation term.) It stays latent and is
#'     integrated out by a Laplace approximation, on a chart that holds it
#'     in the family's support. `asym_laplace()` and a `mixture()` have no mode
#'     for it to expand about and are refused here.}
#' }
#'
#' The approximation is exact only for a `gaussian` value that `gaussian` means
#' read. Elsewhere it can move an estimate. The largest shift from an exact
#' maximum, in its standard errors, on 200 rows: 2.74 `exgaussian` with 60 read
#' by a slope of 0.05, 2.14 `student` with the same, 0.98 `beta` and 0.96
#' `Gamma` with 100 read by a slope of 0.7, 0.14 `exgaussian` with 60 read by a
#' slope of 0.7. A reader that carries little leaves the row nearly unread, with
#' an unread row's error. Per value, against `integrate()`, on 80 rows with 8
#' missing and a gaussian reader: 0 `gaussian`, -0.114 `Gamma`, -0.098
#' `exponential`, -0.078 `weibull`, +0.008 `frechet`, -0.125 `beta`, -0.079
#' `exgaussian`, -0.076 `von_mises`, -0.037 `lognormal`, -0.023 `skew_normal`,
#' +0.021 `inverse.gaussian`, +0.008 `gen_extreme_value`. `von_mises` loses -1 to
#' -4.2 per value at a mean near the end of its window, where the value has two
#' modes, and estimates there can be off by up to 17 standard errors.
#'
#' After the fit, [frm()] warns, with class `frmtmb_mi_laplace_error`, when the
#' approximation moves an estimate. Three inner Hessians over every read value
#' give Tierney-Kadane's term, a gate that costs 0.1 percent of a fit. Past it, an
#' `integrate()` over 10 of the values at the estimate and at one standard error
#' above it, per parameter of the read response, tells how far a parameter moves:
#' a move of 0.5 or more warns, and `fit$mi_laplace` holds the moves. That stage
#' costs about 37 percent of the fit. For a `von_mises` value, 10 percent or more
#' of read rows with `pi - abs(mu) < 2 / sqrt(kappa)` warn with no integral.
#' `check_mi` in [frmtmb_control()] sets what happens. The shift from an exact
#' maximum, in standard errors, over 144 fits: a shift of 1 or more warned on 75 of
#' 76, and a shift below 0.5 on 3 of 39, and the largest silent shift was 1.01.
#'
#' `frmtmb.sample::frm_sample()` holds every value and has no such error. Its
#' draws name a value as brms does, `Ymi_<resp>[k]`, on the response's scale. If
#' the reader carries little about the value, deleting those rows gives nearly
#' the same model without the error.
#'
#' @srrstats {G2.14c} Missing predictor values can be replaced by imputed
#'   ones inside the model rather than dropped. `bf(x | mi() ~ ...)`
#'   declares an imputation model for a partially observed variable, and
#'   `mi(x)` uses it in another formula, so the missing values become
#'   latent parameters estimated jointly with everything else.
#'   `bf(x | mi(sdx) ~ ...)` supplies known measurement standard
#'   deviations the same way. For imputation performed outside the
#'   model, [frm_multiple()] fits each completed data set and pools by
#'   Rubin's rules.
#' @srrstats {RE2.2} Missing values in the response and in the predictors
#'   are processed differently and separately. Rows with a missing
#'   predictor are removed by `na.action` before fitting, so a model can
#'   be fitted on complete predictor data and used to generate values for
#'   every associated response point; missing values in a variable
#'   declared with `mi()` are not removed but imputed in-model. This is
#'   why frame assembly builds the `mi()` branch with `stats::na.pass`
#'   and drops rows only on the non-`mi()` columns.
#'
#' @export
bf <- function(formula, ..., family = NULL, nl = NULL, center = NULL,
               cmc = NULL, autocor = NULL) {
  if (inherits(formula, c("brmsformula", "bform"))) {
    frm_stop("this formula was built by brms::bf(): attaching brms after ",
             "frmtmb masks frmtmb's bf(), so a bare bf() call now reaches ",
             "brms. Call frmtmb::bf() explicitly, or attach brms before ",
             "frmtmb", call. = FALSE)
  }
  # brms's bf() takes its own output and returns it unchanged when
  # nothing else is given, so code that normalizes a formula by calling
  # bf() on it must not change a model already built
  existing <- inherits(formula, "frmtmb_formula")
  if (!existing && !inherits(formula, "formula")) {
    frm_stop("`formula` must be a formula", call. = FALSE)
  }
  # nl reaches isTRUE() at the end of this function, which reads "yes",
  # NA and c(TRUE, FALSE) as FALSE: bf(..., nl = "yes") used to build a
  # LINEAR model and say nothing. NULL keeps what an existing bf() says
  if (!is.null(nl)) check_flag(nl, "nl")
  if (!is.null(center)) check_flag(center, "center")
  if (!is.null(cmc)) check_flag(cmc, "cmc")
  if (existing) {
    return(bf_update(formula, ..., family = family, nl = nl,
                     center = center, cmc = cmc, autocor = autocor))
  }
  refuse_nested_formula(formula)
  # mvbind(y1, y2) ~ rhs: shared predictors, one bf per response
  if (length(formula) == 3L && is.call(formula[[2]]) &&
      identical(formula[[2]][[1]], as.name("mvbind"))) {
    resps <- as.list(formula[[2]])[-1]
    forms <- lapply(resps, function(r) {
      f1 <- formula
      f1[[2]] <- r
      bf(f1, ..., family = family, nl = nl, center = center, cmc = cmc,
         autocor = autocor)
    })
    return(do.call(mvbf, forms))
  }
  # brms's autocor argument: the terms join the formula of mu. A nonlinear
  # right-hand side is a body, evaluated as R code rather than read as
  # terms, so there they stay beside it for the parser
  ac_slot <- NULL
  if (!is.null(autocor)) {
    if (isTRUE(nl)) {
      ac_formula_terms(autocor)
      ac_slot <- autocor
    } else {
      formula <- add_ac_terms(formula, autocor)
    }
  }
  parsed <- bf_dots(list(...))
  pforms <- parsed[["pforms"]]
  pfix <- parsed[["pfix"]]
  # nl = TRUE with no parameter formula is refused when the model is
  # assembled, not here, as brms refuses it: the formulas may still
  # arrive with `+ lf()` or `+ nlf()`, or from the fit update() keeps
  out <- structure(
    list(formula = formula, pforms = pforms, pfix = pfix, nl = isTRUE(nl),
         nlforms = list(),
         family = if (!is.null(family)) as_frmtmb_family(family)),
    class = c("frmtmb_formula", "frmtmb_bform")
  )
  if (!is.null(center)) out$center <- center
  if (!is.null(cmc)) out$cmc <- cmc
  if (!is.null(ac_slot)) out[["autocor"]] <- ac_slot
  out
}

#' Read `bf()`'s dots into dpar formulas and constants, onto whatever an
#' existing formula already sets. `taken` names the parameters a
#' nonlinear body already defines.
#'
#' A parameter given again, as a formula, a constant or an equation, or
#' one a nonlinear body defines, replaces its earlier definition with
#' brms's message, as brms's `brmsformula()` does: the earlier
#' definitions in the order brms holds them, the formulas, then the
#' constants and equations, then the new ones, and every definition that a
#' later one of its name replaces is listed, so three formulas of `sigma`
#' name it twice. `drop_nl` returns the bodies a new definition replaced.
#'
#' @noRd
bf_dots <- function(dots, pforms = list(), pfix = list(),
                    taken = character(0)) {
  seen <- c(names(pforms), taken, names(pfix))
  for (i in seq_along(dots)) {
    d <- dots[[i]]
    nm <- names(dots)[i] %||% ""
    if (inherits(d, "formula")) {
      d <- named_par_formula(d, nm)
      refuse_nested_formula(d)
      # brms reads the left side with all.vars(), so `sigma + sigma ~ x`
      # names sigma once
      for (dpar in unique(lhs_dpar_names(d[[2]]))) {
        pforms[[dpar]] <- NULL
        pfix[[dpar]] <- NULL
        seen <- c(seen, dpar)
        di <- d
        di[[2]] <- as.name(dpar)
        pforms[[dpar]] <- di
      }
    } else if (is.numeric(d) && length(d) == 1L) {
      if (nm == "") {
        frm_stop(
          "Constant dpar values must be named, e.g. bf(y ~ x, sigma = 1)",
          call. = FALSE)
      }
      pforms[[nm]] <- NULL
      pfix[[nm]] <- NULL
      seen <- c(seen, nm)
      pfix[[nm]] <- d
    } else if (is.character(d) && length(d) == 1L && !is.na(d) &&
                 nzchar(nm)) {
      # brms's spelling for equating one dpar to another; it shares
      # the constants' slot, as it does in brms, so the duplicate rule
      # is the same
      pforms[[nm]] <- NULL
      pfix[[nm]] <- NULL
      seen <- c(seen, nm)
      pfix[[nm]] <- d
    } else {
      frm_stop("Cannot interpret bf() argument ",
               if (nm != "") paste0("'", nm, "'") else i,
               ": expected a dpar formula, a named numeric constant, or ",
               "a dpar equated to another by name, as sigma1 = \"sigma2\"",
               call. = FALSE)
    }
  }
  repl <- seen[duplicated(seen, fromLast = TRUE)]
  if (length(repl)) message_replaced_pars(repl)
  drop_nl <- intersect(taken, c(names(pforms), names(pfix)))
  check_dpar_equations(pfix, c(names(pforms), setdiff(taken, drop_nl)))
  list(pforms = pforms, pfix = pfix, drop_nl = drop_nl)
}

#' brms's message for parameters given again, whose later definitions
#' replace the earlier ones, from `bf()` and from `+ lf()` alike.
#'
#' @noRd
message_replaced_pars <- function(nms) {
  frm_message("Replacing initial definitions of parameters ",
              paste0("'", nms, "'", collapse = ", "))
}

#' brms's class of a parameter name: the name without its trailing
#' digits, so `sigma1` and `sigma2` are both of class `sigma`.
#'
#' @noRd
dpar_name_class <- function(dp) sub("[[:digit:]]*$", "", dp)

#' The rules brms's `bf()` applies to an equation `sigma1 = "sigma2"`,
#' with brms's messages, checked wherever an equation can arrive:
#' `bf()`, `bf()` on a formula already built, and `+ lf()`. `pforms`
#' names every parameter that has a formula, linear or nonlinear. `fn`
#' and `args` name the function and its own arguments, so that a
#' misspelled argument given a string, `bf(y ~ x, famly = "gaussian")`,
#' is named as a misspelling before brms's rule refuses the equation.
#'
#' @noRd
check_dpar_equations <- function(pfix, pforms, fn = "bf()",
                                 args = c("family", "nl", "center", "cmc")) {
  for (dp in names(pfix)) {
    to <- pfix[[dp]]
    if (!is.character(to)) next
    if (identical(dp, to)) {
      frm_stop("Equating '", dp, "' with itself is not meaningful.",
               call. = FALSE)
    }
    cls <- dpar_name_class(dp)
    if (identical(cls, "mu")) {
      frm_stop("Equating parameters of class 'mu' is not allowed.",
               call. = FALSE)
    }
    if (!identical(cls, dpar_name_class(to))) {
      guess <- nearest_formal(dp, args)
      frm_stop(if (!is.null(guess)) {
                 paste0(fn, " has no argument `", dp, "`. Did you mean `",
                        guess, "`? Read as an equation, it fails brms's ",
                        "rule: ")
               },
               "Can only equate parameters of the same class. '", dp,
               "' is of class '", cls, "' and '", to, "' of class '",
               dpar_name_class(to), "'", call. = FALSE)
    }
    # brms stops with an internal error here, in the sum it takes to
    # normalize fixed mixing proportions
    if (identical(cls, "theta")) {
      frm_stop("Equating mixing proportions ('", dp, "' = \"", to, "\") ",
               "is not supported, and brms cannot fit it either. To fix ",
               "the weights, give each theta a constant, as theta1 = 0.5, ",
               "theta2 = 0.5", call. = FALSE)
    }
    if (to %in% names(pfix)) {
      frm_stop("Cannot use fixed parameters on the right-hand side of an ",
               "equation. '", to, "' is itself fixed or equated",
               call. = FALSE)
    }
    if (to %in% pforms) {
      frm_stop("Cannot use predicted parameters on the right-hand side of ",
               "an equation. '", to, "' has a formula of its own, so ",
               "equate the other way round", call. = FALSE)
    }
  }
  invisible(NULL)
}

#' `bf()` on a formula `bf()` already built. With nothing else given the
#' object comes back untouched, which is brms's contract
#' (`identical(form, bf(form))`). Further dpar formulas and constants are
#' added; one naming a parameter the formula already sets replaces it
#' with brms's message (`bf_dots()`), as `+ lf()` does
#' (`bform_replace_pars()`).
#'
#' @noRd
bf_update <- function(formula, ..., family = NULL, nl = NULL,
                      center = NULL, cmc = NULL, autocor = NULL) {
  dots <- list(...)
  if (!length(dots) && is.null(family) && is.null(nl) && is.null(center) &&
        is.null(cmc) && is.null(autocor)) {
    return(formula)
  }
  if (!is.null(autocor)) {
    if (isTRUE(nl) || (is.null(nl) && isTRUE(formula[["nl"]]))) {
      ac_formula_terms(autocor)
      formula[["autocor"]] <- autocor
    } else {
      formula[["formula"]] <- add_ac_terms(formula[["formula"]], autocor)
    }
  }
  if (length(dots)) {
    parsed <- bf_dots(dots, formula[["pforms"]], formula[["pfix"]],
                      taken = names(formula[["nlforms"]]))
    formula[["pforms"]] <- parsed[["pforms"]]
    formula[["pfix"]] <- parsed[["pfix"]]
    # a body a new definition replaced, as bform_replace_pars() drops it
    dn <- parsed[["drop_nl"]]
    if (length(dn)) {
      formula[["nlforms"]] <- formula[["nlforms"]][
        setdiff(names(formula[["nlforms"]]), dn)]
    }
  }
  if (!is.null(nl)) formula[["nl"]] <- isTRUE(nl)
  if (!is.null(center)) formula[["center"]] <- center
  if (!is.null(cmc)) formula[["cmc"]] <- cmc
  if (!is.null(family)) formula[["family"]] <- as_frmtmb_family(family)
  formula
}

#' A parameter formula in its two-sided form. brms takes the parameter
#' either on the left, `sigma ~ x`, or as the argument name of a
#' one-sided formula, `sigma = ~ x`; both are the same formula. A
#' one-sided formula with no name belongs to no parameter.
#'
#' @noRd
named_par_formula <- function(d, nm) {
  if (length(d) == 3L) return(d)
  if (!nzchar(nm)) {
    frm_stop("Additional formulas must be named: '", deparse1(d), "' does ",
             "not say which parameter it belongs to. Write it two-sided, ",
             "as sigma ~ x, or name it, as sigma = ~ x", call. = FALSE)
  }
  structure(call("~", as.name(nm), d[[2L]]), class = "formula",
            .Environment = environment(d))
}

#' Refuse a formula whose right-hand side is itself a formula.
#'
#' `y ~ ~ x` parses, and until this refusal it fitted `y ~ x` without a
#' word, so a doubled tilde that lost a term in editing went unnoticed.
#' brms refuses the same shape by name (its issue #749) and checks the
#' top level only, which is what is checked here: a `~` nested inside
#' another call is left to whatever reads that call.
#'
#' @noRd
refuse_nested_formula <- function(f) {
  rhs <- f[[length(f)]]
  if (is.call(rhs) && identical(rhs[[1L]], as.name("~"))) {
    frm_stop("Nested formulas are not allowed: the right-hand side of '",
             deparse1(f), "' is itself a formula. Did you use '~~' ",
             "somewhere?", call. = FALSE)
  }
  invisible(f)
}

#' The left-hand side of a dpar or nonlinear-parameter formula, checked
#' once for `bf()` and `lf()`: it becomes part of a coefficient name, so
#' dots and underscores are refused rather than allowed to collide with
#' the `dpar_term` separator.
#'
#' @noRd
check_dpar_name <- function(dpar) {
  if (!grepl("^[a-zA-Z][a-zA-Z0-9]*$", dpar)) {
    frm_stop("Invalid parameter name '", dpar, "': names must be ",
             "alphanumeric and must not contain dots or underscores (they ",
             "collide with coefficient naming)", call. = FALSE)
  }
  dpar
}

#' The parameter names on the left of one dpar formula. brms lets a
#' single formula name several nonlinear parameters (`b1 + b2 ~ 1`);
#' each name then gets its own copy of the right-hand side, which is
#' the same model as writing the formulas out.
#'
#' @noRd
lhs_dpar_names <- function(lhs) {
  if (is.call(lhs) && identical(lhs[[1L]], as.name("+")) &&
      length(lhs) == 3L) {
    return(c(lhs_dpar_names(lhs[[2L]]), lhs_dpar_names(lhs[[3L]])))
  }
  check_dpar_name(deparse1(lhs))
}

#' Add parameter formulas to a model formula
#'
#' brms's `lf()`: one or more two-sided formulas for distributional or
#' nonlinear parameters, added to a [bf()] with `+`. It is sugar for
#' passing the same formulas to `bf()` directly, and is useful when the
#' parameter formulas are built somewhere else than the response
#' formula.
#'
#' `bf(y ~ x) + lf(sigma ~ z)` and `bf(y ~ x, sigma ~ z)` give the same
#' model. In a multivariate model, add an `lf()` to the `bf()` of the
#' response it belongs to, or name that response with `resp =`:
#' `bf(y1 ~ x) + bf(y2 ~ x) + bf(y3 ~ x) + lf(sigma ~ z, resp = "y3")`.
#'
#' @param ... Two-sided formulas naming the parameter on the left, e.g.
#'   `sigma ~ x` or (with `nl = TRUE` on the `bf()`) a nonlinear
#'   parameter's formula `a ~ 1 + (1 | g)`, or one-sided formulas named
#'   by their parameter, `sigma = ~ x`. As in brms, `lf()` also takes
#'   what [bf()] takes besides formulas: a parameter fixed to a
#'   constant, `sigma = 2`, or equated to another, `sigma1 = "sigma2"`.
#' @param resp The response the formulas belong to, when the `lf()` is
#'   added to a multivariate formula. `NULL` (the default) adds them to
#'   the `bf()` on the left of the `+`, which must then be a single
#'   formula.
#' @param center `FALSE` makes the intercept of each of these formulas an
#'   ordinary coefficient, class `"b"` with coef `"Intercept"`, instead
#'   of brms's class `"Intercept"`: the same as `0 + Intercept` in the
#'   formula. See [bf()]. `NULL`, the default, leaves the intercept as
#'   class `"Intercept"`.
#' @param cmc `FALSE` turns off cell-mean coding in each of these
#'   formulas: without an intercept, a factor keeps its treatment
#'   contrasts, in the population-level and the group-level terms. See
#'   [bf()]. `NULL`, the default, keeps R's cell-mean coding.
#' @return An object of class `frmtmb_lf`, to be added to a [bf()].
#' @examples
#' # the two spellings are the same model
#' bf(y ~ x) + lf(sigma ~ z)
#' bf(y ~ x, sigma ~ z)
#'
#' # nonlinear parameter formulas can arrive the same way
#' bf(y ~ a * exp(-b * x), a ~ 1, nl = TRUE) + lf(b ~ 1 + (1 | g))
#'
#' # in a multivariate formula, resp = says which response it modifies
#' bf(y1 ~ x) + bf(y2 ~ x) + bf(y3 ~ x) + lf(sigma ~ z, resp = "y3")
#' @export
lf <- function(..., resp = NULL, center = NULL, cmc = NULL) {
  check_lf_resp(resp, "lf()")
  if (!is.null(center)) check_flag(center, "center")
  if (!is.null(cmc)) check_flag(cmc, "cmc")
  dots <- list(...)
  pforms <- list()
  pfix <- list()
  for (i in seq_along(dots)) {
    d <- dots[[i]]
    nm <- names(dots)[i] %||% ""
    if (!inherits(d, "formula")) {
      # brms's lf() hands its entries to bf(), so a named constant or an
      # equation is as valid here as there
      if (nzchar(nm) && length(d) == 1L &&
            ((is.numeric(d) && !is.na(d)) || (is.character(d) && !is.na(d)))) {
        if (nm %in% c(names(pforms), names(pfix))) {
          frm_stop("Duplicated parameter in lf(): '", nm, "'", call. = FALSE)
        }
        pfix[[nm]] <- d
        next
      }
      frm_stop("lf() takes parameter formulas, e.g. lf(sigma ~ x), or a ",
               "named parameter fixed to a constant, lf(sigma = 2), or ",
               "equated to another, lf(sigma1 = \"sigma2\"); not ",
               arg_desc(d), if (nzchar(nm)) paste0(" as '", nm, "'"),
               call. = FALSE)
    }
    d <- named_par_formula(d, nm)
    refuse_nested_formula(d)
    for (dpar in lhs_dpar_names(d[[2]])) {
      if (dpar %in% c(names(pforms), names(pfix))) {
        frm_stop("Duplicated parameter formula in lf(): '", dpar, "'",
                 call. = FALSE)
      }
      di <- d
      di[[2]] <- as.name(dpar)
      # carried on the formula itself, which is what reaches the parser
      # through bf() and mvbf() unchanged
      if (!is.null(center)) attr(di, "center") <- center
      if (!is.null(cmc)) attr(di, "cmc") <- cmc
      pforms[[dpar]] <- di
    }
  }
  if (!length(pforms) && !length(pfix)) {
    frm_stop("lf() needs at least one parameter formula, e.g. lf(sigma ~ x)",
             call. = FALSE)
  }
  check_dpar_equations(pfix, names(pforms), fn = "lf()",
                       args = c("resp", "center", "cmc"))
  structure(list(pforms = pforms, pfix = pfix, resp = resp),
            class = "frmtmb_lf")
}

#' `resp =` of lf() and nlf() is one response name.
#'
#' @noRd
check_lf_resp <- function(resp, fn) {
  if (is.null(resp)) return(invisible(NULL))
  if (!is.character(resp) || length(resp) != 1L || is.na(resp) ||
      !nzchar(resp)) {
    frm_stop(fn, ": resp must be a single response name, not ",
             arg_desc(resp), call. = FALSE)
  }
  invisible(NULL)
}

#' @export
print.frmtmb_lf <- function(x, ...) {
  frm_check_dots(...)
  for (f in x$pforms) print_pform(f)
  for (nm in names(x[["pfix"]])) cat(nm, "=", x[["pfix"]][[nm]], "\n")
  invisible(x)
}

#' One parameter formula as `print()` shows it, with the settings it
#' carries from `lf()`.
#'
#' @noRd
print_pform <- function(f) {
  cat(deparse1(f),
      if (isFALSE(attr(f, "cmc", exact = TRUE))) " (cmc = FALSE)",
      if (isFALSE(attr(f, "center", exact = TRUE))) " (center = FALSE)",
      "\n", sep = "")
}

#' Add a nonlinear parameter formula to a model formula
#'
#' brms's `nlf()`: it declares that one parameter is computed by a
#' NONLINEAR expression rather than by a linear predictor. The names in
#' that expression are either other model parameters, each of which
#' needs its own formula, or columns of the data.
#'
#' `bf(y ~ a) + nlf(a ~ exp(b * x)) + lf(b ~ 1)` is the same model as
#' `bf(y ~ exp(b * x), b ~ 1, nl = TRUE)`, written the other way round.
#' Where `nl = TRUE` makes the response formula the nonlinear body,
#' `nlf()` names the parameter it belongs to, so any parameter can have
#' one: `bf(y ~ x) + nlf(sigma ~ a + b * z) + lf(a ~ 1, b ~ 1)` is a
#' nonlinear model for the residual standard deviation with a linear
#' `mu`, which `nl = TRUE` cannot spell.
#'
#' Bodies may be chained: an `nlf()` body can name a parameter that
#' another `nlf()` defines, to any depth. The parameters are evaluated
#' in dependency order, and a cycle is refused by name. Each
#' parameter's link is applied to the body's value, so
#' `nlf(sigma ~ a + b * z)` gives `sigma = exp(a + b * z)` under the
#' default log link, exactly as in brms.
#'
#' A body may also name another distributional parameter of the same
#' response, which reads that parameter's per-row VALUE. This is the one
#' place frmtmb goes beyond brms, where such a name is a data column and
#' the model is refused when no column has it. It buys the variance
#' function of the model's own mean that nlme writes as
#' `varPower(form = ~ fitted(.))`: with the default log link on `sigma`,
#' `nlf(sigma ~ ls + th * log(abs(mu)))` is
#' `sd = exp(ls) * |mu|^th`. A column of the data still wins over the
#' parameter name, so a body ported from brms keeps its meaning.
#'
#' A function the body CALLS is looked up in RTMB before anywhere else,
#' so a bare `pnorm()` or `qgamma()` is the tape-capable version and
#' needs no `RTMB::` prefix. See the "What a nonlinear body sees"
#' section of [frm()] for the whole rule, including the `stats::` escape
#' hatch.
#'
#' Like [lf()], an `nlf()` in a multivariate model is added to the
#' `bf()` of the response it belongs to, or names that response with
#' `resp =`.
#'
#' @param formula A two-sided formula naming the parameter on the left
#'   and its nonlinear body on the right, e.g. `sigma ~ a * exp(b * x)`.
#' @param ... Further two-sided formulas, treated as LINEAR parameter
#'   formulas exactly as if passed to [lf()] - the brms convention.
#' @param resp The response the formulas belong to, when the `nlf()` is
#'   added to a multivariate formula, as in [lf()].
#' @param loop Accepted for brms source compatibility and ignored.
#'   frmtmb evaluates a nonlinear body once over whole vectors, which is
#'   brms's `loop = FALSE`; a body built from elementwise operations has
#'   the same value either way.
#' @return An object of class `frmtmb_nlf`, to be added to a [bf()].
#' @examples
#' # the composed spelling of a nonlinear model
#' bf(y ~ a) + nlf(a ~ exp(b * x)) + lf(b ~ 1)
#'
#' # a nonlinear sigma with a linear mu
#' bf(y ~ x) + nlf(sigma ~ a + b * z) + lf(a ~ 1, b ~ 1)
#'
#' # bodies chain: cc feeds a, a feeds mu
#' bf(y ~ a, nl = TRUE) + nlf(a ~ cc * x) + nlf(cc ~ exp(b)) + lf(b ~ 1)
#'
#' # a variance function of the fitted mean: sd = exp(ls) * |mu|^th
#' bf(y ~ x) + nlf(sigma ~ ls + th * log(abs(mu))) + lf(ls ~ 1, th ~ 1)
#' @export
nlf <- function(formula, ..., resp = NULL, loop = NULL) {
  check_lf_resp(resp, "nlf()")
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    frm_stop("nlf() takes a two-sided formula naming the parameter on the ",
             "left: e.g. nlf(sigma ~ a * exp(b * x))", call. = FALSE)
  }
  refuse_nested_formula(formula)
  lhs <- formula[[2L]]
  if (is.call(lhs) && identical(lhs[[1L]], as.name("+"))) {
    frm_stop("nlf() declares one parameter at a time, and '", deparse1(lhs),
             "' names several. Sharing one nonlinear body would make them ",
             "the same function of the data, which leaves the model ",
             "aliased; write one nlf() per parameter", call. = FALSE)
  }
  dpar <- check_dpar_name(deparse1(lhs))
  nlforms <- list()
  nlforms[[dpar]] <- formula
  more <- if (length(list(...))) lf(...) else list()
  pforms <- more[["pforms"]] %||% list()
  if (length(more[["pfix"]])) {
    frm_stop("nlf() passes its further arguments to lf() as linear ",
             "parameter formulas; add the constant or equation ",
             paste0("'", names(more[["pfix"]]), "'", collapse = ", "),
             " with + lf() instead", call. = FALSE)
  }
  if (dpar %in% names(pforms)) {
    frm_stop("nlf() gives '", dpar, "' both a nonlinear body and a linear ",
             "formula; it can have one or the other", call. = FALSE)
  }
  structure(list(nlforms = nlforms, pforms = pforms, resp = resp),
            class = "frmtmb_nlf")
}

#' @export
print.frmtmb_nlf <- function(x, ...) {
  frm_check_dots(...)
  for (f in x$nlforms) cat(deparse1(f), " (nonlinear)\n", sep = "")
  for (f in x$pforms) cat(deparse1(f), "\n")
  invisible(x)
}

#' Add to a model formula
#'
#' One `+` method serves [bf()] and [mvbf()] objects alike, so a sum of
#' any number of formulas reads left to right. The sum of `bf(y1 ~ x)`,
#' `bf(y2 ~ x)` and `bf(y3 ~ x)` is
#' `mvbf(bf(y1 ~ x), bf(y2 ~ x), bf(y3 ~ x))`.
#'
#' The right-hand side can be another formula, a family, [lf()],
#' [nlf()] or [set_rescor()]. A family added to a single formula sets
#' its family. A family added to a multivariate formula goes to every
#' response that has no family yet, so in the sum of `bf(o ~ x)`,
#' `cumulative()`, `bf(y ~ x)` and `gaussian()` the response `o` stays
#' ordinal. brms instead gives the last family to every response. An
#' [lf()] or [nlf()] added to a multivariate formula names its response
#' with `resp =`.
#'
#' @param e1 A `bf()` or `mvbf()` object.
#' @param e2 The object to add.
#' @return A `frmtmb_formula` or a `frmtmb_mvformula`.
#' @examples
#' # three responses, one family for all of them
#' bf(y1 ~ x) + bf(y2 ~ x) + bf(y3 ~ x) + gaussian()
#'
#' # a family per response, and a dpar formula for the third response
#' bf(o ~ x) + cumulative() + bf(y1 ~ x) + gaussian() + bf(y2 ~ x) +
#'   lf(sigma ~ x, resp = "y2")
#' @name plus-bform
#' @export
"+.frmtmb_bform" <- function(e1, e2) {
  if (missing(e2)) return(e1)
  # R's Ops group dispatch calls this method when EITHER operand is a
  # bf() or mvbf() object. A single method for the shared parent class
  # is what lets a formula and a multivariate formula meet: with two
  # different methods R warns "Incompatible methods" and falls back to
  # the internal `+`. chooseOpsMethod() would settle that too, but only
  # from R 4.3.
  if (!inherits(e1, "frmtmb_bform")) {
    frm_stop("Cannot add a 'frmtmb_formula' to an object of class ",
             paste(class(e1), collapse = "/"), ". Start the sum with ",
             "the bf() formula, e.g. bf(y ~ x) + gaussian()", call. = FALSE)
  }
  if (inherits(e1, "frmtmb_mvformula")) plus_mvbf(e1, e2) else plus_bf(e1, e2)
}

#' The response label of one `bf()`, as `resp =` addresses it: the
#' left-hand side without its addition terms.
#'
#' @noRd
bform_resp_label <- function(f) {
  lhs <- f$formula[[2L]]
  if (is.call(lhs) && identical(lhs[[1L]], as.name("|"))) lhs <- lhs[[2L]]
  deparse1(lhs)
}

#' `resp =` of an lf() or nlf() matches a response by its name or by the
#' name brms makes of it (`y_a` is `ya`).
#'
#' @noRd
bform_resp_matches <- function(f, resp) {
  lab <- bform_resp_label(f)
  resp %in% c(lab, brms_stan_name(lab))
}

#' brms's refusal of an autocorrelation term object added to a formula,
#' in brms's words.
#'
#' @noRd
stop_ac_term_added <- function(what = "brmsformula") {
  frm_stop("Autocorrelation terms can only be specified on the right-hand ",
           "side of a formula, not added to a '", what, "' object. Write ",
           "the term in the formula, bf(y ~ x + ar(time, gr)), or add it ",
           "with acformula(~ ar(time, gr))", call. = FALSE)
}

#' Drop the definitions of parameters `nms` from a `bf()` before a later
#' `lf()` or `nlf()` sets them again: a formula, a fixed value or an
#' equation, and a nonlinear body. The later definition wins, with
#' brms's message (its `brmsformula()` does the same to a parameter
#' given twice). A parameter is one of the three, so the old one has to
#' go whichever kind the new one is.
#'
#' @noRd
bform_replace_pars <- function(e1, nms) {
  old <- intersect(nms, c(names(e1$pforms), names(e1$pfix),
                          names(e1$nlforms)))
  if (!length(old)) return(e1)
  message_replaced_pars(old)
  for (slot in c("pforms", "pfix", "nlforms")) {
    if (any(old %in% names(e1[[slot]]))) {
      e1[[slot]] <- e1[[slot]][setdiff(names(e1[[slot]]), old)]
    }
  }
  e1
}

#' `bf() + e2`.
#'
#' @noRd
plus_bf <- function(e1, e2) {
  if (inherits(e2, "frmtmb_mvformula") || inherits(e2, "frmtmb_formula")) {
    return(mvbf(e1, e2))
  }
  if ((inherits(e2, "frmtmb_lf") || inherits(e2, "frmtmb_nlf")) &&
      !is.null(e2[["resp"]]) && !bform_resp_matches(e1, e2[["resp"]])) {
    fn <- if (inherits(e2, "frmtmb_lf")) "lf()" else "nlf()"
    frm_stop(fn, " names resp = '", e2[["resp"]], "', but the bf() it is ",
             "added to models '", bform_resp_label(e1), "'", call. = FALSE)
  }
  if (inherits(e2, "frmtmb_lf")) {
    # formulas, then constants and equations, which lf() takes as well
    nms <- c(names(e2$pforms), names(e2[["pfix"]]))
    e1 <- bform_replace_pars(e1, nms)
    for (nm in nms) {
      if (nm %in% names(e2$pforms)) {
        e1$pforms[[nm]] <- e2$pforms[[nm]]
      } else {
        e1$pfix[[nm]] <- e2[["pfix"]][[nm]]
      }
    }
    check_dpar_equations(e1$pfix, c(names(e1$pforms), names(e1$nlforms)))
    return(e1)
  }
  if (inherits(e2, "frmtmb_nlf")) {
    e1 <- bform_replace_pars(e1, c(names(e2$nlforms), names(e2$pforms)))
    for (nm in names(e2$nlforms)) {
      e1$nlforms[[nm]] <- e2$nlforms[[nm]]
    }
    for (nm in names(e2$pforms)) {
      e1$pforms[[nm]] <- e2$pforms[[nm]]
    }
    check_dpar_equations(e1$pfix, c(names(e1$pforms), names(e1$nlforms)))
    return(e1)
  }
  if (inherits(e2, "frmtmb_mecor")) {
    e1$mecor <- e2$mecor
    return(e1)
  }
  if (inherits(e2, "frmtmb_ac_term")) stop_ac_term_added()
  if (inherits(e2, "frmtmb_acformula")) {
    r <- attr(e2, "resp")
    if (!is.null(r) && !bform_resp_matches(e1, r)) {
      frm_stop("acformula() names resp = '", r, "', but the bf() it is ",
               "added to models '", bform_resp_label(e1), "'", call. = FALSE)
    }
    if (isTRUE(e1[["nl"]])) {
      ac_formula_terms(e2)
      e1[["autocor"]] <- e2
    } else {
      e1$formula <- add_ac_terms(e1$formula, e2)
    }
    return(e1)
  }
  if (inherits(e2, "frmtmb_rescor")) {
    frm_stop("set_rescor() applies to multivariate formulas; combine ",
             "responses with mvbf() or `bf() + bf()` first", call. = FALSE)
  }
  if (inherits(e2, "frmtmb_family") || inherits(e2, "family") ||
      is.function(e2)) {
    e1$family <- as_frmtmb_family(e2)
    return(e1)
  }
  frm_stop("Cannot add an object of class ", paste(class(e2), collapse = "/"),
           " to a 'frmtmb_formula'", call. = FALSE)
}

#' Combine formulas into a multivariate model
#'
#' Each response keeps its own formula, family, dpar formulas, and
#' addition terms. Residual correlation between gaussian responses is
#' requested with `rescor = TRUE` or [set_rescor()]. Random-effect
#' correlation across responses uses the brms `|ID|` syntax, e.g.
#' `(1 | p | g)` in several formulas correlates their `g` effects.
#'
#' The linked terms merge into one covariance block, so they must all
#' name the same grouping specification. When they all write
#' `gr(g, cov = A)` (or all `gr(g, prec = Q)`) with the same matrix, the
#' merged block keeps it: its covariance is `A (x) Sigma`, with `Sigma`
#' unstructured across the merged coefficients. A two-trait animal model
#' is therefore the same fit whether written across two responses with
#' `(1 | q | gr(id, cov = A))` or in long format as a single
#' `(0 + trait | gr(id, cov = A))`. Mixing structures under one key -
#' a plain `g` in one formula and `gr(g, cov = A)` in another, or
#' `cov =` against `prec =` - is refused, because a merged block has
#' room for one structure.
#'
#' @param ... `bf()` formulas, each with a family attached (or supply one
#'   `family` to [frm()] for all of them).
#' @param rescor Model residual correlation between the responses
#'   (gaussian only). `mvbf()` defaults to `FALSE`, `set_rescor()` to
#'   `TRUE`. It is brms's spelling on both, and brms's default on
#'   `set_rescor()`; brms's `mvbf()` defaults to `NULL` and decides
#'   later, which frmtmb settles at formula-assembly time instead.
#' @return An object of class `frmtmb_mvformula`.
#' @examples
#' set.seed(2)
#' n <- 160
#' dd <- data.frame(x = rnorm(n), g = factor(rep(1:16, 10)))
#' u <- cbind(rnorm(16, 0, 0.8), rnorm(16, 0, 0.8))
#' e <- rnorm(n)                      # a disturbance both responses see
#' dd$y1 <- 1 + 0.5 * dd$x + u[dd$g, 1] + e + rnorm(n, 0, 0.5)
#' dd$y2 <- 2 - 0.3 * dd$x + u[dd$g, 2] + e + rnorm(n, 0, 0.5)
#'
#' # each response keeps its own formula and family
#' fit <- frm(mvbf(bf(y1 ~ x), bf(y2 ~ x)) + gaussian(), data = dd)
#' fixef(fit)
#'
#' # rescor estimates the correlation of the residuals
#' fit_rc <- frm(mvbf(bf(y1 ~ x), bf(y2 ~ x), rescor = TRUE) + gaussian(),
#'               data = dd)
#' rescor_matrix(fit_rc)
#'
#' # set_rescor() turns it on after the fact, and `+` also combines bf()s
#' mvbf(bf(y1 ~ x), bf(y2 ~ x)) + set_rescor(TRUE)
#' bf(y1 ~ x) + bf(y2 ~ x)
#'
#' # |ID| correlates the random effects of the two responses
#' fit_id <- frm(mvbf(bf(y1 ~ x + (1 | p | g)), bf(y2 ~ x + (1 | p | g))) +
#'                 gaussian(), data = dd)
#' VarCorr(fit_id)
#' @export
mvbf <- function(..., rescor = FALSE) {
  check_flag(rescor, "rescor")
  forms <- list(...)
  flat <- list()
  # a set_mecor() already added to a multivariate formula survives the
  # formula being combined with another response
  mecor <- NULL
  for (f in forms) {
    if (inherits(f, "frmtmb_mvformula")) {
      flat <- c(flat, f$forms)
      if (isTRUE(f$rescor)) rescor <- TRUE
      mecor <- f[["mecor"]] %||% mecor
    } else if (inherits(f, "frmtmb_formula")) {
      flat <- c(flat, list(f))
    } else {
      frm_stop("mvbf() takes bf() formulas", call. = FALSE)
    }
  }
  if (length(flat) < 2) {
    frm_stop("mvbf() needs at least two responses", call. = FALSE)
  }
  out <- list(forms = flat, rescor = isTRUE(rescor))
  if (!is.null(mecor)) out$mecor <- mecor
  structure(out, class = c("frmtmb_mvformula", "frmtmb_bform"))
}

#' @rdname mvbf
#' @param rescor_value The spelling `set_rescor()` shipped with, still
#'   accepted as an alias of `rescor`. It existed only because this Rd
#'   page documents two functions and could not carry two `rescor`
#'   entries; brms spells the argument `rescor`, and so does this
#'   function now. Give one spelling or the other, not both.
#' @export
set_rescor <- function(rescor = arg_unset(),
                       rescor_value = arg_unset()) {
  # both spellings default to the "not supplied" marker so that either
  # one alone is a setting and both together are a refusal; the value
  # the function acts on when neither is given is still TRUE
  rescor <- dual_arg(rescor, rescor_value, "rescor", "rescor_value",
                     "set_rescor()", default = TRUE)
  check_flag(rescor, "rescor",
             what = "(`rescor_value` is the same setting under its old name)")
  structure(list(rescor = isTRUE(rescor)), class = "frmtmb_rescor")
}

#' `mvbf() + e2`.
#'
#' @noRd
plus_mvbf <- function(e1, e2) {
  if (inherits(e2, "frmtmb_lf") || inherits(e2, "frmtmb_nlf")) {
    fn <- if (inherits(e2, "frmtmb_lf")) "lf()" else "nlf()"
    resps <- vapply(e1$forms, bform_resp_label, "")
    if (is.null(e2[["resp"]])) {
      eg <- if (inherits(e2, "frmtmb_lf")) "lf(sigma ~ z" else
        "nlf(sigma ~ a * z"
      frm_stop(fn, " does not say which response it belongs to. Name the ",
               "response, e.g. + ", eg, ", resp = \"", resps[length(resps)],
               "\"), or add it directly after the bf() it modifies. The ",
               "responses are: ", paste(resps, collapse = ", "),
               call. = FALSE)
    }
    at <- which(vapply(e1$forms, bform_resp_matches, TRUE,
                       resp = e2[["resp"]]))
    if (length(at) != 1L) {
      frm_stop(fn, " names resp = '", e2[["resp"]], "', which is not one of ",
               "the responses: ", paste(resps, collapse = ", "),
               call. = FALSE)
    }
    e1$forms[[at]] <- plus_bf(e1$forms[[at]], e2)
    return(e1)
  }
  if (inherits(e2, "frmtmb_rescor")) {
    e1$rescor <- e2$rescor
    return(e1)
  }
  if (inherits(e2, "frmtmb_mecor")) {
    e1$mecor <- e2$mecor
    return(e1)
  }
  if (inherits(e2, "frmtmb_ac_term")) stop_ac_term_added("mvbrmsformula")
  if (inherits(e2, "frmtmb_acformula")) {
    # brms's plus_mvbrmsformula() refuses an acformula without resp
    r <- attr(e2, "resp")
    resps <- vapply(e1$forms, bform_resp_label, "")
    if (is.null(r)) {
      frm_stop("Don't know how to add a acformula object without the ",
               "response variable name: write acformula(~ ..., resp = \"",
               resps[length(resps)], "\")", call. = FALSE)
    }
    at <- which(vapply(e1$forms, bform_resp_matches, TRUE, resp = r))
    if (length(at) != 1L) {
      frm_stop("'resp' should be one of ", paste(resps, collapse = ", "),
               ".", call. = FALSE)
    }
    e1$forms[[at]] <- plus_bf(e1$forms[[at]], e2)
    return(e1)
  }
  if (inherits(e2, "frmtmb_mvformula") || inherits(e2, "frmtmb_formula")) {
    return(mvbf(e1, e2, rescor = e1$rescor))
  }
  if (inherits(e2, "frmtmb_family") || inherits(e2, "family") ||
      is.function(e2)) {
    fam <- as_frmtmb_family(e2)
    e1$forms <- lapply(e1$forms, function(f) {
      if (is.null(f$family)) f$family <- fam
      f
    })
    return(e1)
  }
  frm_stop("Cannot add an object of class ", paste(class(e2), collapse = "/"),
           " to a 'frmtmb_mvformula'", call. = FALSE)
}

#' @export
print.frmtmb_mvformula <- function(x, ...) {
  frm_check_dots(...)
  for (f in x$forms) print(f)
  cat("rescor:", x$rescor, "\n")
  invisible(x)
}

#' @export
print.frmtmb_formula <- function(x, ...) {
  frm_check_dots(...)
  cat(deparse1(x$formula), if (isTRUE(x$nl)) " (nonlinear)" else "",
      if (isFALSE(x[["cmc"]])) " (cmc = FALSE)" else "", "\n", sep = "")
  if (!is.null(x[["autocor"]])) {
    cat("autocor: ", deparse1(x[["autocor"]]), "\n", sep = "")
  }
  for (f in x$nlforms) cat(deparse1(f), " (nonlinear)\n", sep = "")
  for (f in x$pforms) print_pform(f)
  for (nm in names(x$pfix)) cat(nm, "=", x$pfix[[nm]], "\n")
  if (!is.null(x$family)) {
    cat("Family:", x$family[["family"]], "\n")
  }
  invisible(x)
}

#' Normalize a plain formula or `bf()`/`mvbf()` object plus an optional
#' family argument into a bform with families attached: the argument
#' fills empty per-response slots of a multivariate form and overrides
#' a univariate one. A response left without a family after that gets
#' `gaussian()`, the brms/lme4/glmmTMB convention. Shared by `frm()`,
#' `get_prior()`, and `frm_simulate()` so the coercion cannot drift
#' between entry points.
#'
#' @noRd
as_bform <- function(formula, family = NULL) {
  bform <- if (inherits(formula,
                        c("frmtmb_formula", "frmtmb_mvformula"))) {
    formula
  } else {
    bf(formula)
  }
  if (is.list(family) && !is.object(family)) {
    # brms's list of families, one per response in formula order. Like
    # a single family argument, an entry fills a response that has no
    # family of its own (brms:::validate_formula.mvbrmsformula)
    if (!inherits(bform, "frmtmb_mvformula")) {
      frm_stop("A list of families is for a multivariate model, one ",
               "family per response. This formula has one response: pass ",
               "its family alone, as family = gaussian()", call. = FALSE)
    }
    if (length(family) != length(bform$forms)) {
      frm_stop("If 'family' is a list, it has to be of the same length as ",
               "the number of response variables: ", length(family),
               " families for ", length(bform$forms), " responses",
               call. = FALSE)
    }
    fams <- lapply(family, as_frmtmb_family)
    for (i in seq_along(fams)) {
      if (is.null(bform$forms[[i]]$family)) {
        bform$forms[[i]]$family <- fams[[i]]
      }
    }
  } else if (!is.null(family)) {
    fam <- as_frmtmb_family(family)
    if (inherits(bform, "frmtmb_mvformula")) {
      bform$forms <- lapply(bform$forms, function(f) {
        if (is.null(f$family)) f$family <- fam
        f
      })
    } else {
      bform$family <- fam
    }
  }
  # Silent, like glmmTMB and lme4: a message here would fire on every
  # linear mixed model, which is the most common fit there is.
  if (inherits(bform, "frmtmb_mvformula")) {
    bform$forms <- lapply(bform$forms, function(f) {
      if (is.null(f$family)) f$family <- default_family()
      f
    })
  } else if (is.null(bform$family)) {
    bform$family <- default_family()
  }
  bform
}

#' Expand `.` against the data, as brms does before it reads a formula
#' (`brms:::expand_dot_formula()`): [stats::terms()] replaces it with
#' every column of `data` that the formula does not use on its left, and
#' a formula it cannot expand is kept as written, for the frame to
#' refuse by name. Every linear formula of every response is expanded,
#' each on its own, which is brms's rule: `sigma ~ .` takes all the
#' columns, the response included.
#'
#' @noRd
expand_dot_bform <- function(bform, data) {
  if (is.null(data)) return(bform)
  expand <- function(f) {
    if (!inherits(f, "formula") || !"." %in% all.vars(f)) return(f)
    tt <- tryCatch(stats::terms(f, data = data), error = function(e) NULL)
    if (is.null(tt)) return(f)
    out <- dot_drop_removed(f, data) %||% stats::formula(tt)
    attributes(out) <- attributes(f)
    out
  }
  one <- function(b) {
    b$formula <- expand(b$formula)
    b$pforms <- lapply(b$pforms, expand)
    b
  }
  if (inherits(bform, "frmtmb_mvformula")) {
    bform$forms <- lapply(bform$forms, one)
    bform
  } else {
    one(bform)
  }
}

#' `.` expanded without the columns the formula removes at its top level:
#' `y ~ . - w` becomes `y ~ (x + z)`, where [stats::terms()] writes
#' `y ~ (x + z + w) - w`. Both are the same model, but the second names
#' `w`, so a refit on data without `w` was refused, where brms 2.23.0
#' reads only the terms that stay and fits it. `NULL`
#' when no such removal is written, and the caller keeps terms()'s
#' expansion. A removed column that the formula reads elsewhere, as in
#' `. - w + w:x`, stays.
#'
#' @noRd
dot_drop_removed <- function(f, data) {
  rhs <- reformulas::RHSForm(f)
  lhs <- if (length(f) == 3L) all.vars(f[[2L]]) else character(0)
  # terms() puts every column of the data that the response does not
  # use in place of the dot
  dot <- setdiff(names(data), lhs)
  # the top-level sum as signed terms, left to right
  flat <- function(e) {
    if (is.call(e) && length(e) == 3L &&
          (identical(e[[1L]], as.name("+")) ||
             identical(e[[1L]], as.name("-")))) {
      return(c(flat(e[[2L]]),
               list(list(sign = as.character(e[[1L]]), term = e[[3L]]))))
    }
    list(list(sign = "+", term = e))
  }
  parts <- flat(rhs)
  is_dot <- vapply(parts, function(p) identical(p$term, as.name(".")), NA)
  removed <- vapply(parts, function(p) {
    p$sign == "-" && is.name(p$term) && as.character(p$term) %in% dot
  }, NA)
  if (sum(is_dot) != 1L || !any(removed)) return(NULL)
  rm_names <- vapply(parts[removed], function(p) as.character(p$term), "")
  rest <- unlist(lapply(parts[!removed & !is_dot],
                        function(p) all.vars(p$term)))
  drop <- setdiff(rm_names, rest)
  if (!length(drop)) return(NULL)
  keep_dot <- setdiff(dot, drop)
  gone <- removed & vapply(parts, function(p) {
    is.name(p$term) && as.character(p$term) %in% drop
  }, NA)
  parts <- parts[!gone]
  is_dot <- is_dot[!gone]
  parts[[which(is_dot)]]$term <- if (length(keep_dot)) {
    call("(", Reduce(function(a, b) call("+", a, b),
                     lapply(keep_dot, as.name)))
  } else {
    1
  }
  out <- parts[[1L]]$term
  if (parts[[1L]]$sign == "-") out <- call("-", out)
  for (p in parts[-1L]) out <- call(p$sign, out, p$term)
  reformulas::RHSForm(f) <- out
  f
}

#' The family a model gets when neither the `family` argument nor a `+`
#' attachment names one.
#'
#' @noRd
default_family <- function() as_frmtmb_family(stats::gaussian())

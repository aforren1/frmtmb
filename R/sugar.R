# Small accessor methods: the conventional S3 surface that downstream
# packages (insight, performance, step, and friends) dispatch on.

#' Resolve one linear predictor by response / dpar name.
#'
#' @noRd
find_linpred <- function(object, resp = NULL, dpar = "mu") {
  hits <- Filter(function(lp) {
    lp[["dpar"]] == dpar && (is.null(resp) || lp[["resp"]] == resp)
  }, object$frame[["linpreds"]])
  if (!length(hits)) {
    frm_stop("No linear predictor for dpar '", dpar, "'",
             if (!is.null(resp)) paste0(" of response '", resp, "'") else "",
             call. = FALSE)
  }
  if (length(hits) > 1L) {
    frm_stop("Multiple responses have dpar '", dpar,
             "'; disambiguate with resp = ", call. = FALSE)
  }
  hits[[1L]]
}

#' Residual standard deviation
#'
#' Returns the estimated `sigma` distributional parameter on the
#' response scale when it is constant across observations
#' (intercept-only or fixed). When `sigma` is modeled with covariates
#' the scalar summary does not exist; the method warns and returns `NA`
#' (use `frm_linpred(dpar = "sigma")` for the per-observation values).
#' Families without a `sigma` parameter return 1, following glmmTMB.
#'
#' @param object A `frmtmb_fit`.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A scalar, or a named vector for multivariate fits.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#' # the residual SD, on the response scale
#' sigma(fit)
#' # which is what the standardized residuals divide by
#' max(abs(residuals(fit, type = "pearson")[, "Estimate"] -
#'           residuals(fit)[, "Estimate"] / sigma(fit)))
#'
#' # a poisson fit has no dispersion parameter, so sigma() is 1
#' dd$cnt <- rpois(100, exp(0.5 + 0.3 * dd$x))
#' sigma(frm(bf(cnt ~ x) + poisson(), data = dd))
#' @export
sigma.frmtmb_fit <- function(object, ...) {
  frm_check_dots(...)
  autocor_check_fit(object)
  out <- vapply(object$spec$responses, function(rsp) {
    if (!"sigma" %in% rsp$family[["dpars"]]) return(1)
    av <- object$frame[["aterm_values"]][[rsp$resp_name]]
    if (!is.null(av[["se"]]) && !isTRUE(av[["se_sigma"]])) {
      return(0)   # se() fixes the residual SD per observation
    }
    lp <- NULL
    for (l in object$frame[["linpreds"]]) {
      if (l$resp == rsp$resp_name && l$dpar == "sigma") lp <- l
    }
    if (is.null(lp)) return(1)
    if (!is.null(lp[["constant"]])) return(lp[["constant"]])
    if (ncol(lp[["X"]]) == 1L && identical(colnames(lp[["X"]]),
      "(Intercept)") &&
        is.null(lp[["Z"]])) {
      return(lp[["link"]]$linkinv(object$estimates[[lp[["par"]]]][lp[["idx"]]]))
    }
    frm_warning("sigma varies by observation; returning NA ",
                "(use frm_linpred(dpar = \"sigma\"))", call. = FALSE)
    NA_real_
  }, numeric(1))
  if (length(out) == 1L) unname(out) else out
}

#' @export
terms.frmtmb_fit <- function(x, resp = NULL, dpar = "mu", ...) {
  frm_check_dots(...)
  find_linpred(x, resp, dpar)$terms
}

#' @export
model.matrix.frmtmb_fit <- function(object, resp = NULL, dpar = "mu",
                                    ...) {
  frm_check_dots(...)
  # insight 1.5.4 (.get_predicted_ci_modelmatrix()) turns a model.matrix()
  # refusal into NA standard errors with a warning only when the error
  # inherits from "simpleError"; any other class escapes as "argument is
  # of length zero". The class goes after frmtmb_error, so the frmtmb
  # contract is unchanged.
  tryCatch(find_linpred(object, resp, dpar)$X, frmtmb_error = function(e) {
    at <- match("frmtmb_error", class(e))
    class(e) <- append(class(e), "simpleError", after = at)
    frm_stop(e)
  })
}

#' @export
weights.frmtmb_fit <- function(object, resp = NULL, ...) {
  frm_check_dots(...)
  rn <- if (is.null(resp)) names(object$frame[["y"]])[1L] else resp
  w <- object$frame[["aterm_values"]][[rn]][["weights"]]
  if (is.null(w)) rep(1, object$frame[["n_obs"]]) else w
}

#' @export
na.action.frmtmb_fit <- function(object, ...) {
  frm_check_dots(...)
  object$frame[["na_action"]]
}

#' @export
deviance.frmtmb_fit <- function(object, ...) {
  frm_check_dots(...)
  -2 * as.numeric(logLik(object))
}

#' @export
extractAIC.frmtmb_fit <- function(fit, scale = 0, k = 2, ...) {
  frm_check_dots(...)
  # step() reads this before it calls drop1()
  ic_prior_refusal("extractAIC()", list(fit))
  ll <- logLik(fit)
  edf <- as.vector(loglik_df(fit))
  c(edf, -2 * as.numeric(ll) + k * edf)
}

#' Number of levels per random-effect grouping factor
#'
#' @param object A `frmtmb_fit`.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return brms's named list, one integer per grouping factor, or `NULL`
#'   for a fit with no grouping factor. Smooth, Gaussian-process, CAR
#'   and SPDE blocks are random-effect blocks here and are not grouping
#'   factors in brms, so they are excluded; their parameters are in
#'   [VarCorr()] and [confint_varcorr()].
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100),
#'                  g = factor(rep(1:10, 10)),
#'                  h = factor(rep(1:4, each = 25)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g) + (1 | h)) + gaussian(), data = dd)
#'
#' # one count per distinct grouping factor
#' ngrps(fit)
#' # the count that decides whether a variance component is trustworthy,
#' # and the unit influence() deletes when given `groups`
#' ngrps(fit)[["h"]]
#' @export
ngrps <- function(object, ...) UseMethod("ngrps")

#' @rdname ngrps
#' @exportS3Method brms::ngrps
#' @rawNamespace S3method(lme4::ngrps,frmtmb_fit)
#' @export
ngrps.frmtmb_fit <- function(object, ...) {
  require_fit_packages(object)
  frm_check_dots(...)
  # brms counts the levels of a GROUPING FACTOR. A smooth, a Gaussian
  # process, a CAR or an SPDE block is a random-effect block here and is
  # not a grouping factor there, which is why the gp() fixture used to
  # report a group of one level that brms has no entry for at all.
  bks <- Filter(function(bk) {
    !cs_is_field(bk)
  }, by_merged_blocks(object$frame[["re_blocks"]]))
  if (!length(bks)) return(NULL)
  ng <- vapply(bks, `[[`, 0L, "n_levels")
  names(ng) <- vapply(bks, `[[`, "", "group_name")
  as.list(ng[!duplicated(names(ng))])
}

#' Priors used in a fit
#'
#' On draws from `frmtmb.sample::frm_sample()` this reports the priors
#' the sampler applied, which on the formula interface includes the brms
#' default
#' priors it chose (see the Default priors section of that
#' function).
#'
#' @param object A `frmtmb_fit`, or a `frmtmb_draws` from
#'   `frmtmb.sample::frm_sample()`.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return The `frmtmb_priorlist` the fit was penalized with, or that
#'   the sampler used, or (invisibly) `NULL` when there were none.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#'
#' # what was actually applied, after set_prior() was matched to the
#' # coefficients of this design
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd,
#'            prior = set_prior("normal(0, 1)", class = "b") +
#'                     set_prior("exponential(1)", class = "sd"))
#' prior_summary(fit)
#'
#' # a plain maximum-likelihood fit reports that it had none
#' prior_summary(frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd))
#' @export
prior_summary <- function(object, ...) UseMethod("prior_summary")

#' @rdname prior_summary
#' @exportS3Method rstantools::prior_summary
#' @export
prior_summary.frmtmb_fit <- function(object, ...) {
  frm_check_dots(...)
  if (is.null(object$prior)) {
    cat("No priors were set (plain maximum likelihood).\n")
    return(invisible(NULL))
  }
  object$prior
}

#' Refit a model to a new response
#'
#' Reuses the assembled design (no formula parsing, no frame assembly)
#' and warm-starts the optimizer at the previous estimates, so a refit
#' costs one re-tape plus the optimization. This is the engine for
#' parametric bootstrap: simulate responses with [simulate()], refit to
#' each.
#'
#' A model with a `gp()` term, exact or approximate, costs more. Without
#' `start`, the refit reads the field again at its optimum, as [frm()]
#' does on a cold call, because a new response can move the field to
#' another maximum. On simulated `bf(y ~ gp(x), sigma ~ z)` refits this
#' took 2.0 to 3.7 times as long, and on `gp(x, k = 12)` 1.5 to 2.1
#' times. A `start` turns the reading off.
#'
#' @param object A `frmtmb_fit` for a univariate model.
#' @param newresp Replacement response: a vector of the original length,
#'   or a matrix of the original dimensions for matrix responses. A
#'   `bernoulli()` response is given as the two values the data held,
#'   which are coded as the fit coded them, or as its 0/1 codes, which
#'   is what [simulate()] returns. The values are read first, as
#'   `residuals(newdata = )` and brms read a new response; a vector of 0
#'   and 1 that is not the fit's values is the codes. A vector that reads
#'   both ways with different results (all 1s on a fit coded 1 and 2) is
#'   refused: give the values as a factor with the fit's levels, or the
#'   codes as a logical. [frm_bootstrap()] passes its draws as codes.
#' @param start Optional named start list (as in [frm()]); when given it
#'   replaces the warm start.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A new `frmtmb_fit`.
#' @details A family's data built from the response
#'   (`frmtmb_family(aterm_data = )`) is built again from `newresp`. The
#'   family then reads the fit's own values of it, so it keeps what the
#'   fit fixed: a `cox()` baseline keeps the fit's knots.
#'
#'   A refit does not repeat the warning [frm()] gives when a
#'   nonlinear model's likelihood is flat at the optimum along a
#'   combination of its parameters' coefficients. The design, and so the
#'   flat direction, is the original fit's, which already warned; a
#'   parametric bootstrap would otherwise warn once per replicate. The
#'   refit's standard errors along that direction are as unusable as
#'   the original's.
#' @name refit
#' @aliases refit
NULL

#' @examples
#' set.seed(2)
#' dd <- data.frame(x = rnorm(80), g = factor(rep(1:8, 10)))
#' dd$y <- rnorm(80, 1 + 0.5 * dd$x + rnorm(8, 0, 0.5)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' # refit to a simulated response (the parametric-bootstrap step)
#' ysim <- simulate(fit, nsim = 1, re_formula = NA)[[1]]
#' rf <- refit(fit, ysim)
#' fixef(rf)
#' @rdname refit
#' @exportS3Method lme4::refit
#' @export
refit.frmtmb_fit <- function(object, newresp, start = NULL, ...) {
  frm_check_dots(...)
  frame <- object$frame
  if (length(frame[["y"]]) != 1L) {
    frm_stop("refit() supports univariate models", call. = FALSE)
  }
  y0 <- frame[["y"]][[1L]]
  if (is.matrix(y0)) {
    newresp <- as.matrix(newresp)
    if (!identical(dim(newresp), dim(y0))) {
      frm_stop("newresp must be a ", nrow(y0), " x ", ncol(y0), " matrix",
               call. = FALSE)
    }
    # the frame's copy of the response too, which the data handed to
    # marginaleffects are built from (me_modeldata()); it held the old
    # response after a refit
    nm <- deparse1(object$spec$responses[[1L]]$resp_expr)
    df <- frame[["data_frame"]]
    if (!is.null(df) && is.matrix(df[[nm]]) &&
          identical(dim(df[[nm]]), dim(newresp))) {
      m <- newresp
      dimnames(m) <- dimnames(df[[nm]])
      df[[nm]] <- m
      frame[["data_frame"]] <- df
    }
  } else {
    if (is.data.frame(newresp)) newresp <- newresp[[1L]]
    # a factor states values and a logical states codes, whatever the
    # numbers would read as (refit_bernoulli_codes())
    kind <- if (is.factor(newresp)) "values" else if (is.logical(newresp)) {
      "codes"
    }
    newresp <- as.vector(newresp)
    if (length(newresp) != length(y0)) {
      frm_stop("newresp must have length ", length(y0), call. = FALSE)
    }
    if (anyNA(newresp)) {
      # the fitted rows are complete by construction (na.action ran at
      # the fit, and an mi() response's gaps are parameters), so an NA
      # here would reach the density as a missing observation
      frm_stop("refit(): newresp has ", sum(is.na(newresp)), " NA ",
               "value(s); it replaces the response of the fitted rows, ",
               "which are complete. Give every row a value",
               call. = FALSE)
    }
    lv <- object$spec$responses[[1L]]$family[["bin_levels"]]
    if (!is.null(lv)) newresp <- refit_bernoulli_codes(newresp, lv, kind)
  }
  frame[["y"]][[1L]] <- newresp
  # Family data built from the response (frmtmb_family(aterm_data =)),
  # such as a Cox baseline's bases at the observed times, must follow
  # the new response, or the refit reads the old times' rows. The family
  # gets the fit's addition terms, which still hold what it built at the
  # fit, so it can keep the model's structure (the knots) fixed.
  rs <- frame[["spec"]]$responses[[1L]]
  if (is.function(rs$family[["aterm_data"]])) {
    av <- frame[["aterm_values"]][[rs$resp_name]]
    new <- rs$family[["aterm_data"]](newresp, av)
    av[names(new)] <- new
    frame[["aterm_values"]][[rs$resp_name]] <- av
  }
  fit_assembled(object$spec, frame, object$bform, object$call,
                REML = object$REML, start = start,
                control = object$control %||% frmtmb_control(),
                se = FALSE, lower = object$lower, upper = object$upper,
                prior = object$prior,
                quadrature = isTRUE(object$quadrature),
                importance = object$importance$draws %||% 0L,
                template = if (is.null(start)) object$estimates,
                data2 = object$data2 %||% list(),
                # an exact gp() is read again at the refit's optimum, as
                # in a cold fit: without it a refit to a new response
                # stopped up to 6.63 nats below the cold fit
                gp_relin = is.null(start))
}

#' A bernoulli `newresp` on the 0/1 codes the fit stores. It holds the
#' response's own two values, which are coded as the fit coded them, as
#' `residuals(newdata = )` and brms 2.23.0 read a new response; or else
#' the codes 0 and 1, which [simulate()] returns. On a fit whose values
#' are 1 and 2 the number 1 is a value (a failure): read as a code when
#' every entry was 0 or 1, it was a success in one vector and a failure
#' in the next. A vector that both readings take, with different
#' results, is always constant there, and is refused. `kind` is how the
#' caller said which it is: `"values"` (a factor), `"codes"` (a logical,
#' and the bootstrap's draws).
#'
#' @noRd
refit_bernoulli_codes <- function(newresp, lv, kind = NULL) {
  is_code <- newresp %in% c(0, 1)
  is_value <- as.character(newresp) %in% lv
  if (identical(kind, "codes") && all(is_code)) {
    return(as.numeric(newresp))
  }
  if (identical(kind, "values") || (all(is_value) && !all(is_code))) {
    return(bernoulli_code(newresp, lv, what = "refit(): newresp"))
  }
  if (all(is_value) && all(is_code)) {
    as_value <- bernoulli_code(newresp, lv, what = "refit(): newresp")
    if (identical(as_value, as.numeric(newresp))) return(as_value)
    frm_stop("refit(): a bernoulli newresp of '",
             paste(unique(newresp), collapse = "', '"),
             "' reads two ways on this fit, which codes ",
             paste0("'", lv, "' as ", seq_along(lv) - 1L,
                    collapse = " and "),
             ": as the response's values or as the 0/1 codes. Give the ",
             "values as a factor with the fit's levels, or the codes as ",
             "a logical (TRUE for 1)", call. = FALSE)
  }
  if (all(is_code)) return(as.numeric(newresp))
  bad <- !is_code & !is_value
  frm_stop("refit(): a bernoulli newresp holds the 0/1 codes, which ",
           "simulate() returns, or the response's own values, which the ",
           "fit codes ",
           paste0("'", lv, "' as ", seq_along(lv) - 1L, collapse = " and "),
           ". This newresp ",
           if (any(bad)) {
             paste0("holds ",
                    paste0("'", utils::head(unique(newresp[bad]), 3L), "'",
                           collapse = ", "), ", which is neither")
           } else {
             "mixes the codes with the values"
           }, call. = FALSE)
}

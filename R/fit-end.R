# Checks that need the finished fit.
#
# `family_finalize()` runs at frame assembly, before any parameter has a
# value, so a family that has to look at where the optimizer LANDED has
# had nowhere to do it. That gap is not cosmetic: a family whose
# likelihood is floored in some region of the parameter space converges
# there without a warning, `logLik()` reads `object$opt$objective`
# directly (R/methods-fit.R), and no extension can gate either that or
# `AIC()`. This is the hook that closes it.

#' Run every fit-end check on a finished `frmtmb_fit`.
#'
#' Called once from `fit_assembled()`, after `check_convergence()` and
#' before the object is returned, so a check sees the estimates, the
#' frame and the objective together.
#'
#' @noRd
fit_end_checks <- function(fit) {
  # Every check here runs AFTER frm() has done all the work, so a check
  # that throws must not take the fit with it. A third-party family's
  # hook is arbitrary code from outside this package, and even core's
  # own coverage report evaluates a nonlinear body to find its
  # arguments. A fit that finished is worth more than a diagnostic that
  # did not: the failure is reported and the fit is returned.
  tryCatch(ps_coverage_warning(fit), error = keep_missing(function(e) {
    frm_warning("The ps() knot-span coverage report failed after the fit ",
                "finished, so nothing was checked about it: ",
                conditionMessage(e),
                ". The fit itself is complete and unaffected", call. = FALSE)
  }))
  tryCatch(discrete_loglik_warning(fit), error = keep_missing(function(e) {
    frm_warning("The check of the discrete log-likelihood failed after the ",
                "fit finished, so nothing was checked about it: ",
                conditionMessage(e),
                ". The fit itself is complete and unaffected", call. = FALSE)
  }))
  for (resp in fit$spec$responses) {
    fc <- resp$family[["post"]][["fit_check"]]
    if (!is.function(fc)) next
    fam_nm <- resp$family[["family"]]
    # A family's own verdict on where its fit landed (a threshold no row
    # places, an unidentified disc intercept or coi, a degenerate
    # mixture component) records the parameters it names (se_explain()),
    # whose standard-error warning is then not raised; the others keep
    # theirs. The verdict is a record of the certificate (cert_signal()),
    # since it takes the place of those warnings and of the flat test.
    tryCatch(fc(fit, resp$resp_name), error = function(e) {
      frm_warning("The '", fam_nm, "' family's post$fit_check hook failed ",
                  "after the fit finished, so whatever it checks was not ",
                  "checked: ", conditionMessage(e),
                  ". The fit itself is complete and unaffected",
                  call. = FALSE)
    })
  }
  invisible(NULL)
}

#' Does the fit-end standard-error check of this fit wait for the first
#' standard-error use (`se_check_at_fit()`)? Read during
#' `fit_end_checks()`, which runs before `se_check()`: no covariance is
#' cached, and the check is neither skipped nor made to stop.
#'
#' @noRd
fit_se_waits <- function(fit) {
  act <- fit$control$check_se %||% "warning"
  is.environment(fit$cache) && !act %in% c("ignore", "stop") &&
    is.null(fit$cache$sdr) && is.null(fit$cache$se_fit_an) &&
    length(fit$opt$par) > 0L
}

#' Leave a fit-end check that reads the covariance to the first
#' standard-error use, for a fit whose standard-error check waits
#' (`fit_se_waits()`): at the fit there is no covariance to read, and
#' building one there costs 1.31 to 1.36 times an ordinal mixture's fit.
#' `fun(fit, resp, ...)` runs once, after the
#' deferred standard-error report (`fit_end_deferred_checks()`).
#'
#' @noRd
fit_end_defer <- function(fit, fun, resp, ...) {
  fit$cache$fit_end_deferred <- c(fit$cache$fit_end_deferred,
                                  list(list(fun = fun, resp = resp,
                                            args = list(...))))
  invisible(NULL)
}

#' Run the fit-end checks `fit_end_defer()` left, once. Called from
#' `se_deferred_report()`, so a check's warning reaches the caller of the
#' first standard-error use, under the same rule as that report.
#'
#' @noRd
fit_end_deferred_checks <- function(fit) {
  pend <- if (is.environment(fit$cache)) fit$cache$fit_end_deferred
  if (!length(pend)) return(invisible(NULL))
  fit$cache$fit_end_deferred <- NULL
  for (p in pend) {
    # what it says joins the certificate (fit_cert()), as the deferred
    # standard-error report's does: an ordinal mixture's degenerate
    # verdict found here left fit_cert() at "certified"
    withCallingHandlers(
      tryCatch(do.call(p$fun, c(list(fit, p$resp), p$args)),
               error = function(e) {
        frm_warning("A fit-end check left to the first standard-error ",
                    "use failed, so whatever it checks was not checked: ",
                    conditionMessage(e), ". The fit itself is unaffected",
                    call. = FALSE)
      }),
      frmtmb_cert = function(cnd) {
        fit$cache$cert_late <- c(fit$cache$cert_late, cnd$cert$reasons)
      })
  }
  invisible(NULL)
}

#' A warning for a fit of discrete responses with a log-likelihood above 0.
#'
#' A probability mass is at most 1, so that value cannot be a likelihood. It
#' marks a density that lost its digits (`beta_binomial()` read +94208 at code
#' 0 before its density was rewritten) or a custom family that dropped a
#' constant. It is one-sided: a value below 0 can be just as wrong, so this does
#' not vouch for a fit. Under a prior the check reads `logLik()`, the
#' maximized value less the log prior, which is a mass again. REML integrates
#' over a flat prior, so its value is not a mass and is not checked.
#'
#' @noRd
discrete_loglik_warning <- function(fit) {
  if (isTRUE(fit$REML)) return(invisible(NULL))
  # the family first: it is free, and most fits stop here
  types <- vapply(fit$spec$responses, function(resp) {
    as.character(resp$family[["type"]] %||% "")[1L]
  }, "")
  if (!all(types == "discrete")) return(invisible(NULL))
  lp <- fit_log_prior(fit)
  # outside REML no prior reads an integrated component today; if one
  # does, there is no mass to check
  if (!is.null(attr(lp, "inner"))) return(invisible(NULL))
  ll <- -fit$opt$objective - lp
  if (length(ll) != 1L || !is.finite(ll)) return(invisible(NULL))
  # a sum of near-zero log masses can pass 0 by its rounding
  if (ll <= 1e-8 * max(1, fit$frame[["n_obs"]])) return(invisible(NULL))
  frm_warning(
    "The log-likelihood is ", format(ll, digits = 7), ", above 0, but every ",
    "response is discrete and a probability mass is at most 1. The density ",
    "has lost its digits at these estimates, or a custom family has dropped ",
    "a constant. Do not read this fit",
    call. = FALSE, class = "frmtmb_discrete_loglik")
  invisible(NULL)
}

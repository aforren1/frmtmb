# S3 accessor and print methods for frmtmb_fit.

#' Template-shaped Estimate / Std. Error lists. as.list(sdreport) fills the
#' full parameter template regardless of map or REML, which keeps indexing
#' by lp$idx valid; mapped-out entries get SE = NA.
#'
#' @noRd
par_est_se <- function(fit, vcov = NULL) {
  est <- fit$estimates
  if (!is.null(vcov)) {
    # a supplied covariance (vcov_cluster(), say) replaces the SEs of
    # the outer parameters only; the inner ones have none to replace
    rv <- resolve_vcov_arg(fit, vcov, "summary")
    om <- outer_par_map(fit)
    se <- lapply(est, function(v) rep(NA_real_, length(v)))
    sd_all <- sqrt(pmax(0, diag(rv$V)))
    for (cp in unique(om$comp)) {
      i <- om$comp == cp
      pos <- seq_along(est[[cp]])
      if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
        pos <- setdiff(pos, fit$frame[["betad_fixed_idx"]])
      }
      se[[cp]][pos] <- sd_all[i]
    }
    return(list(est = est, se = se))
  }
  # A degenerate fit (no free outer parameters, no random effects) gives
  # sdreport an empty summary, and as.list() has no rows to reshape
  degenerate <- !length(fit$opt$par) && !length(fit$obj$env$random)
  se <- if (degenerate) {
    lapply(est, function(v) rep(NA_real_, length(v)))
  } else {
    sdr <- sdr_of(fit)
    # a random effect of a block whose sd the Hessian lost has a variance
    # below zero by rounding, and TMB's sqrt() says "NaNs produced"; the
    # SE warning already named that block. Where the check measured the
    # outer covariance again (`cov_fixed_prop`), sdreport()'s own inverse
    # behind these is not the one read, and the coefficients' come from
    # the joint covariance (par_se_beta_joint()). Elsewhere the words name
    # nothing, and the warning below says it
    muffled <- new.env(parent = emptyenv())
    withCallingHandlers(
      as.list(sdr, what = "Std. Error"),
      warning = function(w) {
        if (identical(conditionMessage(w), "NaNs produced")) {
          muffled$any <- TRUE
          invokeRestart("muffleWarning")
        }
      })
  }
  if (!degenerate) se$beta <- par_se_beta_joint(fit, se$beta)
  # a NaN that summary() still shows with nothing lost is said once, as
  # vcov() says it: the "NaNs produced" above was muffled
  if (!degenerate && (isTRUE(muffled$any) || !is.null(sdr$cov_fixed_prop)) &&
        !length(sdr$se_lost) &&
        any(is.nan(unlist(se[setdiff(names(se), "b")])))) {
    warn_nonfinite_cov(fit$cache, fit)
  }
  if (length(fit$frame[["betad_fixed_idx"]])) {
    se$betad[fit$frame[["betad_fixed_idx"]]] <- NA_real_
  }
  list(est = est, se = se)
}

#' The coefficients' standard errors of a REML or profile fit from the
#' joint covariance vcov() reads (joint_cov_whole()), where sdreport()'s
#' `diag.cov.random` is not it: the standard-error check repaired the
#' covariance, or sdr_unwhiten() found no factor and left the variances
#' of the whitened coordinates in it. On a degree-5 raw polynomial with
#' `(1 + x1 | g)` whose correlation ran to its boundary, summary() gave
#' x1 a standard error of 0.029 and a z value of 4752, where vcov() and
#' GLS at the estimates give 372. `se` is
#' returned unchanged elsewhere.
#'
#' @noRd
par_se_beta_joint <- function(fit, se) {
  if (!needs_jp(fit) || !length(se)) return(se)
  # sdr_joint_of(): a centered fit fills `joint_root` at its first
  # reader, so `bare` must not hang on the call order
  sdr <- sdr_joint_of(fit)
  bare <- !is.null(fit$beta_whiten) && is.null(sdr$joint_root)
  if (!bare && is.null(joint_cov_held(fit))) return(se)
  jw <- joint_cov_whole(fit)
  rn <- rownames(sdr$jointPrecision)
  jb <- which(rn == "beta")
  if (length(jb) != length(se)) return(se)
  v <- diag(as.matrix(jw$V[jb, jb, drop = FALSE]))
  v[jb %in% jw$jc$lost_pos | jc_coef_lost(jw$jc, jb) | is.na(v) |
      v < 0] <- NaN
  sqrt(v)
}

#' The text of the ` Links:` line for one or more responses, or `""`
#' when no family has a link to name.
#'
#' A reader looks at a coefficient table and has to know which scale
#' the numbers are on. The family name settled that only while every
#' family had one link; it now does not. A multivariate fit prefixes
#' each response, because its families need not agree.
#'
#' @noRd
family_links_str <- function(responses, fit = NULL) {
  s <- vapply(responses, function(r) {
    family_link_str(r$family, shown = lp_shown_dpars(fit, r))
  }, "")
  # filter BEFORE the prefix: prefixing first makes a family with
  # nothing to say into the non-empty string "y: "
  keep <- nzchar(s)
  if (length(s) > 1L) s <- paste0(names(responses), ": ", s)
  s <- s[keep]
  if (!length(s)) "" else paste(s, collapse = "; ")
}

#' Print that text under the `Family:` line, wrapped.
#'
#' Wrapped because a mixture names every component's every dpar: two
#' gaussian-ish components run to 106 characters on one line, and a
#' third component is worse. Unwrapped, the terminal breaks it wherever
#' the width happens to land, in the middle of a name. `strwrap()`
#' breaks it between entries instead and indents the continuations
#' under the first one.
#'
#' @noRd
cat_family_links <- function(responses) {
  txt <- if (is.character(responses)) responses else {
    family_links_str(responses)
  }
  if (!nzchar(txt)) return(invisible(NULL))
  w <- max(40L, getOption("width", 80L))
  # break BETWEEN entries and never inside one. strwrap() splits on any
  # space, which puts "nu2" at the end of a line and "= logm1" at the
  # start of the next; a reader then cannot see which dpar that is.
  parts <- strsplit(txt, "; ", fixed = TRUE)[[1L]]
  parts <- paste0(parts, c(rep(";", length(parts) - 1L), ""))
  out <- character(0)
  cur <- " Links:"
  for (p in parts) {
    cand <- paste(cur, p)
    if (nchar(cand) > w && !identical(cur, " Links:")) {
      out <- c(out, cur)
      cur <- paste("       ", p)
    } else {
      cur <- cand
    }
  }
  cat(c(out, cur), sep = "\n")
  cat("\n")
  invisible(NULL)
}

#' The brms arguments the point-estimate accessors cannot answer.
#'
#' Named rather than reported as unknown, for the reason
#' `fitted_no_draws` gives: each of these is a REAL argument of the
#' `brmsfit` method of the same generic, so "there is no such argument"
#' sends the caller looking for a typo that is not there. Every one of
#' them was accepted in silence before the dots were refused.
#'
#' @noRd
brms_draws_summary_args <- c(
  summary = paste("brms summarizes posterior draws; this is one",
                  "estimate, so the return value is already what",
                  "`summary = TRUE` would produce. Draw from the fit",
                  "with frmtmb.sample::frm_sample() for the posterior"),
  robust = paste("a median and MAD over draws need draws.",
                 "frmtmb.sample's posterior_summary() takes robust"),
  probs = paste("quantiles over draws need draws. For an interval",
                "around a coefficient here use confint()"),
  pars = paste("brms's `pars` filters parameter names with a regular",
               "expression. Subset the returned value instead;",
               "variables() lists the names this package uses")
)

#' The brms arguments the two print methods and summary() cannot honor.
#'
#' @noRd
brms_print_args <- c(
  digits = paste("not implemented here yet. brms's print() takes it",
                 "and this one does not; summary(object) returns the",
                 "coefficient table, which round() accepts"),
  short = paste("brms's short display has no counterpart here.",
                "print() already prints the short form")
)

#' @noRd
brms_summary_args <- c(
  mc_se = paste("Monte Carlo standard errors describe a sampler, and",
                "a maximum likelihood fit has none"),
  # brms 2.23.0's summary() has no `waic` either and drops it into its
  # dots in silence; old brms printed WAIC there, so a ported call asks
  # for something it would not get in either package
  waic = paste("WAIC averages the pointwise likelihood over posterior",
               "draws, and a maximum likelihood fit has none (brms",
               "2.24.0's summary() has no `waic` either, and ignores it).",
               "The summary already prints AIC and BIC, the maximum",
               "likelihood comparison; for WAIC, sample first:",
               "waic(frmtmb.sample::frm_sample(fit))")
)

#' Old brms printed WAIC under `summary(waic = TRUE)`, so a ported call
#' asks for a number that a maximum-likelihood summary does not have and
#' that brms 2.23.0 drops in silence. `waic = FALSE` asks for nothing,
#' and is accepted.
#'
#' @noRd
summary_refuse_waic <- function(waic) {
  check_flag(waic, "waic")
  if (waic) {
    frm_stop("summary() cannot honor `waic`: ",
             brms_summary_args[["waic"]], call. = FALSE)
  }
  invisible(NULL)
}

# brms's print() of a fit IS its summary, and the two used to disagree
# here: print() showed the estimates alone while summary() showed the
# table. One renderer, so a section can only be added once.
#' @export
print.frmtmb_fit <- function(x, ...) {
  require_structure_packages(x)
  frm_check_dots(..., .unsupported = brms_print_args)
  require_fitted(x, "print()")
  print(summary(x))
  invisible(x)
}

#' Is this linear predictor a distributional parameter its family holds
#' at a default the user did not write, and that brms shows nowhere?
#' Every ordinal family's `disc` at 1 is one (`ord_family_tail()`). Its
#' coefficient is mapped and stays in the objective; the output a fit
#' prints (Links, Fixed dpar, `fixef(flatten = TRUE)`, `coef()`, the
#' summary's coefficient blocks) leaves it out, as brms's does. A value
#' other than the family's own default was written by the user and
#' shows.
#'
#' @noRd
lp_hidden_fixed <- function(fit, lp) {
  if (is.null(lp[["constant"]])) return(FALSE)
  fam <- fit$spec$responses[[lp[["resp"]]]]$family
  dp <- lp[["dpar"]]
  if (!dp %in% (fam[["hidden_fixed_dpars"]] %||% character(0))) {
    return(FALSE)
  }
  isTRUE(lp[["constant"]] == fam[["fixed_dpars"]][[dp]])
}

#' The hidden-by-default dpars of one response that a fit models, so
#' that its Links line names them.
#'
#' @noRd
lp_shown_dpars <- function(fit, rspec) {
  hid <- rspec$family[["hidden_fixed_dpars"]] %||% character(0)
  if (is.null(fit) || !length(hid)) return(character(0))
  out <- character(0)
  for (lp in fit$frame[["linpreds"]]) {
    if (identical(lp[["resp"]], rspec$resp_name) && lp[["dpar"]] %in% hid &&
          !lp_hidden_fixed(fit, lp)) {
      out <- c(out, lp[["dpar"]])
    }
  }
  out
}

#' The name a linear predictor's coefficient block gets in output. A
#' multivariate fit needs the response in the key to stay unambiguous;
#' a univariate fit shows the dpar alone.
#'
#' @noRd
coef_block_key <- function(fit, lp) {
  if (length(fit$spec$responses) > 1) {
    paste(lp[["resp"]], lp[["dpar"]], sep = "_")
  } else {
    lp[["dpar"]]
  }
}

# `vcov` takes a covariance over the whole outer parameter vector -
# vcov_cluster(full = TRUE), or a function of the fit returning one -
# and reports its standard errors in the coefficient table, with a t
# reference when the matrix carries degrees of freedom. Documented on
# the vcov_cluster() page; the variance components keep the
# model-based standard errors either way.
#' @export
summary.frmtmb_fit <- function(object, priors = FALSE, prob = 0.95,
                               robust = FALSE, mc_se = FALSE, ...,
                               vcov = NULL, waic = FALSE) {
  frm_check_dots(..., .unsupported = c(brms_summary_args,
                                       brms_draws_summary_args["pars"]))
  summary_refuse_waic(waic)
  mo_check_fit(object)
  autocor_check_fit(object)
  check_flag(priors, "priors")
  check_flag(robust, "robust")
  check_flag(mc_se, "mc_se")
  if (robust) {
    frm_stop("summary() cannot honor robust = TRUE: brms's robust summary ",
             "is the median and MAD of the draws, and a maximum-likelihood ",
             "fit has no draws. Sample with frmtmb.sample::frm_sample() and ",
             "summarize the draws for that", call. = FALSE)
  }
  if (mc_se) {
    frm_stop("summary() cannot honor mc_se = TRUE: ",
             brms_summary_args[["mc_se"]], call. = FALSE)
  }
  if (!is.numeric(prob) || length(prob) != 1L || is.na(prob) ||
      prob <= 0 || prob >= 1) {
    frm_stop("`prob` must be one probability strictly between 0 and 1, ",
             "not ", arg_desc(prob), call. = FALSE)
  }
  rdf <- NULL
  if (!is.null(vcov)) {
    # resolve once: `vcov` may be a function of the fit
    rv <- resolve_vcov_arg(object, vcov, "summary")
    vcov <- rv$V
    rdf <- rv$df
  }
  ps <- par_est_se(object, vcov)
  dens <- fit_prior_density(object)
  pen <- if (dens) logLik_penalized(object)
  coefs <- list()
  for (lp in object$frame[["linpreds"]]) {
    if (lp_hidden_fixed(object, lp)) next
    est <- ps$est[[lp[["par"]]]][lp[["idx"]]]
    se <- ps$se[[lp[["par"]]]][lp[["idx"]]]
    z <- est / se
    cm <- if (is.null(rdf)) {
      cbind(Estimate = est, `Std. Error` = se, `z value` = z,
            `Pr(>|z|)` = 2 * stats::pnorm(-abs(z)))
    } else {
      cbind(Estimate = est, `Std. Error` = se, `t value` = z,
            `Pr(>|t|)` = 2 * stats::pt(-abs(z), rdf))
    }
    rownames(cm) <- colnames(lp[["X"]])
    coefs[[coef_block_key(object, lp)]] <- cm
  }
  structure(
    list(call = object$call, family = family(object),
         # family(object) is the SINGLE family and is empty for a
         # multivariate fit, so the links are rendered here off the
         # responses, the way print.frmtmb_fit() does. Reading
         # x$family for them printed no Links line at all on the one
         # kind of fit whose families need not agree.
         links = family_links_str(object$spec$responses, object),
         formula = formula(object), nobs = stats::nobs(object),
         formulas = if (inherits(object$bform, "frmtmb_mvformula")) {
           lapply(object$bform$forms, `[[`, "formula")
         },
         ngrps = ngrps(object),
         formula_lines = summary_formula_lines(object),
         data_name = summary_data_name(object),
         group = names(ngrps(object) %||% list()),
         # the (MAP) marker says the fit was penalized by a prior, which
         # is the one thing "ML" would otherwise hide; a prior of bounds
         # alone penalizes nothing
         algorithm = paste0(if (object$REML) "REML" else "ML",
                            if (dens) " (MAP)"),
         prob = prob,
         # under a prior with a density the criteria are refused, and
         # the summary says what the fit maximized instead
         loglik = tryCatch(logLik(object),
                           frmtmb_loglik_inner_prior = function(e) NA_real_),
         log_prior = if (dens) attr(pen, "log_prior"),
         # what the fit maximized, printed where logLik() has no answer
         loglik_penalized = if (dens) as.numeric(pen),
         AIC = if (dens) NA_real_ else stats::AIC(object),
         BIC = if (dens) NA_real_ else stats::BIC(object),
         REML = object$REML,
         importance = object$importance,
         # brms's slots. `fixed` and `random` are what a ported script
         # indexes; the frmtmb slots below them are unchanged.
         fixed = summary_fixed_frame(object, ps, rdf, prob),
         spec_pars = summary_spec_frame(object, prob),
         cor_pars = summary_cor_pars_frame(object, prob),
         random = summary_random_list(object, prob),
         gp = summary_gp_frame(object, prob),
         mo = summary_mo_frame(object, prob),
         # the FLAG is stored beside the value: a plain ML fit has no
         # priors, and a summary asked for them still says so rather
         # than dropping the section
         priors = priors,
         # prior_summary() says "no priors" by printing, which belongs
         # to the summary's own Priors section and not to the middle of
         # a summary() call
         prior = if (priors) {
           utils::capture.output(p <- prior_summary(object))
           p
         } else NULL,
         coefficients = coefs, varcor = varcorr_matrices(object),
         rescor = rescor_matrix(object),
         # brms's meanme_, sdme_ and corme__ variables, which its own
         # summary leaves out; here they are the only report of them
         me = me_hyper_table(object, prob),
         # R-side residual correlation, on the natural scale with the
         # same delta-method interval confint_varcorr() reports
         autocor = local({
           tr <- ac_report_rows(object)
           if (is.null(tr)) NULL else {
             z <- stats::qnorm(0.975)
             m <- cbind(
               Estimate = varcorr_untrans(tr$type, tr$est_t, tr$lo, tr$hi),
               `2.5 %` = varcorr_untrans(tr$type, tr$est_t - z * tr$se_t,
                                         tr$lo, tr$hi),
               `97.5 %` = varcorr_untrans(tr$type, tr$est_t + z * tr$se_t,
                                          tr$lo, tr$hi))
             rownames(m) <- if (length(unique(tr$block)) > 1L) {
               paste(tr$block, tr$term)
             } else tr$term
             attr(m, "label") <- tr$block[1L]
             m
           }
         }),
         smooth_edf = smooth_edf(object),
         # why a standard error is NaN, so the table does not show a
         # bare NaN (se_check())
         se_lost = local({
           lost <- tryCatch(sdr_of(object)$se_lost, error = keep_missing(NULL))
           if (length(lost)) se_lost_clauses(object, lost)
         }),
         extras = local({
           ex <- list()
           for (nm in object$frame[["extra_names"]] %||% character(0)) {
             # an empty block (sum-to-zero thresholds, one per vector)
             # has no row to report
             if (!length(ps$est[[nm]])) next
             cm <- cbind(Estimate = ps$est[[nm]],
                         `Std. Error` = ps$se[[nm]])
             rownames(cm) <- paste0(nm, "_", seq_len(nrow(cm)))
             ex[[nm]] <- cm
           }
           ex
         }),
         fixed_dpars = local({
           fx <- Filter(function(lp) {
             !is.null(lp[["constant"]]) && !lp_hidden_fixed(object, lp)
           }, object$frame[["linpreds"]])
           stats::setNames(vapply(fx, function(lp) {
             # mixing proportions that are all held are held as logs
             # (mixture_fixed_weights())
             held <- grepl("^theta[0-9]+$", lp[["dpar"]]) &&
               mixture_no_reference(brms_lp_family(object, lp))
             if (held) exp(lp[["constant"]]) else lp[["constant"]]
           }, numeric(1)),
                           vapply(fx, function(lp) {
                             coef_block_key(object, lp)
                           }, character(1)))
         }),
         # last, so that a standard-error check that waited for this
         # summary has said its verdict (fit_cert())
         cert = cert_line(fit_cert(object))),
    class = "summary.frmtmb_fit"
  )
}

#' The lines brms's `summary()` prints after `Formula:`
#' (`print.brmsformula()`): each response's formula, then its
#' distributional and nonlinear parameter formulas, then its fixed
#' parameters as `nu = 3` or `sigma1 = sigma2`. The `Formula:` line
#' used to show the response formula alone, so `sigma ~ z` was nowhere
#' in the print. A response's own line ends in a space, as brms's does.
#'
#' @noRd
summary_formula_lines <- function(object) {
  bfo <- object$bform
  if (is.null(bfo)) return(NULL)
  forms <- if (inherits(bfo, "frmtmb_mvformula")) bfo$forms else list(bfo)
  unlist(lapply(forms, function(f) {
    fix <- vapply(f$pfix %||% list(), function(v) {
      if (is.numeric(v)) format(round(v, 2)) else paste(as.character(v),
                                                        collapse = " ")
    }, "")
    c(paste0(deparse1(f$formula), " "),
      vapply(f$pforms %||% list(), deparse1, ""),
      vapply(f$nlforms %||% list(), deparse1, ""),
      if (length(fix)) paste(names(fix), "=", fix))
  }), use.names = FALSE)
}

#' Print the `Formula:` block of a summary, indented as brms indents it.
#'
#' @noRd
cat_formula_lines <- function(x) {
  fl <- x$formula_lines
  if (length(fl)) {
    cat("Formula: ", paste(fl, collapse = "\n         "), "\n", sep = "")
    return(invisible(NULL))
  }
  mv_forms <- x$formulas %||% list()
  if (length(mv_forms) > 1L) {
    cat("Formula: ", paste(vapply(mv_forms, deparse1, ""),
                           collapse = " \n         "), " \n", sep = "")
  } else {
    cat("Formula:", deparse1(x$formula), "\n")
  }
  invisible(NULL)
}

#' The name brms prints on its `Data:` line: the expression the fit was
#' given, not the frame itself.
#'
#' @noRd
summary_data_name <- function(object) {
  dn <- attr(object[["data"]], "data_name")
  if (!is.null(dn)) return(dn)
  d <- object$call[["data"]]
  data_name_of(d, d)
}

#' The `data_name` frmtmb records for the data argument `expr`, whose
#' value is `value`: brms's spelling of a name or a call, cut at 50
#' characters. A value with no spelling, a data frame passed through
#' `do.call()`, gets a descriptor of the value, `<data.frame: 300 x 4>`
#' (`<tibble: ...>`, `<data.table: ...>` for those classes), where brms
#' deparses the whole frame and cuts the result. Deparsing would cost
#' time in proportion to the rows, the descriptor does not; it used to
#' record nothing, and the summary's `Data:` line was empty.
#'
#' @noRd
data_name_of <- function(expr, value) {
  if (is.name(expr) || is.call(expr)) {
    return(substr(deparse1(expr), 1L, 50L))
  }
  if (is.null(value)) return("")
  cls <- class(value)[1L]
  if (identical(cls, "tbl_df")) cls <- "tibble"
  d <- dim(value)
  if (length(d) == 2L) {
    return(sprintf("<%s: %d x %d>", cls, d[1L], d[2L]))
  }
  sprintf("<%s>", cls)
}

#' The two interval column names brms writes at coverage `prob`.
#'
#' @noRd
brms_ci_cols <- function(prob) {
  p <- format(prob * 100, trim = TRUE, scientific = FALSE,
              drop0trailing = TRUE)
  c(paste0("l-", p, "% CI"), paste0("u-", p, "% CI"))
}

#' brms's `$fixed`: the population-level coefficients, brms's four
#' columns first, then the Wald test this package reports and brms has
#' no counterpart for (brms puts `Rhat`, `Bulk_ESS` and `Tail_ESS`
#' there, and those describe a sampler).
#'
#' @noRd
summary_fixed_frame <- function(object, ps, rdf, prob) {
  se_flush_deferred(object)
  rows <- brms_fixef_rows(object)
  est <- unname(brms_fixef_values(object, rows))
  se <- rep(NA_real_, length(rows$names))
  co <- !is.na(rows$idx)
  se[co] <- par_est_se_flat(ps, object)[rows$idx[co]]
  if (any(!co)) {
    # an ordinal fit's thresholds: their standard error is the delta
    # method of brms_fixef_extra_vcov(), which is model-based. A
    # `vcov` argument replaces the COEFFICIENT errors above and has no
    # threshold block to replace, so those rows keep the model-based
    # error rather than being dropped from the table.
    Vx <- tryCatch(suppressWarnings(brms_fixef_extra_vcov(object, rows)),
                   error = keep_missing(NULL))
    if (!is.null(Vx)) {
      # at a stop short of the maximum the covariance need not be positive
      # definite, and a threshold, a combination of parameters, can come
      # out below zero where each parameter's own variance does not
      v <- diag(Vx)[!co]
      neg <- (v < 0) %in% TRUE
      v[neg] <- NaN
      se[!co] <- sqrt(v)
      if (any(neg)) warn_nonfinite_cov(object$cache, object)
    }
  }
  z <- est / se
  q <- if (is.null(rdf)) stats::qnorm(1 - (1 - prob) / 2) else {
    stats::qt(1 - (1 - prob) / 2, rdf)
  }
  out <- data.frame(Estimate = est, `Est.Error` = se,
                    lo = est - q * se, hi = est + q * se,
                    stat = z,
                    p = if (is.null(rdf)) 2 * stats::pnorm(-abs(z)) else {
                      2 * stats::pt(-abs(z), rdf)
                    },
                    check.names = FALSE)
  names(out) <- c("Estimate", "Est.Error", brms_ci_cols(prob),
                  if (is.null(rdf)) c("z value", "Pr(>|z|)") else {
                    c("t value", "Pr(>|t|)")
                  })
  rownames(out) <- rows$names
  out
}

#' Standard errors of the estimated coefficients in
#' `brms_coef_table()` order.
#'
#' @noRd
par_est_se_flat <- function(ps, object) {
  bd <- ps$se[["betad"]]
  if (length(fx <- object$frame[["betad_fixed_idx"]])) bd <- bd[-fx]
  unname(c(ps$se[["beta"]], bd))
}

#' brms's `$spec_pars`: a distributional parameter nobody wrote a
#' formula for, on its own natural scale.
#'
#' The interval is the coefficient's Wald interval mapped through the
#' link inverse, so it cannot leave the parameter's range; the standard
#' error is the delta method on the same map. brms reports the posterior
#' quantiles, which are inside the range for the same reason.
#'
#' @noRd
summary_spec_frame <- function(object, prob) {
  se_flush_deferred(object)
  tab <- brms_coef_table(object)
  inv <- attr(tab, "linkinv")
  smp <- attr(tab, "simplex")
  in_smp <- unlist(lapply(smp, `[[`, "pos"))
  keep <- setdiff(which(tab$natural), in_smp)
  # vcov_estimated() is the covariance over exactly the coefficients
  # fixef_estimated() returns, in its order, under every estimation
  # mode. vcov(full = TRUE) is the OUTER covariance: under REML and
  # profile it has no fixed-effect rows, and reading it by position put
  # an NA-named standard error on sigma and stopped summary() on every
  # such fit.
  V <- tryCatch(suppressWarnings(vcov_estimated(object)),
                error = keep_missing(NULL))
  cf <- fixef_estimated(object)
  se_in <- if (is.null(V) || nrow(V) != length(cf)) {
    rep(NA_real_, length(cf))
  } else {
    unname(sqrt(diag(V)))
  }
  q <- stats::qnorm(1 - (1 - prob) / 2)
  est <- err <- lo <- hi <- numeric(0)
  nm <- character(0)
  # an equated dpar (sigma1 = "sigma2") gets its target's row, as brms
  # lists both
  nr <- brms_natural_rows(object, tab, keep)
  for (j in seq_along(nr$row)) {
    i <- nr$row[j]
    f <- inv[[i]]
    e0 <- f(cf[i])
    h <- 1e-5 * max(1, abs(cf[i]))
    d <- (f(cf[i] + h) - f(cf[i] - h)) / (2 * h)
    est <- c(est, e0)
    err <- c(err, abs(d) * se_in[i])
    lo <- c(lo, f(cf[i] - q * se_in[i]))
    hi <- c(hi, f(cf[i] + q * se_in[i]))
    nm <- c(nm, nr$name[j])
  }
  # the distance between equidistant ordinal thresholds, which brms
  # lists here beside the distributional parameters
  dl <- ord_delta_info(object)
  pc <- if (length(dl)) {
    tryCatch(suppressWarnings(hyp_par_cov(object)), error = keep_missing(NULL))
  }
  for (d in dl) {
    r <- object$estimates[[d$comp]][d$idx]
    p <- if (!is.null(pc)) which(pc$comp == d$comp)[d$idx]
    se_r <- if (length(p) == 1L && !is.na(p)) {
      G <- matrix(0, 1L, length(pc$comp))
      G[1L, p] <- 1
      sqrt(as.numeric(hyp_prop_var(pc, G)))
    } else NA_real_
    est <- c(est, d$value(r))
    # d(delta)/d(internal) is delta itself on the log scale, 1 otherwise
    err <- c(err, if (identical(d$value, exp)) exp(r) * se_r else se_r)
    lo <- c(lo, d$value(r - q * se_r))
    hi <- c(hi, d$value(r + q * se_r))
    nm <- c(nm, d$name)
  }
  for (s in smp %||% list()) {
    p <- s$to_simplex(cf[s$pos])
    sv <- summary_simplex_se(s, cf[s$pos],
                             if (!is.null(V) && nrow(V) == length(cf)) {
                               V[s$pos, s$pos, drop = FALSE]
                             })
    for (k in seq_along(s$names)) {
      lk <- stats::qlogis(p[1L, k])
      est <- c(est, p[1L, k])
      err <- c(err, sv$se[k])
      lo <- c(lo, stats::plogis(lk - q * sv$se_logit[k]))
      hi <- c(hi, stats::plogis(lk + q * sv$se_logit[k]))
      nm <- c(nm, s$names[k])
    }
  }
  # a logistic-normal fit's correlations, which brms lists here as
  # lncor(b,c)
  ln <- lncor_summary_rows(object, q)
  if (!is.null(ln)) {
    est <- c(est, ln$est)
    err <- c(err, ln$err)
    lo <- c(lo, ln$lo)
    hi <- c(hi, ln$hi)
    nm <- c(nm, ln$nm)
  }
  if (!length(nm)) return(summary_empty_block(prob))
  out <- data.frame(Estimate = est, `Est.Error` = err, lo = lo, hi = hi,
                    check.names = FALSE)
  names(out) <- c("Estimate", "Est.Error", brms_ci_cols(prob))
  rownames(out) <- nm
  out
}

#' The standard errors of a simplex's probabilities (mixture weights),
#' by the delta method on the map from its coefficients, and of their
#' log odds, whose Wald interval mapped back stays inside `(0, 1)`: the
#' interval `fitted(dpar = "theta1")` gives. `V` is the coefficients'
#' covariance, `NULL` when the fit has none.
#'
#' @noRd
summary_simplex_se <- function(s, x0, V) {
  K <- length(s$names)
  if (is.null(V)) return(list(se = rep(NA_real_, K),
                              se_logit = rep(NA_real_, K)))
  p <- s$to_simplex(x0)[1L, ]
  J <- matrix(vapply(seq_along(x0), function(j) {
    h <- 1e-5 * max(1, abs(x0[j]))
    e <- replace(numeric(length(x0)), j, h)
    (s$to_simplex(x0 + e)[1L, ] - s$to_simplex(x0 - e)[1L, ]) / (2 * h)
  }, numeric(K)), K)
  Jl <- J / (p * (1 - p))
  list(se = sqrt(pmax(rowSums((J %*% V) * J), 0)),
       se_logit = sqrt(pmax(rowSums((Jl %*% V) * Jl), 0)))
}

#' brms's `$cor_pars`: the residual correlation structure's own
#' parameters, on their natural scale under brms's names.
#'
#' @noRd
summary_cor_pars_frame <- function(object, prob) {
  tr <- ac_report_rows(object)
  if (is.null(tr)) return(summary_empty_block(prob))
  summary_nat_frame(tr, prob, tr$term)
}

#' One natural-scale table from transformed-scale rows: the estimate,
#' its delta-method standard error, and the transformed-scale Wald
#' interval mapped back.
#'
#' @noRd
summary_nat_frame <- function(tr, prob, rn) {
  q <- stats::qnorm(1 - (1 - prob) / 2)
  est <- varcorr_untrans(tr$type, tr$est_t, tr$lo, tr$hi)
  out <- data.frame(
    Estimate = est,
    `Est.Error` = varcorr_nat_deriv(tr$type, tr$est_t) * tr$se_t,
    lo = varcorr_untrans(tr$type, tr$est_t - q * tr$se_t, tr$lo, tr$hi),
    hi = varcorr_untrans(tr$type, tr$est_t + q * tr$se_t, tr$lo, tr$hi),
    check.names = FALSE)
  names(out) <- c("Estimate", "Est.Error", brms_ci_cols(prob))
  rownames(out) <- rn
  out
}

#' Derivative of `varcorr_untrans()` at the transformed estimate, for
#' the delta-method standard error on the natural scale.
#'
#' @noRd
varcorr_nat_deriv <- function(type, v) {
  p <- 1 / (1 + exp(-v))
  ifelse(type %in% c("raw", "clamped"), 1,
         ifelse(type == "cor", 1 - tanh(v)^2,
                ifelse(type == "prop", p * (1 - p), exp(v))))
}

#' brms's `$random`: one data frame per GROUPING FACTOR, with
#' `sd(<term>)` and `cor(<t1>,<t2>)` rows under brms's term names.
#'
#' `varcorr_trans_rows()` returns the random-effect blocks followed by
#' the residual correlation rows, which belong in `$cor_pars`; the tail
#' is dropped by count rather than by label, because a block label and
#' an autocorrelation label are both user text and could collide.
#'
#' @noRd
summary_random_list <- function(object, prob) {
  bks <- object$frame[["re_blocks"]]
  # brms gives NULL, not an empty list, when there is nothing here; a
  # ported script writes `if (is.null(s$random))` and `list()` is not
  # NULL
  if (!length(bks)) return(NULL)
  tr <- tryCatch(suppressWarnings(varcorr_trans_rows(object)),
                 error = keep_missing(NULL))
  if (is.null(tr)) return(NULL)
  acr <- autocor_trans_rows(object)
  if (!is.null(acr)) tr <- utils::head(tr, nrow(tr) - nrow(acr))
  out <- list()
  for (bk in bks) {
    if (cs_is_field(bk)) {
      next
    }
    rows <- which(tr$block == bk[["term_label"]])
    if (!length(rows)) next
    tn <- brms_re_rnames(object, bk)
    lab <- character(length(rows))
    isd <- tr$type[rows] == "sd"
    lab[isd] <- paste0("sd(", tn[seq_len(sum(isd))], ")")
    if (any(!isd)) {
      pairs <- which(lower.tri(diag(bk[["dim"]])), arr.ind = TRUE)
      lab[!isd] <- paste0("cor(", tn[pairs[, 2]], ",", tn[pairs[, 1]], ")")
    }
    g <- brms_group_name(bk)
    df <- summary_nat_frame(tr[rows, , drop = FALSE], prob, lab)
    out[[g]] <- if (is.null(out[[g]])) df else rbind(out[[g]], df)
  }
  # brms lists a group's standard deviations before its correlations
  # (summary.brmsfit() reads sd_ then cor_ in variables() order), so a
  # group of several blocks, one per by-level of gr(g, by = f) among
  # them, is not block by block
  out <- lapply(out, function(df) {
    df[order(!startsWith(rownames(df), "sd(")), , drop = FALSE]
  })
  if (!length(out)) NULL else out
}

#' brms's "Monotonic Simplex Parameters": every `mo()` simplex's
#' weights, under the row names brms's summary gives them
#' (`moincome1[1]`, `sigma_moincome1[1]`), with the delta-method
#' standard error from the outer covariance and a Wald interval held
#' inside `[0, 1]`. The `zeta` rows of `confint()` and `vcov()` are the
#' coordinates of the fit's chart (`mo_simplex()`), which have no
#' reading of their own. `NULL` without `mo()` terms.
#'
#' A weight at a face of the simplex (below `mo_face_tol`) gets `NA`
#' for its standard error and interval, and the frame's `face`
#' attribute names it. The fit's chart folds there (`w_j = u_j^2` at
#' `u_j = 0`), so the delta method gives exactly 0 and printed the
#' interval `[0, 0]`, where brms reports a posterior interval such as
#' (0.01, 0.81). A weight within
#' `mo_face_tol` of 1 is treated the same way: the simplex is then at a
#' vertex, the weight is 1 minus weights at 0, and its delta-method
#' error is as degenerate (about 2e-4 and an interval of about `[1, 1]`
#' on `ls ~ mo(income) * age`).
#'
#' @noRd
summary_mo_frame <- function(object, prob, terms = mo_frame_terms(object)) {
  if (!length(terms)) return(NULL)
  om <- outer_par_map(object)
  V <- tryCatch(suppressWarnings(sdr_of(object)$cov.fixed),
                error = keep_missing(NULL))
  q <- stats::qnorm(1 - (1 - prob) / 2)
  # one category has no weight; two have one, fixed at 1, which brms
  # reports with an error of 0 and the interval [1, 1]
  terms <- Filter(function(tm) tm$D >= 1L, terms)
  if (!length(terms)) return(NULL)
  out <- lapply(terms, function(tm) {
    z <- as.numeric(object$estimates[[tm$zeta]])
    w <- mo_simplex(z)
    if (tm$D == 1L) {
      return(data.frame(Estimate = 1, `Est.Error` = 0, lo = 1, hi = 1,
                        face = FALSE,
                        row.names = sub("^simo_", "", tm$names),
                        check.names = FALSE))
    }
    pos <- which(om$comp == tm$zeta)
    se <- rep(NA_real_, tm$D)
    if (!is.null(V) && length(pos) == length(z) && nrow(V) >= max(pos)) {
      J <- RTMB::MakeTape(function(x) mo_simplex(x), z)$jacobian(z)
      Vz <- V[pos, pos, drop = FALSE]
      se <- sqrt(pmax(0, diag(J %*% Vz %*% t(J))))
    }
    # a weight at 1 is the complement of weights at 0: a vertex
    face <- w < mo_face_tol | w > 1 - mo_face_tol
    se[face] <- NA_real_
    data.frame(Estimate = w, `Est.Error` = se,
               lo = pmax(0, w - q * se), hi = pmin(1, w + q * se),
               face = face,
               row.names = sub("^simo_", "", tm$names),
               check.names = FALSE)
  })
  out <- do.call(rbind, out)
  face <- rownames(out)[out$face]
  # the draws' names of the same rows (simo_..., sbhaz[k])
  face_full <- unlist(lapply(terms, `[[`, "names"))[out$face]
  out$face <- NULL
  names(out) <- c("Estimate", "Est.Error", brms_ci_cols(prob))
  attr(out, "face") <- face
  attr(out, "face_full") <- face_full
  out
}

#' brms's `$gp`: each Gaussian process's standard deviation and length
#' scale, under brms's names `sdgp(<prefix>gp<vars>)` and
#' `lscale(<prefix>gp<vars>)`.
#'
#' The summary had a printer for this section and nothing that filled
#' it, so a `gp()` fit's two hyperparameters appeared in no summary at
#' all. brms reports the length scale on its RESCALED inputs, the
#' coordinates divided by their largest pairwise distance (`gp(scale =
#' TRUE)`, its default), so that is the scale reported here too: the
#' approximate `gp(k = )` is estimated on those inputs already, and an
#' exact `gp()`, which is estimated in data units, is divided by the same
#' distance. The shift is a data constant on the log scale, so the
#' standard error is unchanged by it. [confint_varcorr()] keeps the
#' range in data units.
#'
#' @noRd
summary_gp_frame <- function(object, prob) {
  bks <- Filter(function(bk) bk[["covstruct"]] %in% c("gp", "hsgp"),
                object$frame[["re_blocks"]])
  if (!length(bks)) return(NULL)
  tr <- tryCatch(suppressWarnings(varcorr_trans_rows(object)),
                 error = keep_missing(NULL))
  if (is.null(tr)) return(NULL)
  out <- list()
  blocks <- object$frame[["re_blocks"]]
  # brms's order within a term: every sub-GP's sdgp, then the length
  # scales with the levels innermost (gp_brms_terms())
  for (e in gp_brms_terms(object)) {
    sd_rows <- list()
    ls_rows <- list()
    for (k in seq_along(e$blocks)) {
      bk <- blocks[[e$blocks[k]]]
      tb <- tr[tr$block == bk[["term_label"]], , drop = FALSE]
      if (!nrow(tb)) next
      # the range row is in data units; brms's lscale is on the inputs
      # its scale = TRUE divides by the largest distance between two
      # positions of this sub-GP's rows
      div <- if (identical(bk[["covstruct"]], "hsgp")) {
        bk[["gp_dmax"]] %||% 1
      } else {
        bk[["gp_lscale_div"]] %||% 1
      }
      rg <- which(tb$type == "range")
      tb$est_t[rg] <- tb$est_t[rg] - log(div)
      sd_rows[[k]] <- tb[tb$type == "sd", , drop = FALSE]
      for (d in seq_along(rg)) {
        ls_rows[[(d - 1L) * length(e$blocks) + k]] <- tb[rg[d], ,
                                                         drop = FALSE]
      }
    }
    tb <- do.call(rbind, c(sd_rows, ls_rows))
    if (is.null(tb) || !nrow(tb)) next
    lab <- c(paste0("sdgp(", sub("^sdgp_", "", e$sdgp), ")"),
             paste0("lscale(", sub("^lscale_", "", as.vector(e$lscale)),
                    ")"))
    if (length(lab) != nrow(tb)) next
    out[[length(out) + 1L]] <- summary_nat_frame(tb, prob, lab)
  }
  if (!length(out)) NULL else do.call(rbind, out)
}

#' The empty version of a brms summary block: brms gives a frame with
#' its own columns and no rows, not NULL, when a model has no
#' `spec_pars` or no `cor_pars` (measured: `$cor_pars` is a 0-row frame
#' on a plain gaussian fit). A
#' ported script reads `nrow()` on it.
#'
#' @noRd
summary_empty_block <- function(prob) {
  out <- data.frame(Estimate = numeric(0), `Est.Error` = numeric(0),
                    lo = numeric(0), hi = numeric(0), check.names = FALSE)
  names(out) <- c("Estimate", "Est.Error", brms_ci_cols(prob))
  out
}

#' Print one of brms's summary blocks, rounded as brms rounds it.
#'
#' @noRd
print_summary_block <- function(df, digits = 2) {
  d <- as.data.frame(df, check.names = FALSE)
  for (j in seq_along(d)) {
    if (is.numeric(d[[j]])) {
      d[[j]] <- if (grepl("^Pr[(]", names(d)[j])) {
        format.pval(d[[j]], digits = digits)
      } else {
        round(d[[j]], digits)
      }
    }
  }
  print(d)
  invisible(NULL)
}

#' @export
print.summary.frmtmb_fit <- function(x, ...) {
  frm_check_dots(..., .unsupported = brms_print_args)
  # a multivariate fit's family() is a list of families and its
  # formula() the first response's, so brms's MV(...) line and one
  # formula line per response are built here
  mv_forms <- x$formulas %||% list()
  if (length(mv_forms) > 1L) {
    cat(" Family: MV(", paste(vapply(x$family, `[[`, "", "family"),
                              collapse = ", "), ") \n", sep = "")
  } else {
    cat(" Family:", x$family[["family"]], "\n")
  }
  cat_family_links(x$links %||% family_link_str(x$family))
  cat_formula_lines(x)
  cat("   Data:", x$data_name,
      paste0("(Number of observations: ", x$nobs, ")"), "\n")
  if (is.null(x$log_prior)) {
    cat(" Method:", x$algorithm,
        "  logLik:", format(as.numeric(x$loglik), digits = 6),
        "  AIC:", format(x$AIC, digits = 6),
        "  BIC:", format(x$BIC, digits = 6), "\n")
  } else if (is.na(x$log_prior)) {
    # the prior is inside the integral (REML with a prior on the fixed
    # effects): no logLik() to print, and the reason instead of two NAs
    cat(" Method:", x$algorithm,
        "  logLik_penalized:", format(x$loglik_penalized, digits = 6), "\n",
        "  logLik: none, as the prior on the fixed effects is inside the",
        "REML integral\n")
  } else {
    # AIC and BIC are refused under a prior with a density; the log
    # prior is what separates logLik from the maximized value
    cat(" Method:", x$algorithm,
        "  logLik:", format(as.numeric(x$loglik), digits = 6),
        "  log prior:", format(x$log_prior, digits = 6), "\n")
  }
  if (!is.null(x$importance)) {
    cat(imp_report_line(x$importance), "\n")
  }
  if (!is.null(x$cert)) cat("  Certificate:", x$cert, "\n")
  if (length(x$random)) {
    cat("\nMultilevel Hyperparameters:\n")
    for (g in names(x$random)) {
      # $random is keyed by brms's group name and ngrps() by frmtmb's,
      # which differ where brms's renaming rewrites one; an unmatched
      # key reports the count as unknown rather than printing nothing
      n_g <- x$ngrps[[g]] %||% NA_integer_
      cat("~", g, " (Number of levels: ", n_g, ") \n", sep = "")
      print_summary_block(x$random[[g]])
    }
  }
  # an empty block is a 0-row frame now, brms's shape, so the test
  # is on the rows and not on NULL
  if (NROW(x$cor_pars)) {
    cat("\nCorrelation Structures:\n")
    print_summary_block(x$cor_pars)
  }
  if (!is.null(x$smooth_edf)) {
    cat("\nSmoothing Spline Hyperparameters (edf of the penalized part):\n")
    print(round(x$smooth_edf, 2))
  }
  if (NROW(x[["gp"]])) {
    cat("\nGaussian Process Hyperparameters:\n")
    print_summary_block(x[["gp"]])
  }
  cat("\nRegression Coefficients:\n")
  print_summary_block(x$fixed)
  if (NROW(x[["mo"]])) {
    cat("\nMonotonic Simplex Parameters:\n")
    print_summary_block(x[["mo"]])
    face <- attr(x[["mo"]], "face")
    if (length(face)) {
      cat(strwrap(paste0(
        "A weight at 0 or 1 (", paste(face, collapse = ", "), ") is on ",
        "the boundary of the simplex, where the delta method has no ",
        "standard error or interval to give; frmtmb.sample's ",
        "frm_sample() gives a posterior one."),
        width = max(40L, getOption("width", 80L)) - 2L), sep = "\n")
    }
  }
  if (NROW(x$spec_pars)) {
    cat("\nFurther Distributional Parameters:\n")
    print_summary_block(x$spec_pars)
  }
  for (i in seq_along(x$fixed_dpars)) {
    cat("\nFixed dpar: ", names(x$fixed_dpars)[i], " = ",
        x$fixed_dpars[i], "\n", sep = "")
  }
  if (!is.null(x$rescor)) {
    cat("\nResidual correlation:\n")
    print(signif(x$rescor, 4))
  }
  if (NROW(x[["me"]])) {
    cat("\nNoise-free Terms (me()):\n")
    print_summary_block(x[["me"]])
  }
  if (length(x[["se_lost"]])) {
    cat("\nParameters without a standard error (NaN wherever shown):\n")
    w <- max(40L, getOption("width", 80L)) - 4L
    for (s in x[["se_lost"]]) {
      cat(paste0("  ", strwrap(s, width = w, exdent = 2L)), sep = "\n")
    }
  }
  if (isTRUE(x$priors)) {
    cat("\nPriors:\n")
    if (is.null(x$prior)) {
      cat("No priors were set (plain maximum likelihood).\n")
    } else {
      print(x$prior)
    }
  }
  invisible(x)
}

#' Estimated outer parameters: profiled betas (control profile = TRUE)
#' leave opt$par but are still estimated and must count toward df. So do
#' the betas REML integrates out: lme4's REML logLik counts them, and an
#' AIC without them is short of lme4's by twice their number.
#'
#' @noRd
n_outer_est <- function(object) {
  n <- length(object$opt$par)
  if (isTRUE(object$control$profile) || isTRUE(object$REML)) {
    n <- n + length(object$frame[["par_template"]][["beta"]])
  }
  n
}

#' The degrees of freedom of a fit's log-likelihood.
#'
#' Under `refcat = NA` (categorical(), multinomial(), dirichlet()) the
#' likelihood is that of the same model with a reference category: a
#' common shift of every category's predictor leaves it unchanged, so
#' the extra parameters are flat directions, not degrees of freedom.
#' The count is the reference model's. `frm()` assembles that model's
#' frame from the same data (`refcat_first_outer()`) and stores its
#' parameter count, so nothing here assembles a frame or evaluates the
#' formula again. Where the reference model is not
#' the same model, because a category has a formula of its own and so
#' the shift is only partly free, or the fit is multivariate, the df is
#' `NA` with the reason as attribute `df_why`, and `anova()` and
#' `drop1()` refuse with it. Every other fit keeps `n_outer_est()`,
#' less the coefficient of each `mo()` term on one value
#' (`mo_const_df()`) and the shift that every `theta<k>` of a
#' `mixture(refcat = NA)` shares (`mixture_shift_df()`).
#'
#' @noRd
loglik_df <- function(object) {
  n <- n_outer_est(object) - mo_const_df(object) - mixture_shift_df(object)
  fams <- lapply(object$spec$responses, `[[`, "family")
  na_ref <- vapply(fams, function(f) is.function(f[["refcat_first"]]), NA)
  if (!any(na_ref)) return(n)
  ref <- object$frame[["refcat_first_outer"]]
  if (!is.null(ref[["lens"]])) {
    return(as.integer(n - (frame_n_outer(object$frame, object) -
                             frame_n_outer(ref, object))))
  }
  structure(NA_integer_, df_why = ref[["why"]] %||% paste0(
    "under refcat = NA the category predictors are determined only up ",
    "to a common shift, and this fit carries no count of the ",
    "reference-category model to read its degrees of freedom from. ",
    "Refit with frm(), or with a reference category, which has the same ",
    "log-likelihood"))
}

#' The estimated coefficients of `mo()` terms on one value. Such a term
#' is 0 on every row, so its coefficient cannot change the likelihood:
#' it is not a degree of freedom, as `lm()` does not count a column it
#' aliases (`lm(y ~ z)` has df 3 where the fit counted 4). The
#' population-level coefficients are in the count under REML too
#' (`n_outer_est()`), so each such coefficient comes off it.
#'
#' @noRd
mo_const_df <- function(object) {
  length(interop_mo_const(object))
}

#' Whether every component of a mixture has a `theta<k>` of its own. A
#' family an extension builds, such as frmtmb.latent's `lca()`, has a
#' `mix` that names no reference and holds one all the same.
#'
#' @noRd
mixture_no_reference <- function(fam) {
  isTRUE(is.na(fam[["mix"]][["ref"]]))
}

#' The dimension of the common shift of a `mixture(refcat = NA)`.
#'
#' One vector added to every `theta<k>` predictor leaves the weights
#' unchanged, so the vectors that every theta design can make are flat
#' directions, not degrees of freedom: the dimension of the intersection
#' of the designs' column spaces. A `mo()` column is left out, as its
#' values follow a simplex of its own in each formula.
#'
#' @noRd
mixture_shift_df <- function(object) {
  sum(vapply(object$spec$responses, function(rs) {
    if (!mixture_no_reference(rs[["family"]])) return(0L)
    mix <- rs[["family"]][["mix"]]
    lps <- lapply(paste0("theta", seq_len(mix[["K"]])), function(dp) {
      object$frame[["linpreds"]][[linpred_key(rs[["resp_name"]], dp)]]
    })
    # held proportions, and a nonlinear body, have no design to share
    fixed <- vapply(lps, function(lp) {
      is.null(lp[["X"]]) || !is.null(lp[["constant"]]) ||
        !is.null(lp[["nl_body"]])
    }, NA)
    if (any(fixed)) return(0L)
    Xs <- lapply(lps, function(lp) {
      X <- as.matrix(lp[["X"]])
      mo <- vapply(lp[["mo"]] %||% list(),
                   function(e) as.integer(e[["col"]]), 1L)
      X <- X[, setdiff(seq_len(ncol(X)), mo), drop = FALSE]
      sweep(X, 2L, pmax(sqrt(colSums(X^2)), .Machine$double.xmin), "/")
    })
    p <- vapply(Xs, ncol, 1L)
    if (any(p == 0L)) return(0L)
    M <- do.call(rbind, lapply(seq_along(Xs)[-1L], function(k) {
      do.call(cbind, lapply(seq_along(Xs), function(j) {
        if (j == 1L) Xs[[1L]] else if (j == k) -Xs[[k]] else 0 * Xs[[j]]
      }))
    }))
    as.integer(sum(p) - qr(M)$rank)
  }, 1L))
}

#' Whether the directions a fit lost are the common shift of its
#' `mixture(refcat = NA)` and no others: `n_null` of them, over the
#' parameters at `lost` of the outer map, which are all theta<k>
#' coefficients. The weights, and so the response, do not move along it.
#'
#' @noRd
mixture_shift_only <- function(fit, map, lost, n_null) {
  n <- mixture_shift_df(fit)
  if (n == 0L || n_null != n) return(FALSE)
  th <- unlist(lapply(fit$spec$responses, function(rs) {
    if (!mixture_no_reference(rs[["family"]])) return(NULL)
    mix <- rs[["family"]][["mix"]]
    lapply(paste0("theta", seq_len(mix[["K"]])), function(dp) {
      lp <- fit$frame[["linpreds"]][[linpred_key(rs[["resp_name"]], dp)]]
      outer_index_of(lp, map$comp, fit$frame)
    })
  }))
  all(lost %in% th)
}

#' The parameter count of a `refcat = NA` model's reference twin, for
#' `loglik_df()`, from the data `frm()` was given. `NULL` for a model
#' without such a family; otherwise either the twin frame's template
#' lengths (`lens`, `nfix`) or the reason there is no count (`why`).
#' `predvar_map` and `refit_na_action` are the refit channel's
#' (`refit_channel()`), passed to `assemble_frame()` as for the refit.
#'
#' @noRd
refcat_first_outer <- function(spec, bform, data, na.action, data2,
                               drop_unused_levels, predvar_map = NULL,
                               refit_na_action = NULL) {
  fams <- lapply(spec$responses, `[[`, "family")
  na_ref <- vapply(fams, function(f) is.function(f[["refcat_first"]]), NA)
  if (!any(na_ref)) return(NULL)
  why <- paste0("under refcat = NA the category predictors are ",
                "determined only up to a common shift, so the parameters ",
                "are not all degrees of freedom")
  if (length(spec$responses) > 1L) {
    return(list(why = paste0(
      why, ", and the reference-category model they count as is built ",
      "for a univariate fit only. Refit with a reference category, which ",
      "has the same log-likelihood")))
  }
  fam <- fams[na_ref][[1L]]
  own <- intersect(names(bform[["pforms"]] %||% list()),
                   fam[["primary_dpars"]])
  if (length(own)) {
    return(list(why = paste0(
      why, ", and with a formula of its own on ",
      paste(own, collapse = ", "), " the shift is only partly free, so ",
      "the count is not the reference model's. Refit with a reference ",
      "category to compare models")))
  }
  bf2 <- bform
  bf2$family <- fam[["refcat_first"]]()
  fr2 <- tryCatch(
    assemble_frame(parse_spec(bf2), data, na.action = na.action,
                   data2 = data2,
                   drop_unused_levels = drop_unused_levels,
                   predvar_map = predvar_map,
                   refit_na_action = refit_na_action),
    frmtmb_error = function(e) e)
  if (inherits(fr2, "error")) {
    return(list(why = paste0(
      why, ", and the reference-category model could not be assembled ",
      "from the same data (", conditionMessage(fr2), "). Refit with a ",
      "reference category, which has the same log-likelihood")))
  }
  list(lens = lengths(fr2[["par_template"]]),
       nfix = length(fr2[["betad_fixed_idx"]]))
}

#' The outer parameters a frame holds, counted as `n_outer_est()`
#' counts them (which no longer depends on `object`'s REML and profile
#' settings).
#' `frame` is a frame or the `lens`/`nfix` record of
#' `refcat_first_outer()`.
#'
#' @noRd
frame_n_outer <- function(frame, object) {
  lens <- frame[["lens"]] %||% lengths(frame[["par_template"]])
  nfix <- frame[["nfix"]] %||% length(frame[["betad_fixed_idx"]])
  # beta counts under REML as well, as n_outer_est() counts it
  inner <- c("b", "miss")
  sum(lens[setdiff(names(lens), inner)]) - nfix
}

#' Log-likelihood and penalized log-likelihood of a fit
#'
#' `logLik()` gives the log-likelihood of the data at the estimates.
#' `logLik_penalized()` gives the value that the optimizer maximized: the
#' log-likelihood plus the log prior term. For a fit with no prior, or
#' with a prior that only sets bounds, the two are equal.
#'
#' A prior (`frm(prior = )`) adds a log prior term to the objective, so
#' the fit is a maximum a posteriori (MAP) fit. `logLik()` subtracts that
#' term at the estimates from the maximized value. The result is the
#' log-likelihood at the MAP estimates: the data part of the log density,
#' which brms's `log_lik()` gives row by row. glmmTMB's `logLik()` with
#' `priors =` gives the penalized value, which is `logLik_penalized()`
#' here.
#'
#' @section The log prior term:
#' The term, attribute `log_prior` of `logLik_penalized()`, is exactly
#' what the optimizer adds. It is the sum of each prior's log density on
#' the scale that the optimizer moves, so it includes the log-Jacobian
#' of every map from that scale to the parameter the prior is about: the
#' log of a standard deviation (`sd`, `sigma` and other positive
#' parameters), a dpar's link, the chart of an autocorrelation
#' coefficient, the increments of ordinal thresholds, the chart of a
#' simplex (`simo` and other Dirichlet priors) and the Cholesky chart of
#' an `lkj()` prior. A prior with a bound has no truncation normalizer:
#' the bound is a box on the optimizer, not a change in the density.
#'
#' So the term is not brms's `lprior`. brms evaluates each density on the
#' constrained scale with no Jacobian, which Stan adds to `lp__`
#' separately, and divides a bounded prior by the probability inside its
#' bounds. For `normal(0, 1)` on an `sd` at the value `s`, the term here
#' is `dnorm(s, 0, 1, log = TRUE) + log(s)`; brms's `lprior` is
#' `dnorm(s, 0, 1, log = TRUE) + log(2)`. Only the term here is what
#' separates `logLik()` from `logLik_penalized()`.
#'
#' @section Random effects and REML:
#' With random effects, the objective is an integral over them: the
#' Laplace approximation, `quadrature = TRUE` or `importance =`. A prior
#' on a parameter outside the integral (a fixed effect, a standard
#' deviation, a correlation) is a constant in that integral, so the
#' split is exact. Under `REML = TRUE` the fixed effects are inside the
#' integral, so a prior on them (class `b`, `Intercept`, or an `nlpar`)
#' does not separate from it. Then `logLik()` stops with an error, and
#' `logLik_penalized()` still gives the maximized value.
#'
#' The `df` of a REML fit counts the fixed effects too, as lme4's REML
#' `logLik()` does, so `AIC()` and `BIC()` of the two agree.
#'
#' @section Information criteria:
#' The MAP estimates do not maximize the log-likelihood, and a parameter
#' that a prior shrinks is not a full degree of freedom. Thus, under a
#' prior with a density, `logLik()` has `df = NA`, with the reason in
#' attribute `df_why`. `AIC()`, `BIC()`, `extractAIC()` and so `step()`
#' stop with an error when they dispatch on such a fit, as
#' [anova()][anova.frmtmb_fit] and `drop1()` do. A call that reaches
#' stats's own methods with the df of `logLik()`, such as
#' `AIC(lm_fit, map_fit)`, `BIC(lm_fit, map_fit)` or
#' `AIC(logLik(map_fit))`, gets `NA` for that fit. A package that counts
#' the parameters itself is not covered: `insight::get_loglikelihood()`
#' replaces the `NA` with its own count, so `performance` can still give
#' an AIC for such a fit. Refit without the prior to compare models by
#' AIC.
#'
#' A prior that only sets bounds (`set_prior("", class = "sd", lb =
#' 0.1)`) adds no density, and these methods work. So does a `uniform()`
#' prior on a parameter that the optimizer moves on its own scale (a
#' coefficient of class `b` or `Intercept`, or an `nlpar`): its log
#' density is a constant inside its bounds, so the estimates maximize the
#' likelihood there, as under the bounds alone. A `uniform()` prior on a
#' standard deviation, a dpar on its natural scale or a correlation is
#' read through a log-Jacobian, which is not constant, so it is a
#' density like any other.
#'
#' @section The number of observations:
#' One fit can give two counts, and each reader takes one of them:
#'
#' * `nobs(fit)` is brms's count, the rows of the data. A `subset()`
#'   that leaves rows to no response and a missing response that `mi()`
#'   leaves unread do not lower it. `nobs(fit, resp = )` counts the rows
#'   of one response of a multivariate model. `insight::n_obs()` gives
#'   this count too.
#' * `attr(logLik(fit), "nobs")` counts the rows that keep a density in
#'   the likelihood: a row counts once if any response reads it.
#'   `BIC()`, `df.residual()` and the same-data check of
#'   [anova()][anova.frmtmb_fit] read this count.
#'
#' The two agree when every row of the data carries a response that the
#' likelihood reads. With two responses that both `subset()` rows 1 to
#' 72 of 80, `nobs()` is 80 and the `nobs` attribute is 72, so `BIC()`
#' takes `log(72)`.
#'
#' @param object A `frmtmb_fit`.
#' @param ... For `AIC()` and `BIC()`, more fitted models, as in
#'   [stats::AIC()]. Refused otherwise.
#' @param k The penalty per parameter, as in [stats::AIC()].
#' @return `logLik()`: an object of class `"logLik"` with attributes
#'   `df`, `nobs` and `REML`, and `df_why` when `df` is `NA`.
#'   `logLik_penalized()`: one number, with attribute `log_prior`, the
#'   log prior term at the estimates (see "The log prior term"). That is
#'   `0` with no prior, and `NA` when it does not separate from the
#'   integral (see "Random effects and REML"). `AIC()` and `BIC()`: as in
#'   [stats::AIC()].
#' @seealso [anova.frmtmb_fit()] for likelihood-ratio tests between
#'   maximum-likelihood fits.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(60), g = factor(rep(1:12, 5)))
#' dd$y <- 1 + 0.5 * dd$x + rnorm(12)[dd$g] + rnorm(60)
#' fit <- frm(y ~ x + (1 | g), data = dd,
#'            prior = set_prior("normal(0, 1)", class = "b"))
#' # the log-likelihood at the MAP estimates
#' logLik(fit)
#' # the value the fit maximized, and the log prior it holds
#' logLik_penalized(fit)
#' # an information criterion needs the maximum-likelihood fit
#' try(AIC(fit))
#' AIC(frm(y ~ x + (1 | g), data = dd))
#' @export
logLik_penalized <- function(object, ...) UseMethod("logLik_penalized")

#' @rdname logLik_penalized
#' @export
logLik_penalized.frmtmb_fit <- function(object, ...) {
  frm_check_dots(...)
  require_fitted(object, "logLik_penalized()")
  mo_check_fit(object)
  lp <- fit_log_prior(object)
  structure(-object$opt$objective,
            log_prior = if (is.null(attr(lp, "inner"))) as.vector(lp) else
              NA_real_)
}

#' The components of the parameter list that a fit integrates out.
#'
#' A profiled `beta` is not here: TMB's `profile` maximizes it in the
#' inner problem with no Laplace term, so a prior on it adds outside any
#' integral.
#'
#' @noRd
fit_integrated_comps <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  c(intersect(c("b", "miss"), names(tpl)),
    if (isTRUE(fit$REML)) "beta")
}

#' The resolved prior entries of a fit: the ones `fit_assembled()` built
#' the objective's prior term from and kept on the fit, or, for a fit
#' made without that slot, the prior resolved again against its frame.
#' An empty list for no prior.
#'
#' @noRd
fit_prior_entries <- function(fit) {
  if ("resolved_prior" %in% names(fit)) {
    return(fit[["resolved_prior"]] %||% list())
  }
  pr <- fit[["prior"]]
  if (is.null(pr) || !length(pr)) return(list())
  resolve_prior_input(list(frame = fit[["frame"]], spec = fit[["spec"]]),
                      pr)$entries
}

#' Is a resolved prior entry's contribution to the objective a constant
#' inside its support? A `uniform()` density read with no change of
#' variables is; every other density, and a uniform one read through a
#' log-Jacobian (an `sd`, a natural-scale dpar, ordinal thresholds, a
#' `trans` chart), varies with the parameter and moves the estimate.
#'
#' @noRd
prior_entry_constant <- function(e) {
  identical(e[["dist"]][["kind"]], "uniform") &&
    !isTRUE((e[["scale"]] %||% "") %in% c("sd", "natural", "ordthres"))
}

#' The log density of a fit's prior at its estimates: the term that the
#' prior added to the maximized objective. `0` for no prior and for a
#' prior that only sets bounds. `NA` with attribute `inner` (the
#' integrated components it reads) where the prior reads a component the
#' fit integrates: there the prior is inside the integral and no value
#' separates from it.
#'
#' @noRd
fit_log_prior <- function(fit) {
  ent <- fit_prior_entries(fit)
  if (!length(ent)) return(0)
  # a centered Intercept's prior reads the coefficients its offset names
  reads <- unique(unlist(lapply(ent, function(e) {
    c(e[["comp"]], e[["offset"]][["comp"]])
  })))
  inner <- intersect(reads, fit_integrated_comps(fit))
  if (length(inner)) return(structure(NA_real_, inner = inner))
  -as.numeric(neg_log_prior_fn(ent)(fit[["estimates"]]))
}

#' Refuse `logLik()` where the prior sits inside the integral.
#'
#' @noRd
loglik_inner_prior_refusal <- function(inner) {
  words <- c(beta = paste("the fixed effects (class b, Intercept or an",
                          "nlpar), which REML integrates"),
             b = "the group-level effects",
             miss = "the latent values of mi() and me()")
  frm_stop("logLik() subtracts the log prior from the value this fit ",
           "maximized, and here the two do not separate: the prior reads ",
           paste(words[inner], collapse = " and "), ", so it is inside ",
           "the integral the objective computes. logLik_penalized() gives ",
           "the maximized value. For the log-likelihood, refit without ",
           "that prior, or with REML = FALSE", call. = FALSE,
           class = "frmtmb_loglik_inner_prior")
}

#' Does the maximized value differ from `logLik()`? Then a printout of
#' the maximized value names it the penalized log-likelihood. A uniform
#' prior counts: it adds a constant, which moves no estimate but does
#' move the value.
#'
#' @noRd
fit_penalized <- function(fit) {
  lp <- fit_log_prior(fit)
  !isTRUE(lp == 0)
}

#' The `df_why` of `logLik()` under a prior with a density.
#'
#' @noRd
prior_df_why <- paste0(
  "the fit has a prior that adds its log density to the objective ",
  "(frm(prior = )), so its estimates maximize the log-likelihood plus the ",
  "log prior, and a parameter that the prior shrinks is not a full degree ",
  "of freedom. No information criterion or likelihood-ratio test reads ",
  "this logLik(); refit without the prior, or use logLik_penalized() for ",
  "the maximized value")

#' Refuse an information criterion on fits whose objective holds a prior
#' density. `fits` are the criterion's arguments, in order, so the
#' message numbers the model as the call does.
#'
#' @noRd
ic_prior_refusal <- function(what, fits) {
  dens <- which(vapply(fits, function(f) {
    inherits(f, "frmtmb_fit") && fit_prior_density(f)
  }, NA))
  if (!length(dens)) return(invisible(NULL))
  which_fit <- if (length(fits) > 1L) {
    paste0("model ", dens[1L], " has")
  } else "this fit has"
  frm_stop(what, " counts each parameter as one degree of freedom at the ",
           "maximum of the log-likelihood, and ", which_fit, " a prior ",
           "that adds its log density to the objective (frm(prior = )). ",
           "Its estimates maximize the log-likelihood plus the log prior, ",
           "not the log-likelihood, and a parameter that the prior shrinks ",
           "is not a full degree of freedom. Refit without the prior to ",
           "compare models by ", what, "; a prior that only sets bounds ",
           "can stay. To compare the models under the prior, use loo() or ",
           "bayes_factor() of frmtmb.sample", call. = FALSE,
           class = "frmtmb_prior_ic")
}

#' @rdname logLik_penalized
#' @export
AIC.frmtmb_fit <- function(object, ..., k = 2) {
  ic_prior_refusal("AIC()", list(object, ...))
  NextMethod()
}

#' @rdname logLik_penalized
#' @export
BIC.frmtmb_fit <- function(object, ...) {
  ic_prior_refusal("BIC()", list(object, ...))
  NextMethod()
}

#' @rdname logLik_penalized
#' @export
logLik.frmtmb_fit <- function(object, ...) {
  frm_check_dots(...)
  require_fitted(object, "logLik() (and AIC(), BIC(), anova())")
  mo_check_fit(object)
  lp <- fit_log_prior(object)
  if (!is.null(attr(lp, "inner"))) {
    loglik_inner_prior_refusal(attr(lp, "inner"))
  }
  df <- loglik_df(object)
  # so that a criterion built from this df outside this package's own
  # methods (AIC(lm_fit, map_fit), AIC(logLik(fit))) reads NA rather
  # than a number; a package that counts df itself is not reached. The
  # internal readers call loglik_df() itself
  if (fit_prior_density(object)) df <- structure(NA_integer_,
                                                 df_why = prior_df_why)
  structure(-object$opt$objective - lp,
            df = as.vector(df),
            df_why = attr(df, "df_why"),
            # a row a missing response took out of the objective is no
            # observation for BIC, which is then the complete-case one,
            # and neither is a row no response's subset() keeps
            nobs = loglik_nobs(object$frame),
            REML = object$REML,
            class = "logLik")
}

#' @export
nobs.frmtmb_fit <- function(object, ..., resp = NULL) {
  # `use.fallback` is not named here: it is in `s3_contract_args`, with
  # every other name R's own machinery passes through a generic. `resp`
  # sits after the dots so that an unnamed argument is still refused.
  frm_check_dots(...)
  # brms's nobs(): the rows of the data, and in a multivariate model the
  # rows of the response `resp` names, which subset() can make fewer
  if (!is.null(resp)) {
    if (!is.character(resp) || length(resp) != 1L || is.na(resp)) {
      frm_stop("nobs(): `resp` names one response, not ", arg_desc(resp),
               call. = FALSE)
    }
    if (!resp %in% names(object$spec$responses)) {
      stop_unknown_response(object, resp)
    }
    if (length(object$spec$responses) > 1L) {
      return(NROW(object$frame[["y"]][[resp]]))
    }
  }
  # a univariate subset() model is fitted on the subset's rows, and
  # brms's nobs() still counts the data's
  object$frame[["nobs_data"]] %||% object$frame[["n_obs"]]
}

#' @export
df.residual.frmtmb_fit <- function(object, ...) {
  frm_check_dots(...)
  # the rows BIC() counts, so that the two never disagree on n
  loglik_nobs(object$frame) - as.vector(loglik_df(object))
}

#' @export
family.frmtmb_fit <- function(object, resp = NULL, ...) {
  frm_check_dots(...)
  fams <- lapply(object$spec$responses, `[[`, "family")
  # brms's family.brmsfit(): one response's family, or a list for several
  if (!is.null(resp)) {
    if (!is.character(resp) || !length(resp) || anyNA(resp)) {
      frm_stop("`resp` must name responses of the model, not ",
               arg_desc(resp), call. = FALSE)
    }
    for (r in setdiff(resp, names(fams))) stop_unknown_response(object, r)
    fams <- fams[resp]
  }
  if (length(fams) == 1) fams[[1]] else fams
}

#' Estimated residual correlation matrix (rescor fits), else NULL
#' @param fit A `frmtmb_fit`.
#' @return A correlation matrix or `NULL`.
#' @examples
#' set.seed(2)
#' n <- 80
#' dd <- data.frame(x = rnorm(n))
#' # two responses that share a residual disturbance
#' e <- rnorm(n)
#' dd$y1 <- 1 + 0.5 * dd$x + e + rnorm(n, 0, 0.5)
#' dd$y2 <- 2 - 0.3 * dd$x + e + rnorm(n, 0, 0.5)
#' fit <- frm(mvbf(bf(y1 ~ x), bf(y2 ~ x), rescor = TRUE) + gaussian(),
#'            data = dd)
#' rescor_matrix(fit)
#'
#' # a fit without rescor has no residual correlation to report
#' fit0 <- frm(mvbf(bf(y1 ~ x), bf(y2 ~ x)) + gaussian(), data = dd)
#' rescor_matrix(fit0)
#' @export
rescor_matrix <- function(fit) {
  if (inherits(fit, "frmtmb_draws")) {
    frm_stop("rescor_matrix() reads the fitted point estimate, so it ",
             "takes the frmtmb_fit, not draws: rescor_matrix(ds$fit). For ",
             "the posterior of the correlation, subset_draws() on the ",
             "rescor columns of as_draws(ds)", call. = FALSE)
  }
  if (!isTRUE(fit$spec$rescor)) return(NULL)
  K <- length(fit$spec$responses)
  C <- us_chol_cor(fit$estimates[["thetar"]], K)
  dimnames(C) <- list(names(fit$spec$responses),
                      names(fit$spec$responses))
  C
}

#' @export
formula.frmtmb_fit <- function(x, ...) {
  frm_check_dots(...)
  if (inherits(x$bform, "frmtmb_mvformula")) {
    x$bform$forms[[1]]$formula
  } else {
    x$bform$formula
  }
}

#' Names of the estimated (non-mapped) fixed coefficients, in template order.
#'
#' @noRd
estimated_coef_names <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  nm_betad <- names(tpl[["betad"]])
  if (length(fit$frame[["betad_fixed_idx"]])) {
    nm_betad <- nm_betad[-fit$frame[["betad_fixed_idx"]]]
  }
  c(names(tpl[["beta"]]), nm_betad)
}

#' Covariance matrix of the fixed-effect estimates
#'
#' Covers brms's population-level coefficients and names its rows as
#' brms does (`Intercept`, `sigma_Intercept`, `x`). A distributional
#' parameter nobody wrote a formula for is not one of them: frmtmb
#' estimates `sigma` or `nu` as an intercept-only linear predictor,
#' brms reports it as a parameter of its own, and `summary()` shows it
#' under `Further Distributional Parameters`. Dpars fixed to constants
#' are excluded too.
#'
#' `full = TRUE` is the joint covariance of the whole outer parameter
#' vector on its internal scale: the fixed-effect coefficients, the
#' covariance parameters `theta` (log standard deviations, Fisher-z
#' correlations, and whatever else a structure keeps there), and any
#' extra parameters such as the ordinal thresholds. It is the matrix a
#' delta-method calculation on a variance component needs, and it is
#' what [hypothesis()] uses for `method = "wald"` - so an ICC or a
#' heritability is usually easier to ask for through `hypothesis()`,
#' which names the components for you, than to assemble by hand from
#' this matrix.
#'
#' Under `REML = TRUE` (or `frmtmb_control(profile = TRUE)`) the fixed
#' effects are integrated out of the outer problem, so they are not
#' part of `full = TRUE`; the block comes from the joint precision and
#' carries exactly the parameters [confint.frmtmb_fit()] reports.
#' `vcov(object)`
#' is still the fixed-effect covariance there.
#'
#' Under REML that covariance is the `beta` block of the inverse joint
#' precision. It is the conditional covariance at the estimated
#' variance parameters, `sigma^2 (X' V^-1 X)^-1`, plus `J V_theta J'`:
#' the variance the uncertainty of the variance parameters `theta` adds,
#' with `J` the derivative of the estimate of `beta` in `theta` and
#' `V_theta` their covariance. That is glmmTMB's definition, and its
#' REML standard errors agree with frmtmb's to ten digits. lme4's
#' `vcov()` reports the conditional part alone, so the two differ where
#' `J` is not zero: on an unbalanced design by up to 1e-3 of the
#' standard error, on a balanced one not at all. On an ill-conditioned
#' design both parts are taken in the design's coordinates and held as a
#' factor; the products warning of an ML fit applies.
#'
#' Passing `cluster` forwards to [vcov_cluster()] for the
#' cluster-robust (sandwich) covariance, in the `sandwich::vcovCL()`
#' spelling: `vcov(fit, cluster = ~ g, type = "CR1")`.
#'
#' @param object A `frmtmb_fit`.
#' @param correlation If `TRUE`, the correlation matrix instead, as in
#'   brms.
#' @param pars Row and column names to keep, in the order given, as in
#'   brms.
#' @param full If `TRUE`, include covariance parameters (`theta`),
#'   named as in `confint()` (the glmmTMB `vcov(full = TRUE)`
#'   convention). `full = TRUE` keeps the INTERNAL parameters, because
#'   it is the matrix a delta-method calculation on `confint()`'s rows
#'   needs; the default block takes brms's names. An ordinal fit's
#'   thresholds are named there as `confint()` names them, by what they
#'   are: `Intercept[1]`, `delta`, or a transform such as
#'   `log(Intercept[2] - Intercept[1])`.
#' @param cluster Optional clustering factor. When given, the result is
#'   [vcov_cluster()]'s cluster-robust covariance instead of the
#'   model-based one.
#' @param type Small-sample correction for `cluster`, see
#'   [vcov_cluster()].
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A covariance matrix.
#' @seealso [confint_varcorr()] for natural-scale intervals on the same
#'   covariance parameters, and [hypothesis()] for delta-method tests of
#'   expressions in them.
#'
#' @srrstats {RE4.6} The variance-covariance matrix of the model
#'   parameters is returned by `vcov()`: the fixed-effect block by
#'   default, and the covariance parameters as well under `full = TRUE`,
#'   named as in `confint()`. It comes from the inverse observed
#'   information produced by `RTMB::sdreport()`, or from the joint
#'   precision for a REML or profiled fit. A covariance that could not be
#'   recovered from the Hessian warns rather than returning silent `NaN`.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#' # standard errors of the fixed effects, which is fixef()'s Est.Error
#' sqrt(diag(vcov(fit)))
#' # the covariance parameters join the block on their internal scale,
#' # under the internal names, which is confint()'s vocabulary
#' rownames(vcov(fit, full = TRUE))
#'
#' # the matrix is what a delta-method calculation needs
#' V <- vcov(fit)
#' a <- c(1, 2)                       # prediction at x = 2, no group
#' sqrt(drop(t(a) %*% V[1:2, 1:2] %*% a))
#' @export
vcov.frmtmb_fit <- function(object, correlation = FALSE, pars = NULL, ...,
                            full = FALSE, cluster = NULL, type = "CR0") {
  frm_check_dots(...)
  mo_check_fit(object)
  # the full matrix holds sigma's row; brms's block only under sigma ~ x
  autocor_check_fit(object, predicted = !isTRUE(full))
  check_flag(correlation, "correlation")
  V <- if (is.null(cluster)) {
    vcov_estimated(object, full = full)
  } else {
    vcov_cluster(object, cluster, type = type, full = full)
  }
  # vcov_cluster() says it for its own matrix
  if (is.null(cluster)) warn_cov_products(object, "vcov()")
  if (full) return(V)
  V <- vcov_brms_block(object, V, model_based = is.null(cluster))
  if (correlation) V <- stats::cov2cor(V)
  brms_pars_filter(t(brms_pars_filter(t(V), pars, "vcov()")), pars,
                   "vcov()")
}

#' The covariance of EVERY estimated coefficient, under the internal
#' names of `estimated_coef_names()`.
#'
#' This is what `vcov()` returned before 0.61.0 moved it to brms's
#' population-level block. It stayed, because the interop seams need a
#' covariance that lines up with `get_coef()` and
#' `insight::get_parameters()`, both of which report every estimated
#' coefficient: marginaleffects builds a numeric jacobian by perturbing
#' that vector, so a covariance one row shorter than it is not merely
#' differently named, it is the wrong matrix.
#'
#' @noRd
vcov_estimated <- function(object, full = FALSE) {
  nm <- estimated_coef_names(object)
  if (!object$REML && !isTRUE(object$control$profile)) {
    V <- sdr_of(object)$cov.fixed
    # This branch reads an already-inverted covariance and used to
    # return whatever sdreport put there. When sdreport could not
    # invert the outer Hessian that is a matrix of NaN, on a fit whose
    # own convergence checks all passed - so say so here, or nothing
    # does. (The REML/profile branch below warns through
    # solve_joint_precision().) Judged on the block returned: a lost
    # simplex coordinate is not in the coefficient block.
    ord <- c(which(rownames(V) == "beta"), which(rownames(V) == "betad"))
    if (any(!is.finite(if (full) V else V[ord, ord]))) {
      warn_nonfinite_cov(object$cache, object)
    }
    if (full) {
      # cov.fixed rows repeat the component names; the per-parameter
      # names (confint rows) are the useful labels
      dimnames(V) <- list(outer_par_labels(object),
                          outer_par_labels(object))
      return(V)
    }
    V <- V[ord, ord, drop = FALSE]
  } else {
    Q <- joint_precision(object)
    jw <- joint_cov_whole(object, Q)
    Vall <- jw$V
    rn <- rownames(Q)
    # a lost parameter is NaN in what vcov() shows, as on the branch
    # above, and so is a coefficient that a lost direction moves
    # (jc_coef_lost()); the repaired covariance holds them for the
    # predictions (joint_cov_whole())
    lost <- if (!is.null(jw$jc)) {
      jb <- which(rn == "beta")
      c(jw$jc$lost_pos, jb[jc_coef_lost(jw$jc, jb)])
    }
    shown <- function(keep) {
      V <- as.matrix(Vall[keep, keep, drop = FALSE])
      j <- match(lost, keep)
      j <- j[!is.na(j)]
      V[j, ] <- NaN
      V[, j] <- NaN
      if (length(j)) warn_nonfinite_cov(object$cache, object)
      V
    }
    if (full) {
      # The outer parameter vector under REML (or control profile =
      # TRUE) does not contain beta: it is integrated out. So
      # full = TRUE returns exactly the parameters confint() reports,
      # which is what the naming invariant asks for, and the block
      # comes out of the joint precision rather than cov.fixed. Use
      # vcov(object) for the fixed-effect covariance.
      comps <- setdiff(names(object$frame[["par_template"]]),
                       c("b", "miss", "beta"))
      keep <- unlist(lapply(comps, function(cp) which(rn == cp)))
      onm <- outer_par_labels(object)
      if (length(keep) == length(onm)) {
        Vf <- shown(keep)
        dimnames(Vf) <- list(onm, onm)
        return(Vf)
      }
      frm_warning("full = TRUE could not align the joint-precision blocks ",
                  "with the outer parameter names; returning the ",
                  "fixed-effect block", call. = FALSE)
    }
    ord <- c(which(rn == "beta"), which(rn == "betad"))
    V <- shown(ord)
  }
  dimnames(V) <- list(nm, nm)
  V
}

#' The population-level sub-block of a coefficient covariance, named as
#' brms names it.
#'
#' brms's `vcov()` covers the coefficients its `fixef()` reports, so a
#' distributional parameter nobody wrote a formula for is NOT in it: it
#' is a `spec_par` reported on its own natural scale. frmtmb estimates
#' such a parameter as an intercept-only linear predictor, which is why
#' this block used to be one row wider than brms's on the same model.
#'
#' @noRd
vcov_brms_block <- function(object, V, model_based = TRUE) {
  rows <- brms_fixef_rows(object)
  if (length(rows$extra)) {
    # an ordinal fit's thresholds and cs() coefficients are brms
    # population-level parameters and belong in this matrix, but they
    # are not rows of V: they come from the joint covariance through a
    # delta method. A cluster-robust V has no such joint matrix behind
    # it, so there the block is the coefficient rows it does have and
    # the omission is said out loud rather than left to be read off a
    # dimension.
    if (model_based) {
      out <- brms_fixef_extra_vcov(object, rows)
      if (!is.null(out)) {
        if (!is.null(df <- attr(V, "df"))) attr(out, "df") <- df
        return(out)
      }
      frm_warning("the ordinal thresholds could not be aligned with the ",
                  "joint covariance; vcov() reports the coefficient rows ",
                  "only", call. = FALSE)
    } else {
      frm_warning("a cluster-robust covariance covers the estimated ",
                  "coefficients only, so the ordinal threshold rows are ",
                  "not in it; use vcov(object) for those", call. = FALSE)
    }
    rows$names <- rows$names[!is.na(rows$idx)]
    rows$idx <- rows$idx[!is.na(rows$idx)]
  }
  out <- V[rows$idx, rows$idx, drop = FALSE]
  dimnames(out) <- list(rows$names, rows$names)
  # a cluster-robust matrix carries its degrees of freedom, which the
  # coefficient table reads to choose a t reference; subsetting a matrix
  # drops every attribute but dim and dimnames
  if (!is.null(df <- attr(V, "df"))) attr(out, "df") <- df
  out
}

#' Per-group coefficients (fixed effects plus conditional modes)
#'
#' Follows the lme4/glmmTMB/brms convention: for each random-effect
#' grouping factor, the fixed effects of its linear predictor broadcast
#' over the group levels, with the conditional modes added to the
#' matching coefficients. Use [fixef()] for the fixed effects alone.
#'
#' The result has brms's shape: a list of arrays keyed by grouping
#' factor, each with the dimensions levels, statistics and
#' coefficients. The statistics are `Estimate`, `Est.Error` and one
#' quantile column for each value of `probs`. Each array holds every
#' population-level coefficient of the model, whatever distributional
#' parameter or response it belongs to, with the group's modes added to
#' the ones the group varies. Those come first, then the others in
#' [fixef()] order, so on `bf(y ~ x + (1 | g), sigma ~ z + (1 | g))` the
#' coefficients of `coef(fit)$g` are `Intercept`, `sigma_Intercept`,
#' `x` and `sigma_z`. Smooth terms are excluded. An ordinal fit's
#' thresholds move with a random intercept, with the sign of the
#' family's likelihood, as in brms.
#'
#' The coefficients are named as brms names them, which is how
#' [fixef()] and [vcov()] name their rows: `Intercept`, not
#' `(Intercept)`. Use [fixef_by_dpar()] for the design-column spelling.
#'
#' @section The summary of a maximum-likelihood fit:
#' A maximum-likelihood fit has no draws, so the columns give a
#' conditional Wald summary, as for [ranef()]:
#'
#' * `Estimate` is the fixed effect plus the conditional mode of the
#'   group's effect.
#' * `Est.Error` is the standard deviation of that sum. It comes from the
#'   joint covariance of the fixed and random parts, so it includes their
#'   covariance: it is not the sum of the two standard errors, and not
#'   the root of the sum of their squares. A coefficient that the group
#'   does not vary has the standard error of the fixed effect.
#' * Each quantile column is `Estimate + qnorm(p) * Est.Error`.
#'
#' If the fit lost the standard error of a parameter that a coefficient
#' moves along (`summary()` lists these parameters), `Est.Error` and the
#' quantile columns of that coefficient are `NaN`, and `coef()` warns.
#' On a fit with `quadrature = TRUE` or `importance =` the columns that
#' read a mode are `NaN`, with a warning, as in [ranef()].
#'
#' @param object A `frmtmb_fit`.
#' @param summary,robust brms's arguments, in brms's positions so that a
#'   positional brms call asks the same question. brms answers
#'   `summary = FALSE` with the posterior draws and `robust = TRUE` with
#'   their median and MAD. A maximum-likelihood fit has no draws, so both
#'   are refused by name with the reason. The default of each is accepted
#'   and changes nothing.
#' @param probs The probabilities of the quantile columns, as in brms.
#'   Each column is the end of the Wald interval at that probability.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A named list of arrays, one for each grouping factor, with
#'   the dimensions levels, statistics and coefficients. A group whose
#'   levels differ between two predictors (a response fitted on a
#'   `subset()` of the rows) has one array for each predictor, the later
#'   ones named `<predictor>: <group>`.
#'
#'   A fit without random effects has no groups. There `coef()` gives the
#'   coefficient vector of the location predictor (when there is one
#'   linear predictor), or one vector for each predictor, as
#'   `stats::coef()` does for a model without groups. brms stops there
#'   and names [fixef()]. An exact or approximate `gp()` term is a
#'   group-level term here, as in [ranef()], and gives an entry.
#'
#' @srrstats {RE4.2} Model coefficients are returned by `coef()`, in the
#'   lme4 and glmmTMB sense of per-group coefficients (fixed effects
#'   broadcast over the group levels with the conditional modes added),
#'   and by [fixef()] for the fixed effects alone. [ranef()] returns the
#'   conditional modes and [VarCorr()] the variance components.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#' # one array per group: levels, statistics, coefficients
#' cf <- coef(fit)
#' cf$g[1:3, , "Intercept"]
#' # the estimate is fixef() plus ranef(), the lme4 identity, under the
#' # names fixef() and vcov() use
#' all.equal(cf$g[, "Estimate", "Intercept"],
#'           fixef(fit)["Intercept", "Estimate"] +
#'             ranef(fit)$g[, "Estimate", "Intercept"])
#' # x does not vary by g, so its error is the one of the fixed effect
#' all.equal(unname(cf$g[1, "Est.Error", "x"]),
#'           unname(fixef(fit)["x", "Est.Error"]))
#'
#' # without random effects there are no groups, so coef() is the
#' # coefficient vector of the location predictor
#' coef(frm(bf(y ~ x) + gaussian(), data = dd))
#' @export
coef.frmtmb_fit <- function(object, summary = TRUE, robust = FALSE,
                            probs = c(0.025, 0.975), ...) {
  frm_check_dots(..., .unsupported = brms_draws_summary_args["pars"])
  mo_check_fit(object)
  autocor_check_fit(object, predicted = TRUE)
  # brms's positions, so coef(fit, FALSE) asks brms's question and gets
  # a refusal rather than an argument landing nowhere
  fit_refuse_draws_args("coef()", summary = summary, robust = robust)
  brms_prob_cols(probs)
  # brms's coefficient names, the same ones fixef() and vcov() put on
  # their rows. They used to be the DESIGN COLUMN names, and the split
  # was not cosmetic: lmtest::coeftest() intersects names(coef()) with
  # rownames(vcov()), so `(Intercept)` here against `Intercept` there
  # dropped the intercept row out of a printed significance table with
  # no warning. brms names both the same way.
  tab <- brms_coef_table(object)
  blocks <- by_merged_blocks(object$frame[["re_blocks"]])
  # brms's latent residuals are autocorrelation terms, not group-level ones
  blocks <- Filter(function(bk) {
    !bk[["covstruct"]] %in% c("smooth", "latres")
  }, blocks)
  # the joint covariance only where there are groups to summarize: a fit
  # without them returns the coefficient vectors and needs none
  jc <- if (length(blocks) && !re_no_condsd(object)) re_cov_ctx(object)
  jpos <- if (!is.null(jc)) joint_pos_map(jc)
  # each population-level coefficient's gradient over the joint vector,
  # by brms name, as positions and weights (an unestimated one has none)
  fgr <- list()
  fe <- list()
  cmap <- list()
  for (lp in object$frame[["linpreds"]]) {
    # an equated dpar (sigma1 = "sigma2") owns no coefficient; its
    # target's block is the one. A family's hidden default (an ordinal
    # disc at 1) is no coefficient in brms either
    if (!is.null(lp[["equate"]]) || lp_hidden_fixed(object, lp)) next
    if (!is.null(lp[["cs_of"]])) next
    key <- coef_block_key(object, lp)
    v <- object$estimates[[lp[["par"]]]][lp[["idx"]]]
    bn <- brms_lp_coef_names(lp, tab)
    names(v) <- bn
    fe[[key]] <- v
    # the conditional modes are keyed by DESIGN column, which is the
    # vocabulary the random-effect blocks carry, so the columns they
    # are added to have to be looked up
    cmap[[key]] <- stats::setNames(bn, colnames(lp[["X"]]))
    if (!is.null(jc)) {
      xp <- coef_lp_joint_pos(object, lp, jc)
      for (k in seq_along(bn)) {
        fgr[[bn[k]]] <- list(pos = xp[k][!is.na(xp[k])], w = 1)
      }
    }
  }
  # an ordinal fit's thresholds and cs() coefficients are population-
  # level parameters with no design column of their own, and brms's
  # coef() carries them; without them vcov() had rows coef() did not
  rows <- brms_fixef_rows(object)
  for (e in rows$extra) {
    fe[[e$key]] <- c(fe[[e$key]], stats::setNames(e$values, e$names))
    # an objective with no modes in its covariance has no joint vector to
    # read a threshold against; its columns are NaN or fixef()'s below
    if (is.null(jc) || !length(jc[["names"]])) next
    p <- which(jpos$comp == e$comp)
    for (k in seq_along(e$names)) {
      fgr[[e$names[k]]] <- if (length(p) == length(e$raw)) {
        list(pos = p, w = fd_gradient_row(e$map, e$raw, k))
      } else list(pos = integer(0), w = numeric(0), unknown = TRUE)
    }
  }
  for (k in names(fe)) {
    fe[[k]] <- fe[[k]][order(match(names(fe[[k]]), rows$names))]
  }
  # a coefficient some group varies by threshold is one column per
  # threshold, for every group, as brms's coef() lays it out
  fe_names <- rows$names
  per_thres <- list()
  for (e in coef_cs_split(object, blocks, cmap, fe)) {
    new <- cs_coef_name(e$name, seq_len(e$K1))
    v <- fe[[e$key]]
    at <- match(e$name, names(v))
    fe[[e$key]] <- append(v[-at], stats::setNames(rep(v[[at]], e$K1), new),
                          at - 1L)
    fe_names <- append(setdiff(fe_names, e$name), new,
                       match(e$name, fe_names) - 1L)
    fgr[new] <- rep(list(fgr[[e$name]]), e$K1)
    per_thres[new] <- e$name
  }
  if (!length(blocks)) {
    # GLM-style fits: the mu vector alone, unless another dpar is
    # actually modeled with covariates
    if (length(object$spec$responses) == 1L && "mu" %in% names(fe)) {
      aux <- Filter(function(lp) lp[["dpar"]] != "mu",
                    object$frame[["linpreds"]])
      simple <- all(vapply(aux, function(lp) {
        !is.null(lp[["constant"]]) ||
          (ncol(lp[["X"]]) == 1L && identical(colnames(lp[["X"]]),
                           "(Intercept)"))
      }, TRUE))
      if (simple) return(fe[["mu"]])
    }
    return(fe)
  }
  cvec <- coef_b(object)
  out <- list()
  # the joint-vector gradient of each column of `out`, in the same
  # nesting: `f` the population-level coefficient it starts from (or
  # NULL), `s` the sign that coefficient enters with, and `R` the modes'
  # part, one sparse row per level
  grd <- list()
  no_b <- re_no_condsd(object) ||
    (!is.null(jc) && !any(jc$names == "b"))
  rrj <- if (!is.null(jc) && !no_b &&
               !all(vapply(blocks, block_b_positionwise, TRUE))) {
    rr_jacobians(object)
  }
  # the columns each group's modes reach, in brms's id order, which is
  # where brms puts them: before the population-level ones
  re_cols <- list()
  blocks <- blocks[order(brms_block_keys(object, blocks),
                         seq_along(blocks))]
  for (bk in blocks) {
    bmat <- t(matrix(cvec[bk[["c_idx"]]], nrow = bk[["dim"]]))
    J <- if (!is.null(jc) && !no_b) {
      re_block_jac(object, bk, jc, rrj)
    }
    for (cp in bk[["components"]]) {
      lp <- object$frame[["linpreds"]][[cp$lp_key]]
      cs_k <- lp[["cs_k"]]
      if (!is.null(cs_k)) {
        lp <- object$frame[["linpreds"]][[linpred_key(lp[["resp"]],
                                                      lp[["cs_of"]])]]
      }
      key <- coef_block_key(object, lp)
      # a second term on the same factor adds its modes to the same
      # frame; the fixed effects are broadcast only once
      gname <- bk[["group_name"]]
      df <- out[[key]][[gname]]
      # brms's level names, `a_b` for a level of the group a:b, as
      # ranef() writes them
      lv <- brms_levels(bk)
      if (!is.null(df) && !identical(rownames(df), lv)) {
        gname <- bk[["term_label"]]
        df <- out[[key]][[gname]]
      }
      if (is.null(df)) {
        fev <- fe[[key]]
        df <- as.data.frame(
          matrix(fev, nrow = bk[["n_levels"]], ncol = length(fev),
                 byrow = TRUE, dimnames = list(lv, names(fev))),
          optional = TRUE
        )
        grd[[key]][[gname]] <- lapply(stats::setNames(nm = names(fev)),
                                      function(cn) list(f = cn, s = 1))
      }
      gd <- grd[[key]][[gname]]
      # the predictor's own threshold block: an ordinal mixture's
      # component k reads tau_raw<k>, or the tau_raw all share
      ob <- ord_lp_block(object$frame, object$spec, lp)
      thr <- Filter(function(e) {
        !is.null(ob) && identical(e$comp, ob$comp) &&
          identical(e$key, key)
      }, rows$extra)
      for (j in seq_len(cp$dim)) {
        cn <- cp$cnms[j]
        bv <- bmat[, cp$offset + j]
        # the rows of this coefficient's modes in the block's Jacobian
        Jr <- if (!is.null(J)) {
          J[(seq_len(bk[["n_levels"]]) - 1L) * bk[["dim"]] + cp$offset + j,
            , drop = FALSE]
        }
        if (length(thr) && identical(cn, "(Intercept)")) {
          # an ordinal predictor has no intercept column: its intercept
          # IS the thresholds, so a random intercept moves each of them,
          # as brms:::coef.brmsfit moves them. The sign is the one the
          # family's likelihood gives eta against a threshold. That was
          # a stray `(Intercept)` column holding the mode alone beside
          # thresholds repeated unchanged across groups.
          ab <- coef_threshold_signs(ob$fam)
          thn <- thr[[1L]]$names
          if (!is.null(cs_k)) thn <- thn[cs_k]
          for (nm in thn) {
            # the sign belongs to the threshold: a second term on the
            # factor adds its modes to one that has it already
            a1 <- if (nm %in% re_cols[[gname]]) 1 else ab[1L]
            df[[nm]] <- a1 * df[[nm]] + ab[2L] * bv
            gd[[nm]] <- coef_grad_add(gd[[nm]], Jr, a1, ab[2L])
          }
          re_cols[[gname]] <- c(re_cols[[gname]], thn)
          next
        }
        # a random-effect column the fixed part does not have (an
        # `0 + x | g` whose x is not a fixed term) takes the name brms
        # gives the group-level coefficient
        mapped <- (cmap[[key]] %||% character(0))[cn]
        if (!is.na(mapped)) {
          cn <- unname(mapped)
        } else {
          cn <- brms_usc(brms_lp_prefix(object, lp), brms_rename(cn))
        }
        # one column per threshold where the coefficient has them
        split <- paste0(cn, "[")
        cn <- if (!is.null(cs_k)) {
          cs_coef_name(cn, cs_k)
        } else if (any(startsWith(names(fe[[key]]), split))) {
          names(fe[[key]])[startsWith(names(fe[[key]]), split)]
        } else cn
        for (cn in cn) {
          if (cn %in% colnames(df)) {
            df[[cn]] <- df[[cn]] + bv
          } else {
            df[[cn]] <- bv
            gd[[cn]] <- list(f = NULL, s = 1)
          }
          gd[[cn]] <- coef_grad_add(gd[[cn]], Jr, 1, 1)
          re_cols[[gname]] <- c(re_cols[[gname]], cn)
        }
      }
      out[[key]][[gname]] <- df
      grd[[key]][[gname]] <- gd
    }
  }
  res <- coef_merge_groups(out, fe, fe_names, re_cols, grd)
  fe_se <- NULL
  if (no_b) {
    re_warn_no_condsd()
    fe_se <- tryCatch(fixef(object)[, "Est.Error"],
                      error = keep_missing(NULL))
    if (is.null(fe_se)) fe_se <- stats::setNames(numeric(0), character(0))
    fe_se[names(per_thres)] <- fe_se[unlist(per_thres)]
  }
  # the standard error of every cell in one pass, so the lost ones are
  # said in one warning
  Gs <- if (!is.null(jc) && !no_b) {
    lapply(res, function(r) {
      do.call(rbind, lapply(r$grad, coef_grad_matrix, n = nrow(r$df),
                            fgr = fgr, P = length(jc$names)))
    })
  }
  v <- if (!is.null(Gs)) re_rowvar(jc, do.call(rbind, Gs))
  if (!is.null(v)) se_pred_warn(attr(v, "bad"), "coefficients")
  sev <- if (!is.null(v)) {
    split(sqrt(as.numeric(v)), rep(seq_along(Gs), vapply(Gs, nrow, 1L)))
  }
  out <- list()
  for (i in seq_along(res)) {
    M <- as.matrix(res[[i]]$df)
    S <- if (is.null(sev)) matrix(NA_real_, nrow(M), ncol(M)) else {
      matrix(sev[[i]], nrow(M), ncol(M))
    }
    if (no_b) {
      # only the columns a group varies read the modes; the others have
      # the standard error of their fixed effect
      md <- vapply(res[[i]]$grad, function(gd) isTRUE(gd$modes), TRUE)
      S[, md] <- NaN
      fse <- fe_se[vapply(res[[i]]$grad, function(gd) gd$f %||% "", "")]
      S[, !md] <- rep(unname(fse[!md]), each = nrow(S))
    }
    # a threshold whose map could not be read against the joint vector
    unk <- vapply(res[[i]]$grad, function(gd) {
      isTRUE(fgr[[gd$f %||% ""]]$unknown)
    }, TRUE)
    S[, unk] <- NA_real_
    dimnames(S) <- dimnames(M)
    out[[names(res)[i]]] <- brms_summary_array(M, S, probs)
  }
  out
}

#' The population-level coefficients of `fe` (by predictor key) that some
#' group-level cs() term varies by threshold, each once: its predictor's
#' `key`, its `name` and the number of thresholds.
#'
#' @noRd
coef_cs_split <- function(object, blocks, cmap, fe) {
  out <- list()
  for (cp in unlist(lapply(blocks, `[[`, "components"), recursive = FALSE)) {
    lp <- object$frame[["linpreds"]][[cp$lp_key]]
    if (is.null(lp[["cs_of"]])) next
    parent <- object$frame[["linpreds"]][[linpred_key(lp[["resp"]],
                                                      lp[["cs_of"]])]]
    key <- coef_block_key(object, parent)
    K1 <- length(cs_group_lps(object$frame, lp[["resp"]], lp[["cs_of"]]))
    for (nm in intersect(cmap[[key]][cp$cnms], names(fe[[key]]))) {
      out[[paste(key, nm)]] <- list(key = key, name = nm, K1 = K1)
    }
  }
  out
}

#' The positions in the joint covariance `jc` of one linear predictor's
#' coefficients, `NA` for a held `betad` entry, which has no row.
#'
#' @noRd
coef_lp_joint_pos <- function(fit, lp, jc) {
  rn <- jc$names
  if (lp[["par"]] == "beta") return(which(rn == "beta")[lp[["idx"]]])
  tpl_len <- length(fit$frame[["par_template"]][["betad"]])
  rank <- match(lp[["idx"]], setdiff(seq_len(tpl_len),
                                     fit$frame[["betad_fixed_idx"]]))
  which(rn == "betad")[rank]
}

#' A column's gradient after `new = a * old + c * modes`: the
#' population-level part changes sign with `a`, and the modes' rows `Jr`
#' (NULL without a joint covariance) are added with `c`.
#'
#' @noRd
coef_grad_add <- function(gd, Jr, a, c) {
  gd$s <- a * gd$s
  gd$modes <- TRUE
  if (is.null(Jr)) return(gd)
  gd$R <- if (is.null(gd$R)) c * Jr else a * gd$R + c * Jr
  gd
}

#' The `n x P` sparse gradient of one coef() column over the joint
#' vector: its population-level coefficient's row (`fgr`) on every
#' level, plus the modes' rows.
#'
#' @noRd
coef_grad_matrix <- function(gd, n, fgr, P) {
  G <- if (is.null(gd$R)) {
    Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                         dims = c(n, P))
  } else gd$R
  f <- if (!is.null(gd$f)) fgr[[gd$f]]
  if (!is.null(f)) {
    ok <- !is.na(f$pos)
    if (any(ok)) {
      G <- G + Matrix::sparseMatrix(
        i = rep(seq_len(n), each = sum(ok)),
        j = rep(f$pos[ok], times = n),
        x = rep(gd$s * f$w[ok], times = n), dims = c(n, P))
    }
  }
  G
}

#' brms's `coef()` layout: one data frame per grouping factor, whatever
#' predictors its terms are on, holding EVERY population-level
#' coefficient of the model with that group's modes added where it has
#' them. The columns the group varies come first, in brms's id order,
#' then the rest in [fixef()] order: on `bf(y ~ x + (1 | g), sigma ~ z +
#' (1 | g))` that is `Intercept`, `sigma_Intercept`, `x`, `sigma_z`.
#' This used to be one list per predictor, keyed like [fixef()], each
#' with its own coefficients only, so `coef(fit)$g` was `NULL`.
#'
#' `out` is the per-predictor list the modes were added in, keyed by
#' `coef_block_key()` and then by group, and `grd` the gradient of each
#' of its columns in the same nesting. A group whose levels differ
#' between predictors (a `subset()` response) keeps one frame per
#' predictor, the later ones named `<predictor>: <group>`. Each entry of
#' the result is a list of the frame `df` and the gradients `grad` of
#' its columns, in column order.
#'
#' @noRd
coef_merge_groups <- function(out, fe, fe_order, re_cols, grd) {
  # fixef()'s rows only: an unmodeled sigma is brms's dpar, no
  # population-level coefficient
  all_fe <- unlist(unname(fe))
  all_fe <- all_fe[names(all_fe) %in% fe_order]
  all_fe <- all_fe[order(match(names(all_fe), fe_order))]
  groups <- unique(c(names(re_cols), unlist(lapply(out, names))))
  res <- list()
  for (g in groups) {
    has <- names(out)[vapply(out, function(o) !is.null(o[[g]]), TRUE)]
    if (!length(has)) next
    dfs <- lapply(out[has], `[[`, g)
    gds <- lapply(grd[has], `[[`, g)
    lv <- rownames(dfs[[1L]])
    same <- all(vapply(dfs, function(d) identical(rownames(d), lv), TRUE))
    if (!same) {
      for (k in seq_along(dfs)) {
        res[[if (k == 1L) g else paste0(has[k], ": ", g)]] <-
          list(df = dfs[[k]], grad = gds[[k]][names(dfs[[k]])])
      }
      next
    }
    cols <- list()
    gcol <- list()
    for (k in seq_along(dfs)) {
      d <- dfs[[k]]
      for (cn in names(d)) {
        if (is.null(cols[[cn]])) {
          cols[[cn]] <- d[[cn]]
          gcol[[cn]] <- gds[[k]][[cn]]
        }
      }
    }
    for (cn in names(all_fe)) {
      if (is.null(cols[[cn]])) {
        cols[[cn]] <- rep(unname(all_fe[[cn]]), length(lv))
        gcol[[cn]] <- list(f = cn, s = 1)
      }
    }
    rc <- unique(re_cols[[g]])
    ord <- unique(c(rc, setdiff(names(all_fe), rc), names(cols)))
    res[[g]] <- list(df = data.frame(cols[ord], row.names = lv,
                                     check.names = FALSE),
                     grad = gcol[ord])
  }
  res
}

#' The signs with which an ordinal predictor's thresholds move by a
#' group's random intercept, as `c(a, c)` in `a * threshold + c * mode`,
#' with brms's sign.
#'
#' brms:::coef.brmsfit keys the sign on the family's specials:
#' `thres_minus_eta` families (cumulative, sratio) evaluate
#' `threshold - eta`, so the group's threshold is the threshold minus
#' the group's mode; `eta_minus_thres` families (cratio, acat) evaluate
#' `eta - threshold`, and brms reports the mode minus the threshold
#' there. frmtmb's four ordinal likelihoods use the same two forms
#' (`ord_cat_probs()`). Any other family gets brms's default, the
#' threshold plus the mode.
#'
#' @noRd
coef_threshold_signs <- function(fam) {
  f <- fam[["family"]] %||% ""
  if (f %in% c("cumulative", "sratio", "hurdle_cumulative")) {
    c(1, -1)
  } else if (f %in% c("cratio", "acat")) {
    c(-1, 1)
  } else {
    c(1, 1)
  }
}

#' Extract fixed effects
#'
#' Two shapes, and the difference is the NAMES. The default is brms's
#' summary matrix: one row per population-level coefficient under
#' brms's own name (`Intercept`, `sigma_Intercept`, `x`), and the
#' columns `Estimate`, `Est.Error`, `Q2.5` and `Q97.5`. A
#' maximum-likelihood fit has no draws, so `Est.Error` is the standard
#' error and the `Q` columns are the Wald interval at those
#' probabilities, which is the interval [confint()] reports.
#' `flatten = TRUE` is one vector of estimates in the INTERNAL parameter
#' name, which is what `confint()`, `par_template()`, `start` and
#' `newparams` use: `dpar_column`, with the location parameter's own
#' coefficients left unprefixed (`x`, not `mu_x`), and the response
#' prefixed ahead of that in a multivariate fit.
#'
#' A distributional parameter nobody wrote a formula for is not a
#' population-level coefficient in brms and is not a row here: `sigma`
#' of a plain gaussian fit is reported by `summary()` under
#' `Further Distributional Parameters`, on its own natural scale.
#'
#' `hypothesis()` and `variables()` use a THIRD vocabulary, brms's
#' parameter names: `b_Intercept`, `b_sigma_Intercept` for a `sigma`
#' formula, and `sigma` on its natural scale when no formula was written
#' for it. `hypothesis()` puts `class = "b"`'s `b_` in front of a bare
#' name, so its default spelling of those is `Intercept` and
#' `sigma_Intercept`.
#'
#' `unlist(fixef(fit, flatten = TRUE))` is none of them. Use
#' `flatten = TRUE` to line coefficients up with a prior or with
#' `confint()`, and the default matrix to read an estimate with its
#' standard error.
#'
#' @param object A `frmtmb_fit`.
#' @param summary,robust brms's arguments, in brms's positions so that
#'   a positional brms call asks the same question. brms answers
#'   `summary = FALSE` with the posterior draws and `robust = TRUE` with
#'   their median and MAD, and a maximum-likelihood fit has no draws, so
#'   both are refused by name with the reason. The default of each is
#'   accepted and changes nothing.
#' @param probs Probabilities of the two quantile columns. brms takes
#'   the posterior quantiles there; here they are the ends of the Wald
#'   interval at those probabilities.
#' @param pars Row names to keep, in the order given, as in brms. A name
#'   the fit does not have is an error listing the ones it does.
#' @param flatten If `TRUE`, one named vector of ESTIMATES in the
#'   `confint()` spelling instead of the summary matrix. Coefficients
#'   come in linear-predictor order, which need not be the matrix's row
#'   order; index by name. Distributional parameters held at a constant
#'   are included here and are absent from `vcov()` and from the matrix,
#'   which cover the ESTIMATED population-level coefficients only. The
#'   exception is a constant the family itself supplies and brms does
#'   not show, an ordinal family's `disc` at 1, which is left out.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A coefficients-by-four matrix, or with `flatten = TRUE` a
#'   single named vector of estimates.
#' @seealso [vcov.frmtmb_fit()], which names its rows as this matrix
#'   does, and [confint.frmtmb_fit()], which names them as
#'   `flatten = TRUE` names its entries.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#'
#' # brms's summary matrix, one row per population-level coefficient
#' fit <- frm(bf(y ~ x + (1 | g), sigma ~ x) + gaussian(), data = dd)
#' fixef(fit)
#' exp(fixef(fit)["sigma_Intercept", "Estimate"])  # sigma is on the log
#'
#' # flatten to the vector confint() names its rows by
#' fixef(fit, flatten = TRUE)
#' all(names(fixef(fit, flatten = TRUE)) %in% rownames(confint(fit)))
#'
#' # the standard error column is vcov()'s diagonal
#' all.equal(fixef(fit)[, "Est.Error"], sqrt(diag(vcov(fit))))
#' @rdname fixef
#' @aliases fixef
#' @export
fixef.frmtmb_fit <- function(object, summary = TRUE, robust = FALSE,
                             probs = c(0.025, 0.975), pars = NULL, ...,
                             flatten = FALSE) {
  require_fit_packages(object)
  autocor_check_fit(object, predicted = TRUE)
  frm_check_dots(...)
  # brms's positions ahead of `...`: fixef(fit, FALSE) used to set
  # `flatten` and return the default shape, identical() to fixef(fit)
  fit_refuse_draws_args("fixef()", summary = summary, robust = robust)
  require_fitted(object, "fixef()")
  check_flag(flatten, "flatten")
  est <- object$estimates
  # the estimates already CARRY the canonical names (the parameter
  # template builds both), so flatten reads them rather than rebuilding
  # the dpar-prefix rule a second place where it could drift
  if (flatten) {
    if (!is.null(pars)) {
      frm_stop("fixef(flatten = TRUE) names its entries in the internal ",
               "vocabulary, where brms's `pars` names rows of the summary ",
               "matrix. Subset the vector, or drop flatten", call. = FALSE)
    }
    out <- numeric(0)
    for (lp in object$frame[["linpreds"]]) {
      if (lp_hidden_fixed(object, lp)) next
      out <- c(out, est[[lp[["par"]]]][lp[["idx"]]])
    }
    return(out)
  }
  rows <- brms_fixef_rows(object)
  cf <- unname(brms_fixef_values(object, rows))
  # a waiting SE check reports to fixef()'s caller, not into the
  # suppression below
  se_flush_deferred(object)
  V <- tryCatch(suppressWarnings(vcov(object)), error = keep_missing(NULL))
  se <- if (is.null(V)) NULL else unname(sqrt(diag(V))[rows$names])
  out <- brms_summary_matrix(cf, se, probs, rownames = rows$names)
  brms_pars_filter(out, pars, "fixef()")
}

#' The estimated fixed-effect coefficients in `brms_coef_table()` order,
#' which is `estimated_coef_names()` order.
#'
#' @noRd
fixef_estimated <- function(object) {
  est <- object$estimates
  bd <- est[["betad"]]
  if (length(fx <- object$frame[["betad_fixed_idx"]])) bd <- bd[-fx]
  unname(c(est[["beta"]], bd))
}

#' Fixed effects per linear predictor
#'
#' The coefficients of each linear predictor, as a named list keyed by
#' distributional parameter (and by response on a multivariate fit),
#' each entry named by DESIGN COLUMN: `fixef_by_dpar(fit)$sigma`,
#' `fixef_by_dpar(fit)$mu[["(Intercept)"]]`.
#'
#' This is the shape [fixef()] returned before frmtmb took brms's
#' summary matrix. It is kept because nothing else has it: `fixef()`
#' names its rows as brms does and flattens every predictor into one
#' table, and `fixef(flatten = TRUE)` is one vector in the [confint()]
#' spelling. A model with several linear predictors (a mixture, a
#' multivariate response, a nonlinear body) is the case this reads
#' cleanly.
#'
#' It carries ESTIMATES only. For a standard error or an interval use
#' [fixef()], whose rows are the same coefficients under brms's names.
#'
#' @param object A `frmtmb_fit`.
#' @return A named list of coefficient vectors, one per linear
#'   predictor.
#' @seealso [fixef()], [coef.frmtmb_fit()]
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x, exp(0.2 + 0.1 * dd$x))
#' fit <- frm(bf(y ~ x, sigma ~ x) + gaussian(), data = dd)
#'
#' # one entry per distributional parameter, named by design column
#' fixef_by_dpar(fit)
#' exp(fixef_by_dpar(fit)$sigma[["(Intercept)"]])
#'
#' # the same coefficients under brms's names, with their errors
#' fixef(fit)
#' @export
fixef_by_dpar <- function(object) {
  require_fitted(object, "fixef_by_dpar()")
  est <- object$estimates
  out <- list()
  for (lp in object$frame[["linpreds"]]) {
    v <- est[[lp[["par"]]]][lp[["idx"]]]
    names(v) <- colnames(lp[["X"]])
    out[[coef_block_key(object, lp)]] <- v
  }
  out
}

#' Extract random-effect modes
#'
#' The conditional modes of the group-level effects, in brms's shape:
#' one array per grouping factor, with the dimensions levels, statistics
#' and coefficients. The statistics are `Estimate`, `Est.Error` and one
#' quantile column for each value of `probs` (`Q2.5` and `Q97.5` by
#' default). So `ranef(fit)$g[, "Estimate", "Intercept"]` gives the
#' modes of the random intercepts of `g`.
#'
#' @section The summary of a maximum-likelihood fit:
#' brms summarizes posterior draws. A maximum-likelihood fit has no
#' draws, so the same columns give a conditional Wald summary:
#'
#' * `Estimate` is the conditional mode of the effect at the estimates.
#' * `Est.Error` is the conditional standard deviation of the effect. It
#'   comes from the joint covariance of all the parameters, so it
#'   includes the uncertainty of the fixed effects and of the variance
#'   parameters, as [TMB::sdreport()] gives it.
#' * Each quantile column is `Estimate + qnorm(p) * Est.Error`.
#'
#' These values are not posterior summaries. The interval is symmetric
#' about the mode, because it uses the normal approximation of the
#' Laplace method. For posterior summaries, sample the model with
#' `frmtmb.sample::frm_sample()` and call `ranef()` on the draws.
#'
#' If the fit lost the standard error of a parameter that an effect
#' moves along (`summary()` lists these parameters), `Est.Error` and the
#' quantile columns of that effect are `NaN`, and `ranef()` warns.
#'
#' A fit with `quadrature = TRUE` or `importance =` has no conditional
#' covariance of the modes, so there `Est.Error` is `NaN`, with a
#' warning. A fit whose covariance the standard-error check repaired or
#' holds as a factor, and a whitened REML or `profile = TRUE` design,
#' read the joint covariance as predictions do: dense, up to
#' `options(frmtmb.ranef_dense_max = )` parameters (8000); above that
#' the columns are `NA`, with a warning. A fit with a random slope that
#' autoscale centers holds its covariance as a factor of the centered
#' coordinates; where the check repaired nothing, it reads the centered
#' joint precision by sparse solves, as a fit with nothing repaired does.
#'
#' @param object A `frmtmb_fit`.
#' @param summary,robust brms's arguments, in brms's positions so that a
#'   positional brms call asks the same question. brms answers
#'   `summary = FALSE` with the posterior draws and `robust = TRUE` with
#'   their median and MAD. A maximum-likelihood fit has no draws, so both
#'   are refused by name with the reason. The default of each is accepted
#'   and changes nothing.
#' @param probs The probabilities of the quantile columns, as in brms.
#'   Each column is the end of the Wald interval at that probability.
#' @param pars Optional coefficient names to keep, as brms's: `"x"`
#'   keeps the `x` coefficient of every group, a dpar's included
#'   (`sigma_x`). A group left with no coefficient is dropped.
#' @param groups Optional grouping factor names to keep. A name the
#'   model does not have keeps nothing.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A named list of arrays, one for each grouping factor. Each
#'   array has the dimensions levels, statistics and coefficients, as
#'   in brms. The list is KEYED BY THE GROUPING FACTOR, as brms and lme4
#'   key it (so `ranef(fit)$g` and `coef(fit)$g` name the same group),
#'   in brms's order. The coefficients use brms's names. Each array
#'   carries the labels of its blocks in a `"term"` attribute.
#'
#'   `as.data.frame()` gives the long form that broom.mixed-style code
#'   reads: one row for each level and coefficient, with the columns
#'   `grp` (the block), `term`, `level`, `condval` (the `Estimate`) and
#'   `condsd` (the `Est.Error`).
#'
#'   Several terms on ONE grouping factor are one array, as in brms and
#'   lme4, with the coefficients of each block side by side: `(1 | g) +
#'   (0 + x | g)` gives one `g` array with the coefficients `Intercept`
#'   and `x`, and `bf(y ~ x + (1 | g), sigma ~ (1 | g))` one with
#'   `Intercept` and `sigma_Intercept`. `$` and `[[` also take a block
#'   label and then return the coefficients of that block:
#'   `ranef(fit)[["sigma: 1 | g"]]`. Blocks on one factor whose levels
#'   differ (a response fitted on a `subset()` of the rows) stay
#'   separate entries under the name of the factor; the bare name is then
#'   refused, and the error gives the labels, rather than returning the
#'   first block. Positional indexing reaches every entry.
#'
#'   A model without group-level terms (the penalized coefficients of a
#'   smooth are brms's `s_` parameters, not group-level effects) is
#'   refused in brms's words. An exact or approximate `gp()` term is a
#'   group-level term here, where brms does not list it: its entry gives
#'   the field at each position, with the conditional standard deviation
#'   of the field in `Est.Error`.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#' # one array per grouping factor: levels, statistics, coefficients
#' re <- ranef(fit)
#' dim(re$g)
#' re$g[1:3, , "Intercept"]
#' attr(re$g, "term")                  # the block it came from
#' ranef(fit)[["1 | g"]][1:3, , 1]     # or by that label
#'
#' # the long form has the conditional SDs a caterpillar plot needs
#' rd <- as.data.frame(re)
#' head(rd)
#' with(rd[order(rd$condval), ],
#'      plot(condval, seq_along(condval), pch = 16,
#'           xlim = range(condval - 2 * condsd, condval + 2 * condsd),
#'           xlab = "conditional mode", ylab = "group"))
#' @rdname ranef
#' @aliases ranef
#' @export
ranef.frmtmb_fit <- function(object, summary = TRUE, robust = FALSE,
                             probs = c(0.025, 0.975), pars = NULL,
                             groups = NULL, ...) {
  require_structure_packages(object)
  ranef_refuse_condvar(...names())
  frm_check_dots(...)
  # brms's positions ahead of `...`: ranef(fit, FALSE) asks for brms's
  # draws, which a fit does not have
  fit_refuse_draws_args("ranef()", summary = summary, robust = robust)
  brms_prob_cols(probs)
  require_fitted(object, "ranef()")
  for (a in c("pars", "groups")) {
    v <- get(a)
    if (!is.null(v) && (!is.character(v) || anyNA(v))) {
      frm_stop("ranef(): `", a, "` must be a character vector of ",
               if (a == "pars") "coefficient" else "grouping factor",
               " names, not ", arg_desc(v), call. = FALSE)
    }
  }
  cvec <- coef_b(object)
  out <- list()
  # a gr(g, by = f) term is one entry over all levels of g, as in brms
  blocks <- by_merged_blocks(object$frame[["re_blocks"]])
  # brms's latent residuals are autocorrelation terms, not group-level
  # ones, and a smooth's penalized coefficients are brms's s_ parameters,
  # which its ranef() does not list either
  blocks <- Filter(function(bk) {
    !bk[["covstruct"]] %in% c("latres", "smooth")
  }, blocks)
  if (!length(blocks)) {
    # brms's words; this used to answer a smooth-only model with the
    # basis weights under the internal names s(x).1, ...
    frm_stop("The model does not contain group-level effects.",
             call. = FALSE)
  }
  # brms's id order, which the merge by grouping factor below keeps
  blocks <- blocks[order(brms_block_keys(object, blocks),
                         seq_along(blocks))]
  if (!is.null(groups)) {
    # brms's `groups`: the grouping factors to keep; a name that is none
    # of them keeps nothing, and brms returns the empty list
    blocks <- Filter(function(bk) {
      (bk[["group_name"]] %||% bk[["term_label"]]) %in% groups
    }, blocks)
  }
  sds <- re_block_condsd(object, blocks)
  keep_block <- rep(TRUE, length(blocks))
  for (i in seq_along(blocks)) {
    bk <- blocks[[i]]
    M <- t(matrix(cvec[bk[["c_idx"]]], nrow = bk[["dim"]]))
    S <- t(matrix(sds[[i]], nrow = bk[["dim"]]))
    # brms's coefficient names, which is what coef() puts on the same
    # columns: `Intercept`, not `(Intercept)`, and `sigma_Intercept` for
    # a block on sigma. A block brms has no r_ for (a reduced-rank
    # factor, a smooth basis) keeps the names it carries.
    rn <- bk[["cnms"]]
    bare <- rn
    if (brms_block_has_r(bk)) {
      bp <- tryCatch(brms_re_parts(object, bk), error = keep_missing(NULL))
      if (length(bp$rnames) == length(rn)) {
        rn <- bp$rnames
        bare <- bp$coef
      }
    }
    # brms's level names: a level of the group a:b is `a_b` there
    # (combine_groups()), as the draws' ranef() already names it
    lv <- brms_levels(bk)
    # brms keeps each level's by-level of gr(g, by = f) on its level
    # names (frame_re(): attr(levels, "by")), as the draws' ranef() does
    if (!is.null(bk[["by_split"]])) {
      attr(lv, "by") <- gsub("[[:space:]]+", "",
                             bk[["by_split"]][["level_by"]])
    }
    dimnames(M) <- list(lv, rn)
    # brms's `pars` names coefficients WITHOUT their dpar prefix
    # (`Intercept` selects `sigma_Intercept` too); a group left with no
    # coefficient is dropped, as brms drops it
    sel <- if (is.null(pars)) seq_along(rn) else {
      which(bare %in% pars | rn %in% pars)
    }
    if (!length(sel)) {
      keep_block[i] <- FALSE
      next
    }
    A <- brms_summary_array(M[, sel, drop = FALSE], S[, sel, drop = FALSE],
                            probs)
    # subsetting drops the attributes of the level names; put "by" back
    if (!is.null(attr(lv, "by"))) {
      dn <- dimnames(A)
      attr(dn[[1L]], "by") <- attr(lv, "by")
      dimnames(A) <- dn
    }
    # the block's own label stays reachable: it is what VarCorr() keys
    # by and the only thing that tells two blocks on one factor apart
    attr(A, "term") <- bk[["term_label"]]
    # appended, then named: `out[[label]] <- A` would DROP a block whose
    # key repeats ((1 | g) in mu and in sigma both key the factor g)
    out[[length(out) + 1L]] <- A
  }
  # keyed by the GROUPING FACTOR, as brms and lme4 key it, and as this
  # package's own coef() already did: ranef(fit)$Subject used to be NULL
  # in a model where coef(fit)$Subject was a data frame
  names(out) <- vapply(blocks[keep_block], function(bk) {
    bk[["group_name"]] %||% bk[["term_label"]]
  }, "")
  structure(ranef_merge_groups(out), class = "ranef_frmtmb")
}

#' ranef()'s refusal of lme4's and its own former `condVar`, which names
#' where the conditional standard deviations went: the generic "no
#' argument" error left a user of the documented argument with nothing.
#'
#' @noRd
ranef_refuse_condvar <- function(nms) {
  if (!"condVar" %in% nms) return(invisible(NULL))
  frm_stop("ranef() has no argument `condVar`: it returns brms's arrays, ",
           "and the conditional standard deviations are their Est.Error ",
           "column, ranef(fit)$g[, \"Est.Error\", ]. as.data.frame() of ",
           "ranef() gives them as condsd", call. = FALSE,
           class = "frmtmb_ranef_condvar")
}

#' The rows of the Jacobian of a block's displayed coefficients
#' (`cvec[bk$c_idx]`, in that order) over the whole joint parameter
#' vector of `jc` (get_joint_cov()), sparse. `NULL` where the joint
#' covariance has no `b` (an objective that integrates the random
#' effects out).
#'
#' A block whose coefficients are its `b` entries has the identity. An
#' `rr`, exact `gp()` or esicar block goes through `d cvec / d (b,
#' theta)`, the columns predictions read (sm_delta_cols()), so the
#' standard error of an effect is the one of the curve it adds to.
#'
#' @noRd
re_block_jac <- function(object, bk, jc, rrj = NULL) {
  P <- length(jc$names)
  n <- length(bk[["c_idx"]])
  b_pos <- which(jc$names == "b")
  if (!length(b_pos)) return(NULL)
  if (block_b_positionwise(bk)) {
    return(Matrix::sparseMatrix(i = seq_len(n), j = b_pos[bk[["b_idx"]]],
                                x = 1, dims = c(n, P)))
  }
  d <- sm_delta_cols(object, matrix(0, n, 0L), integer(0),
                     Matrix::Diagonal(n), bk, b_pos,
                     which(jc$names == "theta"), rrj)
  A <- methods::as(Matrix::Matrix(as.matrix(d$A), sparse = TRUE),
                   "CsparseMatrix")
  ok <- which(!is.na(d$coef_pos))
  if (!length(ok)) return(Matrix::sparseMatrix(i = integer(0),
                                               j = integer(0),
                                               x = numeric(0),
                                               dims = c(n, P)))
  S <- Matrix::sparseMatrix(i = seq_along(ok), j = d$coef_pos[ok], x = 1,
                            dims = c(length(ok), P))
  A[, ok, drop = FALSE] %*% S
}

#' `diag(G V G')` for the rows of a sparse `G` over the whole joint
#' vector of `jc`, and which rows move along a direction the fit lost
#' (jc_nonest()), whose variance is then NaN.
#'
#' The rows go through in chunks, each against the block of `V` that
#' its own positions span: one group of thousands of levels would
#' otherwise form a levels-by-levels product.
#'
#' @noRd
re_joint_rowvar <- function(jc, G) {
  n <- nrow(G)
  v <- numeric(n)
  step <- 256L
  for (s in seq(1L, n, by = step)) {
    r <- s:min(n, s + step - 1L)
    Gr <- G[r, , drop = FALSE]
    used <- which(Matrix::colSums(abs(Gr)) > 0)
    if (!length(used)) next
    v[r] <- as.numeric(jc_rowvar(jc, as.matrix(Gr[, used, drop = FALSE]),
                                 used))
  }
  v <- pmax(v, 0)
  bad <- jc_nonest(jc, G, seq_len(ncol(G)))
  v[bad] <- NaN
  attr(v, "bad") <- bad
  v
}

#' Where ranef() and coef() read the covariance of the modes from, as a
#' context whose `names` are the components of the joint vector (the
#' rows of the joint precision), or `NULL` when there is none to read.
#'
#' The dense joint covariance costs `8 P^2` bytes for `P` joint
#' parameters, and a group of 10000 levels made ranef() take 1.7 GB and
#' coef() 2.4 GB where the modes alone took 0.2 GB.
#' So a fit whose covariance is the plain inverse of its
#' joint precision `Q` reads `Q` itself (route "sparse",
#' re_sparse_rowvar()): the variance of a mode is sdreport()'s
#' `diag.cov.random`, and its covariance with a population-level
#' coefficient is one column of `Q^-1`, a sparse solve per coefficient.
#'
#' Every other fit keeps get_joint_cov() (route "jc"), for the reason
#' that function has: one whose standard-error check repaired the
#' covariance (`se_lost`, `cov_fixed_prop`) or holds it as a factor
#' (`cov_fixed_root`), and one on a whitened design (`beta_whiten`,
#' `joint_root`). On the last, solving the natural `Q` lost digits with
#' no warning: coef()'s Est.Error was 1.2e-4 off the factor's on a
#' degree-9 raw polynomial under REML.
#' get_joint_cov() holds a latent residual's covariance, and a
#' whitened design's above joint_root_limit(), sparse; any other is
#' dense, up to re_dense_max() parameters. A `Q` that does not factor
#' goes to route "jc" too. Route "nob" is an objective with no random
#' effects in its covariance.
#'
#' A fit with a centered random slope (autoscale) is read through
#' sdr_joint_of(), so every route reads the centered joint precision.
#' Where nothing was repaired it takes route "sparse" although it holds
#' its outer covariance as a factor (`cov_fixed_root`, prefit_cov()):
#' that factor is the centered covariance's, not a repair. The route
#' solves the centered precision `Qc` itself, with `V = K Qc^-1 K'`: the
#' mapped `Q` in the user's coordinates is the matrix that centering
#' exists to avoid inverting.
#'
#' @noRd
re_cov_ctx <- function(object) {
  # through sdr_joint_of(): on a centered fit `jointPrecision`,
  # `joint_root`, `diag.cov.random` and `joint_center` are the user
  # tape's until its first reader fills them
  sdr <- tryCatch(sdr_joint_of(object), error = keep_missing(NULL))
  if (is.null(sdr)) return(NULL)
  if (isTRUE(sdr$joint_lossy)) joint_lossy_warn(object)
  held <- length(frame_latres(object$frame)) > 0L ||
    isTRUE(jcs_white_wanted(object))
  # a centered fit's outer factor (prefit_cov()) and dense joint factor
  # are the centered covariance's, not a repair, and its exact joint is
  # K Qc^-1 K': read through route "sparse", 0.00 s against 32.6 s for
  # the dense route at 3000 groups, equal to 1.8e-9
  centered <- re_centered_exact(object, sdr)
  # the same test get_joint_cov() repairs by, plus a whitened design,
  # whose covariance the factor carries
  other <- length(sdr$se_lost) > 0L || !is.null(sdr$cov_fixed_prop) ||
    (!centered && (!is.null(sdr$cov_fixed_root) ||
                     !is.null(sdr$joint_root))) ||
    !is.null(object$beta_whiten)
  if (!held && !other) {
    # a centered fit's route reads Qc, not the mapped Q, so the check
    # joint_precision() makes of a reader that inverts the mapped Q
    # (joint_reader_check(), a dense inverse: 31.6 of 35.7 s of ranef()
    # at 3000 groups) is not this reader's; the
    # lost centering was said above (joint_lossy_warn())
    Q <- if (centered) sdr$jointPrecision else {
      tryCatch(joint_precision(object), error = keep_missing(NULL))
    }
    if (is.null(Q) || !any(rownames(Q) == "b")) {
      return(list(route = "nob", names = character(0)))
    }
    Q <- methods::as(Q, "CsparseMatrix")
    # a centered fit's Q is the centered precision mapped back, and its
    # inverse in the user's coordinates loses what centering kept; the
    # exact form is V = K Qc^-1 K' (sdr_centered_joint())
    cen <- sdr$joint_center
    # only a fit re_centered_exact() passed reads Qc; [[ ]], as `cen$K`
    # partly matches `Ki` where `K` is absent
    K <- if (centered) cen[["K"]]
    # CHOLMOD warns before it fails on a Q that is not positive definite;
    # such a fit falls to route "jc" below, and the warning is not the
    # user's
    L <- tryCatch(if (is.null(K)) {
      Matrix::Cholesky(Q, LDL = FALSE)
    } else {
      Matrix::Cholesky(Matrix::forceSymmetric(cen$Qc), LDL = FALSE)
    }, warning = function(w) NULL, error = function(e) NULL)
    if (!is.null(L)) {
      nm <- rownames(Q)
      dv <- rep(NA_real_, length(nm))
      bq <- which(nm == "b")
      br <- which(names(sdr$par.random) == "b")
      if (length(bq) == length(br)) {
        dv[bq] <- pmax(sdr$diag.cov.random[br], 0)
      }
      return(list(route = "sparse", names = nm, L = L, K = K, dvar = dv))
    }
  }
  # a whitened design with nothing repaired: get_joint_cov() would form
  # V = root root' (joint_cov_whole()), and this route reads only the
  # factor. Formed and dropped on every call, it took 7.9 of 22 s of
  # coef() at 3990 levels
  root <- sdr$joint_root
  if (!held && !is.null(root) && !length(attr(root, "rows")) &&
        !length(sdr$se_lost) && is.null(sdr$cov_fixed_root) &&
        is.null(sdr$cov_fixed_prop)) {
    Q <- tryCatch(joint_precision(object), error = keep_missing(NULL))
    if (!is.null(Q) && nrow(root) == nrow(Q)) {
      if (!any(rownames(Q) == "b")) {
        return(list(route = "nob", names = character(0)))
      }
      return(list(route = "jc", V = NULL, names = rownames(Q), root = root,
                  null = NULL, flat = NULL, units = NULL,
                  lost_pos = integer(0), Vrest = NULL, lost_why = NULL,
                  limit_range = NULL))
    }
  }
  if (!held && length(object$obj$env$par) > re_dense_max()) {
    frm_warning("ranef() and coef() read the covariance of this fit as ",
                "one dense matrix of ", length(object$obj$env$par),
                " parameters (its standard-error check repaired it or holds ",
                "it as a factor, or its joint precision does not factor), ",
                "above the limit of ",
                re_dense_max(), "; their Est.Error and quantile columns ",
                "are NA. options(frmtmb.ranef_dense_max = ) moves the limit",
                call. = FALSE, class = "frmtmb_ranef_dense")
    return(NULL)
  }
  jc <- re_joint_cov(object)
  if (is.null(jc)) return(NULL)
  if (!any(jc$names == "b")) return(list(route = "nob", names = character(0)))
  c(list(route = "jc"), jc)
}

#' Does ranef()'s route read a centered fit's exact joint, `K Qc^-1 K'`
#' (re_cov_ctx(), route "sparse")? Yes where the fit has a centered joint
#' and nothing repaired it, on a design that is not whitened and has no
#' latent residual (both go to route "jc" whatever else holds).
#' joint_lossy_warn() asks it too, so that its message names ranef() and
#' coef() only where they read the lossy joint.
#'
#' The route needs `K` in the dimensions of the joint precision and a
#' `Qc` that factors. Without either it would factor the mapped `Q` in
#' the user's coordinates with no reader check, or fall to route "jc",
#' while joint_lossy_warn() said ranef() kept its digits.
#' So both are part of the answer, and
#' such a fit takes the routes of a fit that is not centered. Before, a
#' missing `K` was not seen at all: `cen$K` matched `cen$Ki` partly, and
#' the route solved with `Ki`.
#'
#' @noRd
re_centered_exact <- function(object, sdr) {
  cen <- sdr$joint_center
  if (is.null(cen$Qc) || length(sdr$se_lost) ||
        !is.null(sdr$cov_fixed_prop) || !is.null(object$beta_whiten) ||
        length(frame_latres(object$frame))) {
    return(FALSE)
  }
  # [[ ]], not $: `cen$K` partly matches `Ki` where `K` is absent
  if (!identical(dim(cen[["K"]]), dim(sdr$jointPrecision))) return(FALSE)
  # CHOLMOD warns, then fails, on a Qc that is not positive definite
  L <- tryCatch(Matrix::Cholesky(Matrix::forceSymmetric(cen$Qc),
                                 LDL = FALSE),
                warning = function(w) NULL, error = function(e) NULL)
  !is.null(L)
}

#' The largest number of joint parameters for which ranef() and coef()
#' form the dense joint covariance of a repaired fit: 8000 is 512 MB.
#'
#' @noRd
re_dense_max <- function() getOption("frmtmb.ranef_dense_max", 8000L)

#' get_joint_cov() without leaving it in the fit's cache: a dense `V`
#' kept there goes into saveRDS() of the fit (194 MB at 5000 levels).
#'
#' @noRd
re_joint_cov <- function(object) {
  cache <- object$cache
  had <- is.environment(cache) && !is.null(cache$Vjoint)
  jc <- tryCatch(get_joint_cov(object), error = keep_missing(NULL))
  if (is.environment(cache) && !had &&
        exists("Vjoint", envir = cache, inherits = FALSE)) {
    rm("Vjoint", envir = cache)
  }
  jc
}

#' `diag(G V G')` for the rows of a sparse `G` over the joint vector of a
#' re_cov_ctx(), with attribute `bad` marking the rows that move along a
#' lost direction (NaN). See re_joint_rowvar() and re_sparse_rowvar().
#'
#' @noRd
re_rowvar <- function(ctx, G) {
  if (identical(ctx[["route"]], "sparse")) return(re_sparse_rowvar(ctx, G))
  re_joint_rowvar(ctx, G)
}

#' `diag(G V G')` with `V = Q^-1`, never formed. A row that reads at most
#' one mode `b_j` with weight `s`, beside population-level positions `o`
#' with weights `g_o`, has the variance `g_o' V_oo g_o + 2 s g_o' V_oj +
#' s^2 V_jj`: `V_jj` is sdreport()'s `diag.cov.random`, and `V_o.` is
#' `Q^-1 E_o`, one sparse solve per position in `o`. A row that reads
#' several modes (an `rr`, exact `gp()` or esicar block) solves for every
#' position it reads, up to re_dense_max() of them; past that its
#' variance is NA, with a warning.
#'
#' @noRd
re_sparse_rowvar <- function(ctx, G) {
  G <- methods::as(G, "CsparseMatrix")
  n <- nrow(G)
  v <- rep(NA_real_, n)
  isb <- ctx[["names"]] == "b"
  P <- length(isb)
  nb <- as.numeric(Matrix::rowSums(G[, isb, drop = FALSE] != 0))
  L <- ctx[["L"]]
  K <- ctx[["K"]]
  solve_cols <- function(cols) {
    E <- Matrix::sparseMatrix(i = cols, j = seq_along(cols), x = 1,
                              dims = c(P, length(cols)))
    if (is.null(K)) return(as.matrix(Matrix::solve(L, E, system = "A")))
    as.matrix(K %*% Matrix::solve(L, Matrix::crossprod(K, E),
                                  system = "A"))
  }
  r1 <- which(nb <= 1)
  if (length(r1)) {
    G1 <- G[r1, , drop = FALSE]
    Go <- G1[, !isb, drop = FALSE]
    o <- which(!isb)[as.numeric(Matrix::colSums(abs(Go))) > 0]
    t1 <- numeric(length(r1))
    X <- NULL
    go <- NULL
    if (length(o)) {
      X <- solve_cols(o)
      go <- as.matrix(G1[, o, drop = FALSE])
      t1 <- rowSums((go %*% X[o, , drop = FALSE]) * go)
    }
    tb <- methods::as(G1[, isb, drop = FALSE], "TsparseMatrix")
    rows <- tb@i + 1L
    pos <- which(isb)[tb@j + 1L]
    s <- tb@x
    t2 <- numeric(length(r1))
    t3 <- numeric(length(r1))
    if (length(rows)) {
      t3[rows] <- s^2 * ctx[["dvar"]][pos]
      if (!is.null(X)) {
        t2[rows] <- 2 * s * rowSums(go[rows, , drop = FALSE] *
                                      X[pos, , drop = FALSE])
      }
    }
    v[r1] <- t1 + t2 + t3
  }
  rm_ <- which(nb > 1)
  if (length(rm_)) {
    Gm <- G[rm_, , drop = FALSE]
    S <- which(as.numeric(Matrix::colSums(abs(Gm))) > 0)
    if (length(S) > re_dense_max()) {
      frm_warning(length(rm_), " random-effect values read a block of ",
                  length(S), " correlated parameters, above the limit of ",
                  re_dense_max(), "; their Est.Error and quantile columns ",
                  "are NA. options(frmtmb.ranef_dense_max = ) moves the ",
                  "limit", call. = FALSE, class = "frmtmb_ranef_dense")
    } else {
      X <- solve_cols(S)
      gs <- as.matrix(Gm[, S, drop = FALSE])
      v[rm_] <- rowSums((gs %*% X[S, , drop = FALSE]) * gs)
    }
  }
  v <- pmax(v, 0)
  attr(v, "bad") <- rep(FALSE, n)
  v
}

#' The conditional standard deviation of every displayed coefficient of
#' each block, `cvec[bk$c_idx]` order, from the joint covariance: the
#' `Est.Error` of ranef(). One warning for the whole call names the
#' effects whose standard error is lost (se_pred_warn()), and one an
#' objective with no conditional covariance of the effects.
#'
#' @noRd
re_block_condsd <- function(object, blocks) {
  na <- lapply(blocks, function(bk) rep(NA_real_, length(bk[["c_idx"]])))
  if (!length(blocks)) return(na)
  if (re_no_condsd(object)) {
    re_warn_no_condsd()
    return(lapply(na, function(v) rep(NaN, length(v))))
  }
  jc <- re_cov_ctx(object)
  if (is.null(jc)) return(na)
  if (!any(jc$names == "b")) {
    re_warn_no_condsd()
    return(lapply(na, function(v) rep(NaN, length(v))))
  }
  rrj <- if (!all(vapply(blocks, block_b_positionwise, TRUE))) {
    rr_jacobians(object)
  }
  Gs <- lapply(blocks, re_block_jac, object = object, jc = jc, rrj = rrj)
  v <- re_rowvar(jc, do.call(rbind, Gs))
  se_pred_warn(attr(v, "bad"), "random-effect modes")
  split(sqrt(as.numeric(v)),
        rep(seq_along(blocks), vapply(Gs, nrow, 1L)))
}

#' Whether a fit's objective integrates the random effects out by
#' nested quadrature, whose tape carries no random effect: the joint
#' covariance sdreport() gives there is not that of the modes, which
#' come from an inner solve.
#'
#' @noRd
re_no_condsd <- function(object) !is.null(object[["quad_nested"]])

#' The warning of ranef() and coef() on an objective that integrates the
#' random effects out, so that the joint covariance has no block of
#' them: the modes come from an inner solve, and their standard errors
#' are NaN rather than those of the fixed part alone.
#'
#' @noRd
re_warn_no_condsd <- function() {
  frm_warning("The fitted objective integrates the random effects out ",
              "(quadrature = TRUE or importance =), so ",
              "its covariance has no block of them. The modes come from an ",
              "inner solve; their Est.Error and quantile columns are NaN. ",
              "Refit with neither for the conditional standard deviations",
              call. = FALSE, class = "frmtmb_modes_no_condsd")
}

#' One array per grouping factor, as brms's `ranef()` and lme4's give
#' it: the blocks on one factor (`(1 | g) + (0 + x | g)`, or `(1 | g)` in
#' `mu` and in `sigma`) side by side along the coefficients, in brms's
#' id order. This used to be one entry per block, so `ranef(fit)$g` of a
#' distributional model was refused as ambiguous where brms answers it.
#'
#' The merged array keeps every block's label in its `"term"` attribute
#' and the number of coefficients each contributes in `"term_ncol"`, so
#' `[["sigma: 1 | g"]]` still reaches one block (`ranef_pick()`) and
#' `as.data.frame()` still names the block of each row. Blocks whose
#' levels differ (a `subset()` response) or whose coefficients would
#' share a name stay apart, under the factor's name.
#'
#' @noRd
ranef_merge_groups <- function(out) {
  nm <- names(out)
  res <- list()
  rn <- character(0)
  for (g in unique(nm)) {
    idx <- which(nm == g)
    arrs <- out[idx]
    lv <- dimnames(arrs[[1L]])[[1L]]
    cn <- unlist(lapply(arrs, function(A) dimnames(A)[[3L]]),
                 use.names = FALSE)
    same <- all(vapply(arrs, function(A) identical(dimnames(A)[[1L]], lv),
                       TRUE))
    if (length(idx) == 1L || !same || anyDuplicated(cn)) {
      res <- c(res, unname(arrs))
      rn <- c(rn, nm[idx])
      next
    }
    tl <- vapply(arrs, function(A) attr(A, "term") %||% NA_character_, "")
    A <- re_bind3(arrs)
    attr(A, "term") <- unname(tl)
    attr(A, "term_ncol") <- unname(vapply(arrs, function(A) dim(A)[3L], 1L))
    res[[length(res) + 1L]] <- A
    rn <- c(rn, g)
  }
  names(res) <- rn
  res
}

#' Arrays of one shape in their first two dimensions, bound along the
#' third, with only `dim` and `dimnames` kept.
#'
#' @noRd
re_bind3 <- function(arrs) {
  d <- dim(arrs[[1L]])
  dn <- dimnames(arrs[[1L]])
  k <- vapply(arrs, function(A) dim(A)[3L], 1L)
  array(unlist(lapply(arrs, as.vector), use.names = FALSE),
        c(d[1L], d[2L], sum(k)),
        dimnames = list(dn[[1L]], dn[[2L]],
                        unlist(lapply(arrs, function(A) dimnames(A)[[3L]]),
                               use.names = FALSE)))
}

#' The block label of each coefficient of one `ranef()` array.
#'
#' @noRd
ranef_col_terms <- function(M) {
  tl <- attr(M, "term")
  if (is.null(tl)) return(NULL)
  rep(tl, attr(M, "term_ncol") %||% dim(M)[3L])
}

#' The coefficients of one block of a merged `ranef()` array.
#'
#' @noRd
ranef_block_cols <- function(M, label) {
  keep <- which(ranef_col_terms(M) == label)
  out <- M[, , keep, drop = FALSE]
  attr(out, "term") <- label
  out
}

#' Blocks that share a grouping factor stay addressable.
#'
#' 0.52.0 re-keyed this list by the GROUPING FACTOR, which is brms's and
#' lme4's key and the one `coef()` already used. That is the right key
#' and it does not change here. What it left behind is a list whose
#' names repeat: three `(1 | id)` terms on three nonlinear parameters
#' are three entries all called `id`, and `[["id"]]` reached the first
#' of them silently - a wrong answer rather than an error, and no
#' spelling reached the other two at all.
#'
#' So the KEY grows a second accepted form rather than the list changing
#' shape: the block label, which is what `attr(blk, "term")` carries,
#' and what `as.data.frame()` puts in `grp`.
#' A grouping factor is addressed as before. Since the blocks on one
#' factor are merged into one matrix (`ranef_merge_groups()`), a block
#' label returns that block's columns; a factor still left with several
#' entries (blocks whose levels differ) is refused by name. Positional
#' indexing is untouched, so `print()`, `as.data.frame()` and
#' frmtmb.sample's `ranef.frmtmb_draws()` - all of which index by
#' position on purpose - go through the fast path.
#'
#' @noRd
ranef_pick <- function(x, i) {
  y <- unclass(x)
  hit <- which(names(y) == i)
  if (length(hit) == 1L) return(list(found = TRUE, value = y[[hit]]))
  ti <- which(vapply(y, function(m) i %in% attr(m, "term"), TRUE))
  if (length(ti) == 1L) {
    M <- y[[ti]]
    if (length(attr(M, "term")) > 1L) M <- ranef_block_cols(M, i)
    return(list(found = TRUE, value = M))
  }
  if (length(hit) > 1L) {
    tl <- vapply(y[hit], function(m) {
      paste(attr(m, "term") %||% NA_character_, collapse = "\", \"")
    }, "")
    frm_stop("ranef() has ", length(hit), " random-effect blocks on ",
             "grouping factor '", i, "', so '", i, "' does not name one of ",
             "them. Address a block by its term label - ",
             paste0("[[\"", tl, "\"]]", collapse = ", "),
             " - or by position. The label is also each block's \"term\" ",
             "attribute and the `grp` column of as.data.frame()",
             call. = FALSE)
  }
  list(found = FALSE, value = NULL)
}

#' @export
`[[.ranef_frmtmb` <- function(x, i, ...) {
  if (!is.character(i) || length(i) != 1L) return(unclass(x)[[i, ...]])
  got <- ranef_pick(x, i)
  if (got$found) return(got$value)
  # whatever base does with a name this list does not carry, which on a
  # list is NULL rather than an error
  unclass(x)[[i, ...]]
}

#' @export
`$.ranef_frmtmb` <- function(x, name) {
  got <- ranef_pick(x, name)
  if (got$found) return(got$value)
  y <- unclass(x)
  # base `$` on a list partial-matches and returns NULL for a miss;
  # keep both, or a name that used to work would silently become NULL
  j <- pmatch(name, names(y))
  if (is.na(j)) NULL else y[[j]]
}

#' @export
print.ranef_frmtmb <- function(x, ...) {
  frm_check_dots(...)
  for (i in seq_along(x)) {           # by position: names can repeat
    tl <- attr(x[[i]], "term")
    cat("$", names(x)[i],
        if (!is.null(tl)) paste0("   (", paste(tl, collapse = ", "), ")"),
        "\n", sep = "")
    M <- x[[i]]
    attr(M, "term") <- attr(M, "term_ncol") <- NULL
    print(M)
    cat("\n")
  }
  invisible(x)
}

#' @export
as.data.frame.ranef_frmtmb <- function(x, ...) {
  frm_check_dots(...)
  rows <- lapply(seq_along(x), function(i) {   # by position: see print()
    A <- x[[i]]
    n <- dim(A)[1L]
    k <- dim(A)[3L]
    # `grp` names the BLOCK, which is what tells two terms on one factor
    # apart; the list itself is keyed by the factor, brms's and lme4's
    # key, so the two are not the same string any more
    nm <- ranef_col_terms(A) %||% rep(names(x)[i], k)
    lv <- dimnames(A)[[1L]] %||% as.character(seq_len(n))
    data.frame(
      grp = rep(nm, each = n),
      term = rep(dimnames(A)[[3L]], each = n),
      level = rep(lv, k),
      condval = as.vector(A[, "Estimate", ]),
      condsd = as.vector(A[, "Est.Error", ])
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @export
as.data.frame.VarCorr_frmtmb <- function(x, ...) {
  frm_check_dots(...)
  rows <- list()
  # by position, not by name: two blocks can share a term label (an
  # animal model's (1 | gr(id, cov = A)) and its permanent-environment
  # (1 | id) both deparse to "1 | id"), and x[[nm]] would then return
  # the first block once per duplicate name
  for (i in seq_along(x)) {
    nm <- names(x)[i]
    V <- x[[i]]
    sds <- sqrt(diag(V))
    cn <- colnames(V)
    for (i in seq_along(sds)) {
      rows[[length(rows) + 1L]] <- data.frame(
        grp = nm, var1 = cn[i], var2 = NA_character_,
        vcov = V[i, i], sdcor = sds[i]
      )
    }
    if (ncol(V) > 1L) {
      C <- stats::cov2cor(V)
      for (i in seq_len(ncol(V) - 1L)) {
        for (j in seq(i + 1L, ncol(V))) {
          rows[[length(rows) + 1L]] <- data.frame(
            grp = nm, var1 = cn[i], var2 = cn[j],
            vcov = V[i, j], sdcor = C[i, j]
          )
        }
      }
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' The covariance matrix of every random-effect block, one per block in
#' block order and named by term label, at a given `theta`.
#'
#' This is what `VarCorr()` returned before it took brms's shape, and it
#' is still what the printed fit, `summary()` and the singularity check
#' read: a covariance matrix per BLOCK is the natural unit for those,
#' while brms's `VarCorr()` is keyed by GROUP. A smooth, GP, CAR or SPDE
#' block contributes its one variance under its own label, as before.
#'
#' @noRd
varcorr_matrices <- function(fit, theta = fit$estimates[["theta"]]) {
  th <- theta
  out <- lapply(fit$frame[["re_blocks"]], function(bk) {
    if (bk[["covstruct"]] == "smooth") {
      # one smoothing variance; the k x k identity blowup is noise
      matrix(exp(th[bk[["theta_idx"]]])^2, 1, 1,
             dimnames = list("sd(wiggle)", "sd(wiggle)"))
    } else if (bk[["covstruct"]] %in% c("gp", "hsgp")) {
      # marginal GP sd; the range lives in confint_varcorr
      matrix(exp(th[bk[["theta_idx"]][1]])^2, 1, 1,
             dimnames = list("sd(gp)", "sd(gp)"))
    } else {
      V <- cs_entry(bk[["covstruct"]])$vcov(th[bk[["theta_idx"]]],
        bk)
      if (is_student_block(bk)) {
        # On a gr(dist = "student") block this is the SCALE matrix, not
        # the covariance: brms names the same quantity `sd_<group>__...`
        # and frmtmb keeps that name, so the matrix is tagged instead of
        # silently converted. The variance is `nu/(nu-2)` times it.
        attr(V, "dist_nu") <- bk[["dist_nu"]]
      }
      V
    }
  })
  names(out) <- vapply(fit$frame[["re_blocks"]], `[[`, "", "term_label")
  structure(out, class = "VarCorr_frmtmb")
}

#' The layout of brms's `VarCorr()` for a fit: one entry per grouping
#' factor, in first-appearance order, then `residual__`.
#'
#' Each group entry is keyed by brms's group name (`brms_group_name()`,
#' `g:h2` for an interaction) and lists its coefficient names (brms's
#' `rnames`, `brms_re_rnames()`), which block each came from and at which
#' position, and whether any block in it carries correlations. Blocks on
#' one factor merge, as brms merges every term on a group; a coefficient
#' given twice on one group is refused when the model is assembled, as
#' brms refuses it. Smooth, GP, CAR and SPDE blocks are not in brms's
#' `VarCorr()` and are not here; [confint_varcorr()] reports them.
#'
#' `residual__` follows `brms:::VarCorr.brmsfit()`. On a univariate
#' model it is there when `sigma` is a parameter nobody wrote a formula
#' for, one row named by brms's `bterms$resp`, which is `""`. On a
#' multivariate model it is there when at least one response has such a
#' `sigma` and no response predicts it: one row per such response, named
#' by the response, with the residual correlations when `rescor = TRUE`.
#'
#' @noRd
varcorr_layout <- function(fit) {
  groups <- list()
  # brms's id order, so the groups come as brms lists them (and the
  # draws' ranef(), which reads this layout, too)
  for (bi in brms_block_order(fit)) {
    bk <- fit$frame[["re_blocks"]][[bi]]
    if (cs_is_field(bk)) {
      next
    }
    rn <- brms_re_rnames(fit, bk)
    key <- brms_group_name(bk)
    g <- groups[[key]] %||% list(rnames = character(0), block = integer(0),
                                 pos = integer(0), cor = FALSE,
                                 bylev = integer(0))
    g$rnames <- c(g$rnames, rn)
    g$block <- c(g$block, rep(bi, length(rn)))
    g$pos <- c(g$pos, seq_along(rn))
    by <- bk[["by"]]
    g$bylev <- c(g$bylev, rep(if (is.null(by)) NA_integer_ else {
      match(by$level, by$levels)
    }, length(rn)))
    g$cor <- g$cor || block_has_cor(bk)
    groups[[key]] <- g
  }
  for (key in names(groups)) {
    # brms's get_rnames() lists a by-split group by-level first, every
    # term's coefficients within one by-level, where the blocks come
    # term first
    g <- groups[[key]]
    if (!anyNA(g$bylev)) {
      o <- order(g$bylev, seq_along(g$bylev))
      for (el in c("rnames", "block", "pos")) g[[el]] <- g[[el]][o]
    }
    g$bylev <- NULL
    groups[[key]] <- g
  }
  list(groups = groups, residual = varcorr_residual_layout(fit))
}

#' brms's `residual__` entry of `VarCorr()`, see `varcorr_layout()`:
#' the coefficient positions of the natural-scale `sigma` rows, their
#' inverse links, the row names, and whether residual correlations
#' follow. `NULL` when brms has no such entry.
#'
#' @noRd
varcorr_residual_layout <- function(fit) {
  tab <- brms_coef_table(fit)
  is_sigma <- tab$dpar %in% "sigma"
  simple <- which(is_sigma & tab$natural)
  if (!length(simple)) return(NULL)
  mv <- length(fit$spec$responses) > 1L
  if (!mv) {
    return(list(rnames = "", pos = simple[1L],
                linkinv = attr(tab, "linkinv")[simple[1L]], rescor = FALSE))
  }
  # brms: any simple sigma and no predicted one
  if (any(is_sigma & !tab$natural)) return(NULL)
  list(rnames = brms_stan_name(tab$resp[simple]), pos = simple,
       linkinv = attr(tab, "linkinv")[simple],
       rescor = isTRUE(fit$spec$rescor) &&
         length(simple) == length(fit$spec$responses))
}

#' The numbers behind brms's `VarCorr()` at one parameter vector, in
#' the `hyp_vals_only()` layout: per entry of `varcorr_layout()`, the
#' standard deviations and, when the group has correlations, the full
#' correlation and covariance matrices. A pair of coefficients from two
#' different blocks is uncorrelated by construction, which is the 0
#' brms fills in for a correlation it does not find.
#'
#' @noRd
varcorr_values <- function(fit, vals, comp, layout = varcorr_layout(fit)) {
  th <- vals[comp == "theta"]
  mats <- if (length(layout$groups)) varcorr_matrices(fit, th) else list()
  out <- list()
  for (key in names(layout$groups)) {
    g <- layout$groups[[key]]
    K <- length(g$rnames)
    S <- matrix(0, K, K)
    for (i in seq_len(K)) {
      for (j in seq_len(K)) {
        if (g$block[i] == g$block[j]) {
          S[i, j] <- mats[[g$block[i]]][g$pos[i], g$pos[j]]
        }
      }
    }
    sd <- sqrt(diag(S))
    e <- list(sd = sd)
    if (g$cor) {
      C <- S / tcrossprod(sd)
      diag(C) <- 1
      e$cor <- C
      e$cov <- S
    }
    out[[key]] <- e
  }
  if (!is.null(r <- layout$residual)) {
    cf <- c(vals[comp == "beta"], vals[comp == "betad"])
    sd <- vapply(seq_along(r$pos), function(i) {
      r$linkinv[[i]](cf[r$pos[i]])
    }, 1)
    e <- list(sd = sd)
    if (r$rescor) {
      C <- us_chol_cor(vals[comp == "thetar"], length(sd))
      # exactly 1, so the diagonal's error is exactly 0 as in a group
      diag(C) <- 1
      e$cor <- C
      e$cov <- C * tcrossprod(sd)
    }
    out[["residual__"]] <- e
  }
  out
}

#' Extract random-effect standard deviations and correlations
#'
#' brms's `VarCorr()`, with frequentist content. The return value is a
#' list with one entry per GROUPING FACTOR, named by the factor as brms
#' and lme4 name it (`"patient"`, not the term label `"1 | patient"`),
#' followed by `residual__` when `sigma` is a parameter nobody wrote a
#' formula for (one row per response on a multivariate model, with the
#' residual correlations under `rescor = TRUE`). Each entry has:
#'
#' - `sd`: a matrix with one row per coefficient and the columns
#'   `Estimate`, `Est.Error` and one quantile column per `probs`
#'   (`Q2.5`, `Q97.5`);
#' - `cor` and `cov`, when the group has correlations: arrays of
#'   `coefficient x statistic x coefficient`, the same statistics.
#'
#' The names are brms's: the entry is the group as brms spells it
#' (`g:h` for an interaction), and the coefficients are `Intercept`, `x`,
#' and for a distributional or nonlinear parameter `sigma_Intercept`, as
#' in `sd_<group>__sigma_Intercept`.
#'
#' @section What the columns mean on a maximum-likelihood fit:
#' brms summarizes posterior draws. A fit has one estimate and its
#' sampling distribution, so the same columns carry:
#'
#' - `Estimate`: the maximum-likelihood (or REML) estimate.
#' - `Est.Error`: its delta-method standard error, from the joint
#'   covariance of the covariance parameters ([vcov()] with
#'   `full = TRUE`).
#' - `Q<p>`: the Wald quantile `Estimate + qnorm(p) * Est.Error`, on the
#'   natural scale. That is the interval [hypothesis()] reports for the
#'   same quantity. It can cross zero for a standard deviation near its
#'   boundary; [confint_varcorr()] with `method = "profile"` gives an
#'   interval that respects the boundary.
#'
#' A diagonal entry of `cor` is 1 with error 0.
#'
#' `summary = FALSE` and `robust = TRUE` are refused by name: brms
#' returns the draws, or their median and MAD, and a fit has no draws.
#' `frmtmb.sample::frm_sample()` gives an object whose `VarCorr()` does
#' both.
#'
#' Several random-effect blocks on one grouping factor merge into its
#' entry, as brms merges every term on a group, and a pair across two
#' blocks has correlation 0. Two terms that give one group the same
#' coefficient, as in `(1 | gr(id, cov = A)) + (1 | id)`, are refused
#' when the model is built, as brms refuses them: give the second term a
#' copy of the grouping column under another name.
#' Smooth, Gaussian-process, CAR and SPDE blocks are not in brms's
#' `VarCorr()` and are not here: [confint_varcorr()] reports them. On a
#' `gr(dist = "student")` block the `sd` row is the SCALE, as brms's
#' `sd_` is.
#'
#' @param x A `frmtmb_fit`.
#' @param sigma Ignored, as in brms. It is carried by nlme's generic,
#'   which frmtmb shares.
#' @param summary Must be `TRUE`; see above.
#' @param robust Must be `FALSE`; see above.
#' @param probs The quantiles to report.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A named list, as above.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)))
#' u <- cbind(rnorm(20, 0, 0.8), rnorm(20, 0, 0.4))
#' dd$y <- rnorm(200, 1 + 0.5 * dd$x + u[dd$g, 1] + u[dd$g, 2] * dd$x, 1)
#' fit <- frm(bf(y ~ x + (x | g)) + gaussian(), data = dd)
#'
#' vc <- VarCorr(fit)
#' names(vc)                       # "g" and "residual__", as in brms
#' vc$g$sd                         # standard deviations
#' vc$g$cor["Intercept", "Estimate", "x"]
#' vc$residual__$sd
#' @rdname VarCorr
#' @aliases VarCorr
#' @export
VarCorr.frmtmb_fit <- function(x, sigma = 1, summary = TRUE,
                               robust = FALSE,
                               probs = c(0.025, 0.975), ...) {
  require_structure_packages(x)
  autocor_check_fit(x)
  frm_check_dots(...)
  require_fitted(x, "VarCorr()")
  fit_refuse_draws_args("VarCorr()", summary = summary, robust = robust)
  if (!is.numeric(probs) || !length(probs) || anyNA(probs) ||
        any(probs < 0) || any(probs > 1)) {
    frm_stop("VarCorr(): `probs` must be numbers between 0 and 1",
             call. = FALSE)
  }
  lay <- varcorr_layout(x)
  if (!length(lay$groups) && is.null(lay$residual)) {
    frm_stop("The model does not contain covariance matrices.", call. = FALSE)
  }
  pc <- hyp_par_cov(x)
  flat <- function(v) {
    unlist(lapply(varcorr_values(x, v, pc$comp, lay), function(e) {
      c(e$sd, e$cor, e$cov)
    }), use.names = FALSE)
  }
  q0 <- flat(pc$vals)
  rel <- which(pc$comp %in% c("theta", "betad", "thetar"))
  J <- matrix(0, length(q0), length(rel))
  for (k in seq_along(rel)) {
    i <- rel[k]
    step <- max(1e-5, 1e-5 * abs(pc$vals[i]))
    vp <- pc$vals; vp[i] <- vp[i] + step
    vm <- pc$vals; vm[i] <- vm[i] - step
    J[, k] <- (flat(vp) - flat(vm)) / (2 * step)
  }
  G <- matrix(0, length(q0), length(pc$comp))
  G[, rel] <- J
  # NaN only for an entry that moves along a lost direction, with one
  # warning; the shown covariance would make every entry NaN (RB2)
  v <- hyp_prop_var(pc, G)
  se_pred_warn(attr(v, "warn"), "VarCorr() entries", fit = x)
  se <- sqrt(as.numeric(v))
  stats_nm <- c("Estimate", "Est.Error", paste0("Q", probs * 100))
  tab <- cbind(q0, se, outer(se, stats::qnorm(probs)) + q0)
  colnames(tab) <- stats_nm
  vals <- varcorr_values(x, pc$vals, pc$comp, lay)
  cur <- new.env(parent = emptyenv())
  cur$pos <- 0L
  take <- function(n) {
    r <- tab[cur$pos + seq_len(n), , drop = FALSE]
    cur$pos <- cur$pos + n
    r
  }
  rn_of <- function(key) {
    if (identical(key, "residual__")) lay$residual$rnames else
      lay$groups[[key]]$rnames
  }
  out <- list()
  for (key in names(vals)) {
    rn <- rn_of(key)
    K <- length(rn)
    sdm <- take(K)
    rownames(sdm) <- rn
    e <- list(sd = sdm)
    if (!is.null(vals[[key]]$cor)) {
      for (el in c("cor", "cov")) {
        blk <- take(K * K)
        # the flattened matrix is column-major, so row i of `blk` is
        # entry (row = (i - 1) %% K + 1, column = (i - 1) %/% K + 1)
        arr <- array(NA_real_, c(K, ncol(tab), K),
                     dimnames = list(rn, stats_nm, rn))
        for (s in seq_len(ncol(tab))) {
          arr[, s, ] <- matrix(blk[, s], K, K)
        }
        e[[el]] <- arr
      }
    }
    out[[key]] <- e
  }
  out
}

#' The refusal a maximum-likelihood method owes brms's draws arguments,
#' by name and with the reason. brms answers `summary = FALSE` with the
#' posterior draws and `robust = TRUE` with their median and MAD; a fit
#' has one estimate and no chains, so returning the summary anyway
#' would answer a different question under the same call.
#'
#' @noRd
fit_refuse_draws_args <- function(what, summary = TRUE, robust = FALSE,
                                  probs = NULL) {
  check_flag(summary, "summary")
  check_flag(robust, "robust")
  tail <- paste0(" Sample with frmtmb.sample::frm_sample() and call ",
                 what, " on the draws for that")
  if (!summary) {
    frm_stop(what, " cannot honor summary = FALSE: brms returns the ",
             "posterior draws there, and a maximum-likelihood fit has none. ",
             "It carries one estimate and no chains, so the only answer it ",
             "has is the summary, which is a different return shape.", tail,
             call. = FALSE)
  }
  if (robust) {
    frm_stop(what, " cannot honor robust = TRUE: brms's robust summary is ",
             "the median and MAD of the draws, and a maximum-likelihood fit ",
             "has no draws.", tail, call. = FALSE)
  }
  if (!is.null(probs) && !isTRUE(all.equal(probs, c(0.025, 0.975)))) {
    frm_stop(what, " cannot honor `probs`: brms reports quantiles of the ",
             "draws, and this method returns point estimates with no ",
             "quantile columns. For an interval here use confint().", tail,
             call. = FALSE)
  }
  invisible(NULL)
}

#' @export
print.VarCorr_frmtmb <- function(x, ...) {
  # by position: duplicate term labels are legal (see
  # as.data.frame.VarCorr_frmtmb), and name lookup would print the
  # first block once per duplicate and never print the others
  frm_check_dots(...)
  for (i in seq_along(x)) {
    nm <- names(x)[i]
    V <- x[[i]]
    sdv <- sqrt(diag(V))
    nu <- attr(V, "dist_nu")
    cat(" ", nm, "\n")
    # a t block's diagonal is the SCALE, so the column is not headed
    # Std.Dev.: sd = scale * sqrt(nu/(nu-2)), printed alongside
    tab <- if (is.null(nu)) {
      data.frame(Name = colnames(V), `Std.Dev.` = signif(sdv, 5),
                 check.names = FALSE)
    } else {
      data.frame(Name = colnames(V), Scale = signif(sdv, 5),
                 `Std.Dev.` = signif(sdv * sqrt(nu / (nu - 2)), 5),
                 check.names = FALSE)
    }
    if (ncol(V) > 1) {
      C <- stats::cov2cor(V)
      corr <- format(signif(C, 3))
      corr[upper.tri(corr, diag = TRUE)] <- ""
      tab <- cbind(tab, Corr = corr[, -ncol(corr), drop = FALSE])
    }
    print(tab, row.names = FALSE)
    if (!is.null(nu)) {
      cat("   Student-t latent, nu = ", format(nu),
          " (fixed); the stored matrix is the scale\n", sep = "")
    }
  }
  invisible(x)
}

# ---- brms methods with nothing to do here ----------------------------

#' Expose a model's compiled functions
#'
#' brms compiles Stan functions and `expose_functions()` makes them
#' callable from R. frmtmb compiles nothing: the model is an R closure
#' built by `build_objective()` and differentiated by RTMB, and a
#' custom family's density is the plain R function handed to
#' [custom_family()]. The method is defined so that a ported brms
#' script gets that reason rather than "could not find function".
#'
#' @param x A `frmtmb_fit`.
#' @param ... Ignored; this method always stops.
#' @return This function never returns; it signals an error.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(40))
#' dd$y <- rnorm(40, 1 + 0.5 * dd$x, 1)
#' fit <- frm(bf(y ~ x) + gaussian(), data = dd)
#' try(expose_functions(fit))
#' @export
expose_functions <- function(x, ...) UseMethod("expose_functions")

#' @rdname expose_functions
#' @exportS3Method brms::expose_functions
#' @export
expose_functions.frmtmb_fit <- function(x, ...) {
  frm_stop("expose_functions() has no Stan program to read on a frmtmb ",
           "fit: a custom family's lpdf is the plain R function handed to ",
           "custom_family(), callable as it is", call. = FALSE)
}

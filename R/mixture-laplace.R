# The random slopes of an ordinal mixture, which the Laplace approximation
# cannot integrate.

#' Refuse a group-level term with two or more coefficients per level,
#' `(1 + x | g)` or `(1 + x || g)`, in the location of a component of an
#' ordinal mixture, before the fit. `frm_sample()` builds its objective
#' with `dry_run = "objective"`, which does not reach this.
#'
#' The second derivatives of a mixture's log density take either sign, so
#' the inner Hessian is not bounded away from singular. The Laplace term
#' `-log(det) / 2` rises without bound as an eigenvalue goes to 0, and the
#' optimizer climbs there. Against a Monte Carlo integral over the random
#' effects, on 10 simulated data sets of 300 rows in 20 groups with two
#' components, the fit stopped on such a spike, its log-likelihood 4 to 7
#' too high, on 9 with `(1 + x | g)` and on 5 with `(1 + x || g)`. A
#' single coefficient per level did so on 2 with `(1 | g)` and 4 with
#' `(0 + x | g)`; those fits are kept, and a stop on a spike is reported
#' as not converged.
#'
#' `(1 | g) + (0 + x | g)` is the model of `(1 + x || g)`, so the
#' coefficients are counted per component and grouping factor. A
#' category-specific `(cs(1) | g)` has one per threshold.
#'
#' @noRd
mixture_refuse_slopes <- function(spec, frame) {
  for (r in names(spec$responses)) {
    fam <- spec$responses[[r]]$family
    K <- fam[["mix"]][["K"]]
    if (is.null(K) || !identical(fam[["type"]], "ordinal")) next
    keys <- linpred_key(r, paste0("mu", seq_len(K)))
    n <- list()
    for (bk in frame[["re_blocks"]]) {
      if (!bk[["covstruct"]] %in% c("us", "diag", "homdiag", "gr_cov",
                                    "gr_prec")) {
        next
      }
      for (cmp in bk[["components"]]) {
        # a cs() term's coefficients are on a predictor per threshold
        key <- linpred_key(r, lp_owner_dpar(
          frame[["linpreds"]][[cmp[["lp_key"]]]]))
        if (is.null(cmp[["bar"]]) || !key %in% keys) next
        at <- paste(key, bk[["group_name"]], sep = "\r")
        n[[at]] <- rbind(n[[at]], data.frame(
          dim = cmp[["dim"]],
          term = cmp[["written_text"]] %||% paste0("(", if (
            is.null(cmp[["cs_k"]])) deparse1(cmp[["bar"]]) else
              sub("^[^(]*: *", "", cmp[["label"]]), ")")))
      }
    }
    hit <- Filter(function(d) sum(d$dim) > 1L, n)
    if (!length(hit)) next
    terms <- unique(unlist(lapply(hit, `[[`, "term")))
    frm_stop(
      paste0("`", terms, "`", collapse = " + "), " in an ordinal mixture: ",
      "frm() does not fit two or more group-level coefficients per level ",
      "of a grouping factor there. The Laplace approximation has ",
      "singular points in this model, and the fit runs to one: in 9 of 10 ",
      "simulated fits with (1 + x | g) the log-likelihood was 4 to 7 above ",
      "the exact value and the optimizer did not converge. Use a random ",
      "intercept alone, (1 | g), or fit one ordinal family without the ",
      "mixture, which takes random slopes. frm_sample() of frmtmb.sample ",
      "samples this model without the approximation", call. = FALSE,
      class = "frmtmb_mixture_slopes")
  }
  invisible(NULL)
}

# Which group-level terms a `re_formula` keeps.
#
# brms reads a one-sided `re_formula` term by term: `update_re_terms()`
# keeps the model's group-level terms that the formula names and drops
# the rest, so `~ (1 | g)` on a fit with `(1 | g) + (1 | h)` keeps `g`
# alone, and `~ (1 | g)` on a fit with `(1 + x | g)` keeps the intercept
# of `g` and drops its slope. frmtmb read the argument as a two-way
# switch, `NA` against everything else, so a formula naming SOME terms
# returned the prediction with ALL of them and said nothing,
# and a formula naming a
# grouping factor the fit does not have did the same.
#
# The resolution here produces a VIEW of the fit: the same estimates,
# with the dropped terms removed from the prediction design. Every
# prediction path already reads the design from the frame, in sample
# through each predictor's `Z` and on new data through the block
# components, so removing a term there removes it from the estimate,
# from the delta-method standard error and from any draw, with one
# construction rather than one per method.

#' The group-level terms of a one-sided formula, as brms reads them.
#'
#' `(lhs | group)`, `(lhs || group)` and brms's `(lhs | id | group)`.
#' Anything outside the bars is ignored, as brms ignores it. A nested
#' group `a/b` expands to `a` and `a:b`. A `||` term asks for the same
#' columns as the `|` term, as it does in brms, which codes both whole.
#'
#' @noRd
re_formula_bars <- function(re_formula) {
  rhs <- re_formula[[length(re_formula)]]
  found <- new.env(parent = emptyenv())
  found$bars <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible(NULL))
    # deparse1, not as.character: a namespaced call's head is itself a
    # call, and as.character() would give a length-3 vector here
    op <- deparse1(e[[1L]])
    if (op %in% c("+", "(")) {
      for (a in as.list(e)[-1L]) walk(a)
    } else if (op %in% c("|", "||")) {
      lhs <- e[[2L]]
      # brms's `(1 | p | g)` parses as `(1 | p) | g`: the middle part
      # is the correlation id, which says nothing about which columns
      if (is.call(lhs) && identical(as.character(lhs[[1L]]), "|")) {
        lhs <- lhs[[2L]]
      }
      # (cs(x) | g) names a category-specific term, never (x | g)
      cs <- calls_function(lhs, "cs") || calls_function(lhs, "cse")
      if (cs) lhs <- cs_bar_lhs(lhs, e)
      for (grp in re_expand_group(e[[3L]])) {
        found$bars[[length(found$bars) + 1L]] <- list(
          lhs = lhs, group = grp, cs = cs,
          text = paste0("(", deparse1(e), ")"))
      }
    } else if (op %in% c(cs_names(), "rr")) {
      # a covariance wrapper, diag(x | g), which brms does not have:
      # the term it wraps names the columns, as the fit's own term does
      for (a in as.list(e)[-1L]) {
        if (is.call(a)) walk(a)
      }
    } else {
      # any other call around a bar term names no term of the model; it
      # was ignored, and the prediction kept a term it did not name
      check_bar_wrapper(e, c(cs_names(), "rr"), where = "re_formula")
    }
    invisible(NULL)
  }
  walk(rhs)
  found$bars
}

#' `a/b` is `a` plus `a:b`; `gr(g, ...)` is `g`. Anything else is kept.
#'
#' @noRd
re_expand_group <- function(g) {
  if (is.call(g) && identical(as.character(g[[1L]]), "gr")) {
    return(list(g[[2L]]))
  }
  if (is.call(g) && identical(as.character(g[[1L]]), "/")) {
    outer <- re_expand_group(g[[2L]])
    inner <- g[[3L]]
    return(c(outer, list(call(":", outer[[length(outer)]], inner))))
  }
  list(g)
}

#' One comparison key per grouping expression: the group as written.
#' brms compares the strings, so `g2:g1` is not the group `g1:g2` there
#' and a re_formula naming it keeps no term;
#' a fit of `(1 | g1:g2) + (1 | g2:g1)` has both groups.
#' This read the parts in any order until the blocks took brms's names,
#' and so kept the old reformulas label `g2:g1` working.
#'
#' @noRd
re_group_key <- function(g) {
  deparse1(re_expand_group(g)[[1L]])
}

#' The design columns one re_formula term asks for, named as the fitted
#' components name theirs. `cmc = FALSE` reads the term as a predictor
#' fitted with `cmc = FALSE` built it: without an intercept, treatment
#' contrasts and no intercept column.
#'
#' @noRd
re_term_cnms <- function(fit, term, cmc = TRUE) {
  lhs <- term$lhs
  tt <- stats::terms(stats::as.formula(call("~", lhs)))
  if (!length(attr(tt, "term.labels"))) {
    return(if (attr(tt, "intercept") == 1L) "(Intercept)" else character(0))
  }
  cmc_drop <- !cmc && attr(tt, "intercept") == 0L
  if (cmc_drop) attr(tt, "intercept") <- 1L
  # a term such as `log(x2)` is evaluated again, from `x2`, which the
  # model frame does not hold
  df <- fit_refit_data(fit) %||% fit$frame[["data_frame"]]
  mf <- tryCatch(stats::model.frame(tt, df, na.action = stats::na.pass),
                 error = function(e) NULL)
  if (is.null(mf)) return(NULL)
  # named under the fit's contrasts, as the components were built
  contr <- list()
  for (bk in fit$frame[["re_blocks"]]) {
    for (cp in bk[["components"]]) {
      cc <- cp[["contrasts"]] %||% cp[["mm"]][["contrasts"]]
      contr <- c(contr, cc[setdiff(names(cc), names(contr))])
    }
  }
  cn <- colnames(stats::model.matrix(tt, mf,
                                     contrasts.arg = re_contrasts_for(contr,
                                                                      mf)))
  if (cmc_drop) cn <- setdiff(cn, "(Intercept)")
  cn
}

#' Whether the predictor behind a linear-predictor key was fitted with
#' `cmc = TRUE`, R's cell-mean coding.
#'
#' @noRd
re_lp_cmc <- function(fit, lp_key) {
  lp <- fit$frame[["linpreds"]][[lp_key]]
  if (is.null(lp)) return(TRUE)
  dp <- fit$spec$responses[[lp[["resp"]]]]$dpars[[lp_owner_dpar(lp)]]
  !isFALSE(dp[["cmc"]])
}

#' The fitted components a re_formula can address.
#'
#' Every group-level component carries a `(lhs | group)` bar, and a
#' `car()` or `spde()` field is one of them, named by its grouping
#' factor as `(1 | loc)`. Smooth, `gp()` and `hsgp()` blocks carry no
#' bar and are skipped: a smooth is kept at every `re_formula`, as brms
#' keeps every smooth, so a formula has nothing to decide about it.
#'
#' Until 0.65.0 a smooth indexed by a grouping factor was listed as
#' content a formula cannot name, and a partial formula beside one was
#' refused. That refusal was a decision of 0.63.0 whose reason, that
#' `NA` dropped the smooth, stopped being true at 0.65.0, so it was
#' lifted. The
#' refusal's other stated case, a `car()` or `spde()` field, was never
#' reachable: both have always carried a bar.
#'
#' @noRd
re_fit_components <- function(fit) {
  blocks <- fit$frame[["re_blocks"]]
  named <- list()
  for (i in seq_along(blocks)) {
    bk <- blocks[[i]]
    if (bk[["covstruct"]] %in% c("smooth", "gp", "hsgp", "latres")) next
    for (j in seq_along(bk[["components"]])) {
      cp <- bk[["components"]][[j]]
      bar <- cp[["bar"]]
      if (is.null(bar) || !is.call(bar)) {
        # a new kind of term that builds a component with no bar would
        # otherwise be skipped here, and re_formula would keep it at
        # every value without anyone having decided that it should
        frm_stop("internal: a '", bk[["covstruct"]], "' group-level ",
                 "component has no (lhs | group) bar, so re_formula ",
                 "cannot address it. Please report this", call. = FALSE)
      }
      named[[length(named) + 1L]] <- list(
        block = i, comp = j, lp_key = cp[["lp_key"]],
        group = re_group_key(bar[[3L]]), cnms = cp[["cnms"]],
        cs = !is.null(cp[["cs_k"]]),
        label = if (is.null(cp[["cs_k"]])) deparse1(bar) else
          deparse1(call("|", call("cs", bar[[2L]]), bar[[3L]])))
    }
  }
  list(named = named)
}

#' Resolve `re_formula` against a fit.
#'
#' Returns `list(fit, re_formula)`. `NULL` and `NA` pass through
#' unchanged. A one-sided formula with no group-level term, `~0` or
#' `~1`, is `NA`: brms reads both as "no group-level effects". A
#' formula that keeps every column of every term is `NULL`, and the fit
#' comes back untouched, so its answer is bitwise the full one. Any
#' other formula returns a VIEW of the fit with the dropped terms taken
#' out of the prediction design, and `re_formula = NULL`, so that the
#' callers downstream see an ordinary "keep everything" request on the
#' reduced design.
#'
#' A term that names no group-level term of the fit is REFUSED. brms
#' drops such a term without a word (`check_re_formula()`), which makes
#' a misspelled grouping factor read as "drop the group effects"; a
#' refusal names the term and lists the ones the fit has.
#'
#' @noRd
re_resolve <- function(fit, re_formula, what = "predict()") {
  kp <- re_keep_plan(fit, re_formula, what)
  switch(kp$kind,
         asis = list(fit = fit, re_formula = re_formula),
         none = list(fit = fit, re_formula = NA),
         all = list(fit = fit, re_formula = NULL),
         partial = list(fit = re_view(fit, kp$named, kp$keep),
                        re_formula = NULL))
}

#' Which columns of which group-level terms a `re_formula` keeps.
#'
#' The resolution behind `re_resolve()`, without the view, for a caller
#' that needs the kept columns rather than a reduced design:
#' `simulate()` redraws the terms a formula drops instead of removing
#' them. `kind` is `"asis"` for anything that is not a formula (`NULL`,
#' `NA`), which is returned unread; `"none"` for a formula with no
#' group-level term; `"all"` when every column of every term is kept;
#' and `"partial"` otherwise, with the addressable components in
#' `named` and, in `keep`, one logical vector per component over its
#' columns. The refusals are `re_resolve()`'s.
#'
#' @noRd
re_keep_plan <- function(fit, re_formula, what = "predict()") {
  if (is.null(re_formula) || !inherits(re_formula, "formula")) {
    return(list(kind = "asis"))
  }
  terms <- re_formula_bars(re_formula)
  if (!length(terms)) return(list(kind = "none"))
  fc <- re_fit_components(fit)
  named <- fc$named
  keep <- lapply(named, function(nc) rep(FALSE, length(nc$cnms)))
  have <- vapply(named, function(nc) nc$label %||% "", "")
  for (tm in terms) {
    want <- re_term_cnms(fit, tm)
    gk <- re_group_key(tm$group)
    hit <- FALSE
    if (!is.null(want) && length(want)) {
      for (lk in unique(vapply(named, `[[`, "", "lp_key"))) {
        at <- which(vapply(named, function(nc) {
          nc$lp_key == lk && nc$group == gk && nc$cs == isTRUE(tm$cs)
        }, NA))
        if (!length(at)) next
        # a predictor fitted with cmc = FALSE built its columns as
        # treatment contrasts, so the term is read the same way
        want_lk <- if (re_lp_cmc(fit, lk)) want else {
          re_term_cnms(fit, tm, cmc = FALSE)
        }
        if (is.null(want_lk) || !length(want_lk)) next
        got <- unlist(lapply(named[at], `[[`, "cnms"))
        # brms's rule (check_re_formula()): the term is found when its
        # columns are a subset of the fitted term's, so `(1 | g)` on a
        # `(1 + x | g)` fit keeps the intercept alone
        if (!all(want_lk %in% got)) next
        for (k in at) {
          keep[[k]] <- keep[[k]] | named[[k]]$cnms %in% want_lk
        }
        hit <- TRUE
      }
    }
    if (!hit) {
      frm_stop(what, ": the re_formula term ", tm$text, " matches no ",
               "group-level term of this fit. A term is kept when its ",
               "grouping factor is one the fit has and its columns are ",
               "among that term's columns. The fit's group-level terms ",
               "are: ", if (length(have)) {
                 paste0("(", unique(have), ")", collapse = ", ")
               } else "none",
               ". brms drops such a term silently, which turns a ",
               "misspelled grouping factor into a population-level ",
               "prediction; use re_formula = NA to ask for that",
               call. = FALSE)
    }
  }
  # every column of every named term kept: the full prediction. The
  # smooths stay in here and in the partial view alike, as brms keeps a
  # smooth under any re_formula
  if (all(vapply(keep, all, NA))) return(list(kind = "all"))
  list(kind = "partial", named = named, keep = keep)
}

#' A fit whose prediction design holds only the kept group-level
#' columns.
#'
#' In sample, each predictor's `Z` has the dropped columns zeroed, at
#' every level. On new data, a component with nothing kept leaves its
#' block, so its grouping column is neither read nor required, and a
#' partly kept component carries `keep_cols`, which `pred_design()`
#' applies to the rebuilt design. The estimates, the covariance and the
#' cache are the fit's own: nothing that depends on the frame is cached.
#'
#' @noRd
re_view <- function(fit, named, keep) {
  frame <- fit$frame
  blocks <- frame[["re_blocks"]]
  zmask <- list()
  drop_comp <- list()
  for (k in seq_along(named)) {
    nc <- named[[k]]
    kp <- keep[[k]]
    if (all(kp)) next
    bk <- blocks[[nc$block]]
    cp <- bk[["components"]][[nc$comp]]
    D <- bk[["dim"]]
    # from c_idx rather than from levels: every block has the first and
    # a structured one may carry its levels in another shape
    nlev <- length(bk[["c_idx"]]) %/% D
    cols <- cp[["offset"]] + which(!kp)
    idx <- bk[["c_idx"]][as.vector(outer(cols, (seq_len(nlev) - 1L) * D,
                                         `+`))]
    zmask[[nc$lp_key]] <- c(zmask[[nc$lp_key]], idx)
    if (!any(kp)) {
      drop_comp[[length(drop_comp) + 1L]] <- c(nc$block, nc$comp)
    } else {
      blocks[[nc$block]][["components"]][[nc$comp]][["keep_cols"]] <- kp
    }
  }
  # remove from the highest component index down, so the positions the
  # loop above recorded stay valid
  if (length(drop_comp)) {
    dc <- do.call(rbind, drop_comp)
    dc <- dc[order(dc[, 1L], -dc[, 2L]), , drop = FALSE]
    for (r in seq_len(nrow(dc))) {
      blocks[[dc[r, 1L]]][["components"]][[dc[r, 2L]]] <- NULL
    }
  }
  # the fit's own designs and blocks, which the joint covariance the view
  # shares with the fit is built from (joint_cov_lift_alias(),
  # re_alias_null())
  frame[["re_blocks_fit"]] <- frame[["re_blocks_fit"]] %||%
    frame[["re_blocks"]]
  frame[["re_blocks"]] <- blocks
  frame[["linpreds_fit"]] <- frame[["linpreds_fit"]] %||% frame[["linpreds"]]
  for (key in names(zmask)) {
    lp <- frame[["linpreds"]][[key]]
    Z <- lp[["Z"]]
    if (is.null(Z)) next
    m <- rep(1, ncol(Z))
    m[unique(zmask[[key]])] <- 0
    frame[["linpreds"]][[key]][["Z"]] <- Z %*% Matrix::Diagonal(x = m)
  }
  fit$frame <- frame
  fit
}

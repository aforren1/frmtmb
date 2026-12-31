# The data a refit reads, kept on the fit.
#
# drop1(), update() without data, influence() and frmtmb.latent's
# hmm_starts() refit the model by evaluating its formula again. The model
# frame alone cannot serve them: it holds `log(x2)`, not `x2`. Reading
# the data the call names from the workspace instead gives a different
# model, or none, once that object is changed or removed, and always
# after saveRDS() and readRDS() in a new session.

#' The data a refit of `fit` reads: the model frame's columns and the
#' raw variables the formula reads through a transform
#' (`frame$raw_vars`), on the rows after `na.action`. brms keeps the
#' same thing as `fit$data`. `rows = "fit"` gives the rows the fit
#' used; `rows = "data"` adds back the rows a univariate `subset()`
#' cut, as brms's stored data holds them, so a refit re-applies the
#' cut and `nobs()` counts them. `NULL` when the fit could not keep the
#' raw variables (data given as an environment).
#'
#' @noRd
fit_refit_data <- function(fit, rows = c("fit", "data")) {
  rows <- match.arg(rows)
  fr <- fit[["frame"]]
  mf <- fr[["data_frame"]]
  raw <- fr[["raw_vars"]]
  if (is.null(mf) || is.null(raw)) return(NULL)
  cols <- as.list(mf)
  for (v in setdiff(names(raw), names(cols))) cols[[v]] <- raw[[v]]
  rn <- attr(mf, "row.names")
  cut <- fr[["subset_cut"]]
  if (rows == "data" && !is.null(cut)) {
    keep <- cut[["keep"]]
    ord <- order(c(keep, setdiff(seq_len(cut[["n"]]), keep)))
    both <- function(a, b) {
      if (is.null(dim(a))) c(a, b)[ord] else rbind(a, b)[ord, , drop = FALSE]
    }
    cols <- stats::setNames(lapply(names(cols), function(v) {
      both(cols[[v]], cut[["data"]][[v]])
    }), names(cols))
    rn <- c(rownames(mf), rownames(cut[["data"]]))[ord]
  }
  # a plain frame: the model frame's `terms` and the `data_name` that
  # frm() records would otherwise travel into the refit
  structure(cols, class = "data.frame", row.names = rn)
}

#' A univariate frame with another response, for `refit()` and for a
#' refit of such a fit (`refit_channel()`). `y_data` keeps the response
#' the frame was assembled with, which says that `y` is not the data's.
#'
#' Family data built from the response (`frmtmb_family(aterm_data =)`),
#' such as a Cox baseline's bases at the observed times, must follow the
#' new response, or the refit reads the old times' rows. The family gets
#' the frame's addition terms, which still hold what it built before, so
#' it can keep the model's structure (the knots) fixed.
#'
#' The columns of the data that are the response take the new values
#' too: the display's points and the data handed to marginaleffects are
#' read from them. A column the response is computed from, such as the
#' `z` of `log(z)`, keeps the old values, and so does a column that an
#' addition term reads.
#'
#' @noRd
frame_set_response <- function(frame, newresp) {
  y0 <- frame[["y"]][[1L]]
  if (is.null(frame[["y_data"]])) frame[["y_data"]] <- y0
  frame[["y"]][[1L]] <- newresp
  rs <- frame[["spec"]]$responses[[1L]]
  if (is.function(rs$family[["aterm_data"]])) {
    av <- frame[["aterm_values"]][[rs$resp_name]]
    new <- rs$family[["aterm_data"]](newresp, av)
    av[names(new)] <- new
    frame[["aterm_values"]][[rs$resp_name]] <- av
  }
  same <- function(col, y) {
    is.numeric(col) && identical(dim(col), dim(y)) &&
      identical(as.numeric(col), as.numeric(y))
  }
  put <- function(slot, nm, y, new) {
    d <- frame[[slot]]
    if (is.null(d) || !same(d[[nm]], y)) return(d)
    dimnames(new) <- dimnames(d[[nm]])
    d[[nm]] <- new
    d
  }
  ex <- rs[["resp_expr"]]
  # cbind(s, f) of a binomial() reads `s` for its trials, s + f, as well:
  # the new successes beside the old failures would be other trials
  ats <- unlist(lapply(rs[["aterms"]], all.vars))
  if (any(all.vars(ex) %in% ats)) return(frame)
  frame[["data_frame"]] <- put("data_frame", deparse1(ex), y0, newresp)
  # cbind(a, b, c): the variables behind the matrix's columns
  if (is.matrix(y0) && is.call(ex) && identical(ex[[1L]], as.name("cbind")) &&
        length(ex) == ncol(y0) + 1L) {
    for (j in seq_len(ncol(y0))) {
      if (!is.name(ex[[j + 1L]])) next
      nm <- as.character(ex[[j + 1L]])
      for (slot in c("raw_vars", "data_frame")) {
        frame[[slot]] <- put(slot, nm, as.vector(y0[, j]),
                             as.vector(newresp[, j]))
      }
    }
  }
  frame
}

#' The variables a formula, a [bf()] or an [mvbf()] reads, over every
#' formula it holds. A variable that only a removed term names is not
#' read, and the fit does not hold it (`drop_removed_vars()`).
#'
#' @noRd
formula_vars <- function(x) {
  if (inherits(x, "formula")) x <- drop_removed_vars(x)
  if (is.language(x)) return(all.vars(x))
  if (is.list(x) && !is.data.frame(x)) {
    return(unique(unlist(lapply(unclass(x), formula_vars),
                         use.names = FALSE)))
  }
  character(0)
}

#' `data` with the channel `frm()` reads from it, the "frmtmb_refit"
#' attribute: `call` is the call the refit records, which names the
#' data as the original call did; `predvar_map` is the fit's frozen
#' bases; `na_action` is the rows the fit's `na.action` removed;
#' `response` is the response of a `refit()`, whose data still hold the
#' one before it. A
#' refit on the fit's own rows (`fit` given) takes all three, so it
#' reproduces the fit: computed again on those rows, a spline's knots
#' or `scale()`'s center would differ when `na.action` removed rows. A
#' refit on the call's data takes the call alone. `formula`, `family`
#' and the row count name the call the channel was made for
#' (`refit_channel_for()`).
#'
#' @noRd
refit_channel <- function(data, formula, family = NULL, call = NULL,
                          fit = NULL) {
  attr(data, "frmtmb_refit") <- list(
    formula = formula, family = family, n = NROW(data), call = call,
    predvar_map = if (!is.null(fit)) fit[["frame"]][["predvar_map"]],
    na_action = if (!is.null(fit)) fit[["frame"]][["na_action"]],
    response = refit_response(fit))
  data
}

#' The response a `refit()` gave a fit, with the one its data hold, or
#' `NULL` for a fit whose response is its data's.
#'
#' @noRd
refit_response <- function(fit) {
  fr <- fit[["frame"]]
  if (is.null(fr[["y_data"]])) return(NULL)
  list(data = fr[["y_data"]], y = fr[["y"]][[1L]])
}

#' The frame of a refit with the response of `refit_response()`. Only
#' where the frame read the response that the `refit()` replaced: a new
#' formula or new data with another response keeps its own.
#'
#' @noRd
frame_keep_response <- function(frame, response) {
  if (is.null(response) || length(frame[["y"]]) != 1L ||
        !identical(frame[["y"]][[1L]], response[["data"]])) {
    return(frame)
  }
  frame_set_response(frame, response[["y"]])
}

#' Refuse an updated formula with another response that is computed from
#' a variable which a `refit()` left at its old values. After a refit()
#' of `log(z) ~ x` the fit holds the new values of `log(z)` and the old
#' `z`, so `z ~ x` or `sqrt(z) ~ x` would fit the old response in
#' silence. A response that is a column of the data has the new values
#' there (`frame_set_response()`), so an expression of it is right.
#'
#' @noRd
refit_response_guard <- function(fit, formula) {
  if (is.null(refit_response(fit)) || !inherits(formula, "frmtmb_formula")) {
    return(invisible(NULL))
  }
  old <- fit[["spec"]]$responses[[1L]][["resp_expr"]]
  written <- function(f) {
    if (length(f) != 3L) return(NULL)
    # y | weights(w) ~ x
    if (is.call(f[[2L]]) && identical(f[[2L]][[1L]], as.name("|"))) {
      f[[2L]][[2L]]
    } else f[[2L]]
  }
  new <- written(formula$formula)
  # as written: the model's own response of a binomial() cbind(s, f) is s
  if (is.null(new) || identical(new, written(fit$bform$formula))) {
    return(invisible(NULL))
  }
  y <- fit[["frame"]][["y"]][[1L]]
  cols <- if (is.name(old)) list(old) else as.list(old)[-1L]
  held <- fit_refit_data(fit)
  stale <- Filter(function(v) {
    j <- match(v, vapply(cols, deparse1, ""))
    now <- if (is.name(old)) y else if (is.matrix(y) && !is.na(j)) {
      if (j <= ncol(y)) y[, j]
    }
    is.null(now) || !is.numeric(held[[v]]) ||
      !identical(as.numeric(held[[v]]), as.numeric(now))
  }, intersect(all.vars(new), all.vars(old)))
  if (!length(stale)) return(invisible(NULL))
  frm_stop("This fit is a refit() to new values of ", deparse1(old),
           ". It has no new values of ", paste(stale, collapse = ", "),
           ", so it cannot compute the response ", deparse1(new),
           ". Give the data with the new values as `newdata`",
           call. = FALSE)
}

#' The channel `data` carries, when it was made for this `frm()` call:
#' the same formula and family values and the same number of rows.
#' A call edited after `update(evaluate = FALSE)` returned it, or its
#' data given to another `frm()` call, is another model; the call it
#' would record names the old one, and the old fit's bases and NA rows
#' do not belong to it. `NULL` then, and `frm()` records its own call.
#'
#' @noRd
refit_channel_for <- function(data, formula, family) {
  ch <- attr(data, "frmtmb_refit")
  if (is.null(ch)) return(NULL)
  if (!identical(formula, ch[["formula"]]) ||
        !identical(family, ch[["family"]]) ||
        !identical(NROW(data), ch[["n"]])) {
    return(NULL)
  }
  ch
}

#' Does the objective a fit maximized hold a prior density that moves the
#' estimate? Read from the resolved prior entries: a prior that only sets
#' bounds adds nothing to the objective, and a uniform density read with
#' no change of variables adds a constant (`prior_entry_constant()`), so
#' with either the estimates maximize the likelihood inside the box.
#'
#' @noRd
fit_prior_density <- function(fit) {
  ent <- tryCatch(fit_prior_entries(fit), error = keep_missing(NULL))
  # a prior that cannot be resolved again cannot be shown to be flat
  if (is.null(ent)) return(TRUE)
  !all(vapply(ent, prior_entry_constant, NA))
}

#' Refuse a likelihood-ratio statistic between fits whose objective
#' holds a prior density. Such a fit maximizes the log-likelihood plus
#' the log prior, so its `logLik()` is the log-likelihood at a point that
#' does not maximize it: a difference of two is not a likelihood ratio
#' and it can be negative.
#'
#' @noRd
prior_lrt_refusal <- function(what, which) {
  frm_stop(what, " compares log-likelihoods, and ", which, " a prior ",
           "that adds its log density to the objective (frm(prior = )). ",
           "Its estimates maximize the log-likelihood plus the log prior, ",
           "not the log-likelihood, so a difference of two logLik() values ",
           "is not a likelihood ratio and has no ",
           "chi-square reference. For a likelihood-ratio test, refit ",
           "without the prior; a prior that only sets bounds can stay. ",
           "To compare the models under the prior, use loo() or ",
           "bayes_factor() of frmtmb.sample", call. = FALSE)
}

#' Does `data`, the object the stored call names now, still hold the
#' data the fit was fitted to? The fit's rows (and the rows its
#' `na.action` removed) are its rows, and every variable the fit holds
#' has the fit's values on them. `update()` reads a variable the fit
#' does not hold from such data only; from changed data every other
#' variable would be read again too, and the refit would be another
#' model.
#'
#' With `ignore_response`, the response columns are left out of the value
#' comparison: `vcov_cluster()` reads only another column, and a
#' `refit()` holds a response its call's data never had.
#'
#' @noRd
refit_data_matches <- function(fit, data, ignore_response = FALSE) {
  rd <- fit_refit_data(fit, "data")
  if (is.null(rd) || is.null(data) || is.environment(data) ||
        !is.list(data) || !length(data)) {
    return(FALSE)
  }
  n <- if (is.data.frame(data)) nrow(data) else NROW(data[[1L]])
  rn <- if (is.data.frame(data)) rownames(data) else {
    as.character(seq_len(n))
  }
  dropped <- unclass(fit[["frame"]][["na_action"]])
  if (length(dropped) && (any(dropped < 1L) || any(dropped > n))) {
    return(FALSE)
  }
  if (nrow(rd) + length(dropped) != n ||
        !setequal(c(rownames(rd), rn[dropped]), rn)) {
    return(FALSE)
  }
  # every variable the fit read from its data by name: one missing here
  # would be read from wherever R finds it, and silently
  if (!all(fit[["frame"]][["data_vars"]] %in% names(data))) {
    return(FALSE)
  }
  rows <- match(rownames(rd), rn)
  norm <- function(x) {
    if (is.factor(x)) return(as.character(x))
    d <- dim(x)
    attributes(x) <- NULL
    if (!is.null(d)) dim(x) <- d
    x
  }
  skip <- if (ignore_response) {
    unlist(lapply(fit[["spec"]][["responses"]], function(r) {
      c(deparse1(r[["resp_expr"]]), all.vars(r[["resp_expr"]]))
    }))
  }
  for (v in setdiff(intersect(names(rd), names(data)), skip)) {
    x <- data[[v]]
    x <- if (is.null(dim(x))) x[rows] else x[rows, , drop = FALSE]
    if (!identical(norm(x), norm(rd[[v]]))) return(FALSE)
  }
  TRUE
}

#' The data argument of a call as it is spelled, for a message: a data
#' frame passed by value has no spelling worth printing.
#'
#' @noRd
data_label <- function(x) {
  if (is.name(x) || is.call(x)) substr(deparse1(x), 1L, 50L) else "a value"
}

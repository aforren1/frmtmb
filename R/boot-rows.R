# The nonparametric bootstrap of frm_bootstrap(type = "rows"): which
# models have rows that can be resampled, and the refit to one resample.

#' Refuse a row bootstrap of a model whose rows are not independent.
#'
#' Rows sampled with replacement stand for a new sample only where the
#' rows are independent given the coefficients. Where a group, a series
#' or a field ties them, the resample breaks the dependence and its
#' intervals are those of another model, so nothing comes back rather
#' than a number.
#'
#' A smooth of a covariate is not such a tie: its penalty is on the
#' curve, and the rows are independent given it.
#'
#' @noRd
boot_rows_guard <- function(fit) {
  frame <- fit$frame
  no <- function(..., way = NULL) {
    frm_stop("frm_bootstrap(type = \"rows\") resamples independent rows, ",
             "and ", ..., ". ",
             way %||% "Use type = \"parametric\", which simulates them",
             call. = FALSE, class = "frmtmb_boot_rows")
  }
  if (length(frame[["y"]]) != 1L) {
    frm_stop("frm_bootstrap() supports univariate models", call. = FALSE)
  }
  if (length(frame[["autocor"]] %||% list())) {
    no("the term ",
       paste(vapply(frame[["autocor"]], function(a) {
         as.character(a[["label"]] %||% "autocor")[1L]
       }, ""), collapse = " and "), " correlates the rows of this model")
  }
  st <- fam_structure(fit$spec$responses[[1L]]$family)
  if (!is.null(st) && !is.null(st[["loglik"]])) {
    no("the likelihood of this family is joint over groups of rows")
  }
  if (length(frame[["me"]] %||% list()) ||
        !is.null(frame[["par_template"]][["miss"]])) {
    no("a me() or mi() term gives each row of this model a latent value ",
       "of its own", way = "The parametric type is the one to use")
  }
  by_group <- unlist(lapply(frame[["linpreds"]], smooth_group_block_ids))
  blocks <- frame[["re_blocks"]] %||% list()
  for (k in seq_along(blocks)) {
    cs <- blocks[[k]][["covstruct"]]
    if (identical(cs, "smooth") && !k %in% by_group) next
    lab <- blocks[[k]][["term_label"]] %||% blocks[[k]][["sm_term"]]
    if (cs %in% c("gp", "hsgp")) {
      no("the field ", lab, " correlates the rows of this model")
    }
    no("the rows of one level of ", lab, " share an effect")
  }
  invisible(NULL)
}

#' The held parts of a fit that a refit to a subset or a resample of its
#' rows keeps: the data, the response of a [refit()], the ordinal
#' threshold count, and every basis computed from the data.
#'
#' @noRd
refit_rows_held <- function(fit) {
  data <- fit_refit_data(fit) %||% fit$frame[["data_frame"]]
  y <- fit$frame[["y"]][[1L]]
  ctl <- fit$control %||% frmtmb_control()
  ctl$verbose <- FALSE
  list(data = data, y = if (NROW(y) == nrow(data)) y, control = ctl,
       thres = thres_pin_of_fit(fit), smooth = smooth_map_of(fit$frame),
       gp = gp_map_of(fit$frame),
       design = lapply(fit$frame[["linpreds"]], function(lp) {
         colnames(lp[["X"]])
       }))
}

#' `fit` again on rows `i` of its data, started at its estimates; `NULL`
#' where the rows do not carry the model's design.
#'
#' A factor level or an interaction cell with no row in the resample
#' costs the design a column. What is left is another model, and with
#' the reference level gone its coefficients keep their names and change
#' their meaning, so the replicate has no value of this model's
#' coefficients.
#'
#' @noRd
refit_rows <- function(fit, held, i) {
  frame <- assemble_frame(
    fit$spec, held$data[i, , drop = FALSE],
    sparse_x = isTRUE(held$control$sparse_x), data2 = fit$data2 %||% list(),
    thres_pin = held$thres,
    # kept here, so that a missing level is a missing column whichever
    # level it is: dropped, a missing reference level would pass the
    # comparison below for a factor of a nonlinear or by = design
    drop_unused_levels = FALSE,
    predvar_map = fit$frame[["predvar_map"]], smooth_map = held$smooth,
    gp_map = held$gp, aterm_held = fit$frame[["aterm_values"]])
  same <- identical(held$design, lapply(frame[["linpreds"]], function(lp) {
    colnames(lp[["X"]])
  }))
  if (!same) return(NULL)
  if (!is.null(held$y)) frame <- influence_set_response(frame, held$y, i)
  tpl <- frame[["par_template"]]
  for (cp in names(tpl)) {
    if (length(fit$estimates[[cp]]) != length(tpl[[cp]])) return(NULL)
    tpl[[cp]][] <- fit$estimates[[cp]]
  }
  fit_assembled(fit$spec, frame, fit$bform, fit$call, REML = fit$REML,
                start = NULL, control = held$control, se = FALSE,
                lower = fit$lower, upper = fit$upper, prior = fit$prior,
                quadrature = isTRUE(fit$quadrature),
                importance = fit$importance$draws %||% 0L,
                template = tpl, data2 = fit$data2 %||% list())
}

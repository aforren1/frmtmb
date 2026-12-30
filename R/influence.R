# Deletion diagnostics: leave-one-group (or one-observation) refits.

#' Influence measures by case deletion
#'
#' Refits the model with one group (or observation) left out at a time,
#' warm-started at the full-data estimates, and collects the
#' fixed-effect and covariance-parameter changes. [cooks.distance()] on
#' the result gives the scaled fixed-effect displacement (calling it on
#' the fit itself runs `influence()` first); `dfbeta()` and `dfbetas()`
#' give the per-unit coefficient changes, raw and scaled by the
#' coefficient standard errors (the lme4 influence surface).
#' [plot.frmtmb_influence()] draws all three.
#'
#' Each deletion refits the same model, so an ordinal response keeps the
#' threshold count of the full-data fit, and the per-level counts of
#' `thres(gr = )`, whether the response is coded as integers or as an
#' ordered factor. Deleting the last
#' observation in ANY category, bottom, interior or top, leaves that
#' category's threshold in the model and unidentified, which shows as a
#' large displacement in its column, never as a shorter row or a
#' coefficient under the next column's name.
#'
#' Two deletions cannot refit the fitted model at all and are refused by
#' name. A `groups = ` deletion that removes a whole level of
#' `thres(gr = )` takes away every observation behind that level's
#' thresholds, so they could only be invented. `data = ` holding a
#' response category outside the fitted model's threshold layout, or a
#' `thres(gr = )` level the fit never saw, describes a different model. A
#' category the fit never OBSERVED is not outside that layout when
#' `thres(K)` declared it, so `data = ` may reach one of those.
#'
#' A refit that fails for any reason, these two included, leaves its row
#' `NA`, and the failures are counted. When some units failed the table
#' comes back with a warning carrying the count and the first reason;
#' when every unit failed there is no table to hand back, so that first
#' reason is raised as an error instead of a silent matrix of `NA`.
#'
#' @param model A `frmtmb_fit`.
#' @param groups Name of a random-effect grouping factor (see
#'   [ngrps()]) to delete level-wise; `NULL` deletes single
#'   observations (refuses for large n unless `force = TRUE`).
#' @param data The original model data. The default is the data the
#'   fit holds: the model frame and the variables the formula reads
#'   through a transform (`x` of `poly(x, 2)` or `log(x)`), on the rows
#'   the fit used. A data-dependent basis (`poly()`, `splines::ns()`,
#'   `scale()`, a smooth such as `s(x)`, and the baseline of
#'   frmtmb.survival's `cox()`) keeps the knots, coefficients or center
#'   of the fit in every deletion refit, as in
#'   lme4's `influence.merMod()`, so a coefficient change is not a
#'   change of basis.
#' @param force Allow observation-wise deletion for n > 500.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A `frmtmb_influence` object: `fixed` and `theta` matrices
#'   (one row per deleted unit) plus the full-data reference.
#' @examples
#' \donttest{
#' set.seed(7)
#' dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#' dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' infl <- influence(fit, groups = "g")
#' cooks.distance(infl)
#' }
#' @export
influence.frmtmb_fit <- function(model, groups = NULL, data = NULL,
                                 force = FALSE, ...) {
  require_fit_packages(model)
  # the displacement is of a coefficient vector that holds sigma's
  autocor_check_fit(model)
  frm_check_dots(...)
  # the response the fit was fitted to, which a refit() holds in its frame
  # only: the data a refit keeps are the original fit's, response too
  y_fit <- if (is.null(data) && length(model$frame[["y"]]) == 1L) {
    model$frame[["y"]][[1L]]
  }
  data <- data %||% fit_refit_data(model) %||% model$frame[["data_frame"]]
  if (NROW(y_fit) != nrow(data)) y_fit <- NULL
  if (!is.null(groups)) {
    gv <- data[[groups]]
    if (is.null(gv)) {
      frm_stop("Grouping variable '", groups, "' not found in the data",
               call. = FALSE)
    }
    units <- as.character(unique(gv))
    unit_rows <- lapply(units, function(u) which(as.character(gv) != u))
  } else {
    if (nrow(data) > 500 && !force) {
      frm_stop("Observation-wise influence for n > 500 is expensive; pass ",
               "groups = or force = TRUE", call. = FALSE)
    }
    units <- as.character(seq_len(nrow(data)))
    unit_rows <- lapply(seq_len(nrow(data)), function(i) {
      setdiff(seq_len(nrow(data)), i)
    })
  }

  # get_coef (not unlist(fixef)): aligned with vcov() rows, so mapped
  # constant-dpar coefficients stay out and cooks.distance/dfbetas
  # conform with the covariance matrix
  full_fe <- interop_coef_vector(model, simplex = FALSE)
  full_th <- model$estimates[["theta"]]
  ctl <- model$control %||% frmtmb_control()
  # one refit per unit: inheriting a verbose fit's control here would
  # print hundreds of stage lines for a result that is already a table
  ctl$verbose <- FALSE
  fe <- matrix(NA_real_, length(units), length(full_fe),
               dimnames = list(units, names(full_fe)))
  th <- matrix(NA_real_, length(units), length(full_th),
               dimnames = list(units, names(outer_theta_names(model))))

  data2 <- model$data2 %||% list()
  # Every deletion refits the SAME model, so an ordinal threshold count
  # comes from the fit and not from the subset: deleting the one row in
  # the top category used to drop a threshold, and that row of the table
  # then mixed a shorter model's coefficients with an NA.
  pin <- thres_pin_of_fit(model)
  # an s() term keeps the fit's basis too: computed again from the
  # deletion subset, its knots and reparameterization moved, and the
  # displacement of its null-space column was a change of basis
  smap <- smooth_map_of(model$frame)
  # and a gp() term its scale: from the kept rows the largest distance,
  # and an approximate field's center and boundary, moved with them
  gmap <- gp_map_of(model$frame)
  # and a family's own basis, a cox() baseline's knots
  avals <- model$frame[["aterm_values"]]
  # A refit that fails leaves its row NA, and a table of nothing but NA
  # used to come back without a word. Count them and say so: on a
  # documented argument (`data = `) whose categories do not match the
  # fit, EVERY unit fails, and silence there is worse than the error
  # 0.64.0 raised.
  n_fail <- 0L
  first_msg <- NULL
  first_unit <- NULL
  dropped <- list()
  for (i in seq_along(units)) {
    fit_i <- tryCatch(suppressWarnings({
      frame_i <- assemble_frame(model$spec,
                                data[unit_rows[[i]], , drop = FALSE],
                                sparse_x = isTRUE(ctl$sparse_x),
                                data2 = data2, thres_pin = pin,
                                drop_unused_levels =
                                  model$frame[["drop_unused_levels"]] %||%
                                  TRUE,
                                predvar_map = model$frame[["predvar_map"]],
                                smooth_map = smap, gp_map = gmap,
                                aterm_held = avals)
      if (!is.null(y_fit)) {
        frame_i <- influence_set_response(frame_i, y_fit, unit_rows[[i]])
      }
      tpl <- frame_i$par_template
      for (cp in setdiff(names(tpl), "b")) {
        if (length(model$estimates[[cp]]) == length(tpl[[cp]])) {
          tpl[[cp]][] <- model$estimates[[cp]]
        }
      }
      fit_assembled(model$spec, frame_i, model$bform, model$call,
                    REML = model$REML, start = NULL, control = ctl,
                    se = FALSE, lower = model$lower, upper = model$upper,
                    prior = model$prior,
                    quadrature = isTRUE(model$quadrature),
                    importance = model$importance$draws %||% 0L,
                    template = tpl, data2 = data2)
    }), error = keep_missing(identity))
    if (inherits(fit_i, "condition")) {
      n_fail <- n_fail + 1L
      if (is.null(first_msg)) {
        first_msg <- conditionMessage(fit_i)
        first_unit <- units[i]
      }
      next
    }
    fe_i <- interop_coef_vector(fit_i, simplex = FALSE)
    fe[i, names(fe_i)] <- fe_i
    # A refit that SUCCEEDS can still estimate fewer coefficients than the
    # full fit, because the model frame drops an unused factor level:
    # deleting the last row of a level leaves those cells NA and
    # cooks.distance() NA for that unit. It used to do that in silence.
    gone <- setdiff(names(full_fe), names(fe_i))
    if (length(gone)) dropped[[units[i]]] <- gone
    if (length(full_th) &&
        length(fit_i$estimates[["theta"]]) == length(full_th)) {
      th[i, ] <- fit_i$estimates[["theta"]]
    }
  }
  if (n_fail) {
    what <- if (is.null(groups)) "observation" else paste0("'", groups,
                                                           "' level")
    where <- paste0(" The first was ", what, " ", first_unit, ": ",
                    first_msg)
    if (n_fail == length(units)) {
      # every row would be NA, so there is no table to hand back
      frm_stop("influence(): all ", n_fail, " deletion refits failed, so ",
               "every row of the table would be NA.", where, call. = FALSE)
    }
    frm_warning("influence(): ", n_fail, " of ", length(units),
                " deletion refits failed and their rows are NA.", where,
                call. = FALSE)
  }
  if (length(dropped)) {
    nm <- names(dropped)
    gone <- unique(unlist(dropped, use.names = FALSE))
    frm_warning(
      "Deleting ", if (length(nm) == 1L) "unit " else "units ",
      paste0("'", utils::head(nm, 5L), "'", collapse = ", "),
      if (length(nm) > 5L) paste0(" and ", length(nm) - 5L, " more") else "",
      " left a design without ",
      paste0("'", utils::head(influence_coef_labels(model, gone), 5L), "'",
             collapse = ", "),
      ", so those cells are NA and cooks.distance() is NA for ",
      if (length(nm) == 1L) "that unit" else "those units",
      ". A factor level holding one row of its own disappears from the ",
      "deletion subset, and the refit then estimates one coefficient ",
      "fewer.")
  }
  structure(list(fixed = fe, theta = th, fixed_full = full_fe,
                 theta_full = full_th, groups = groups, fit = model),
            class = "frmtmb_influence")
}

#' A deletion frame with the fit's own response on the kept rows, in
#' place of the one read again from the data: after `refit()` those are
#' the original response, and the table deleted rows from a model the
#' refit was not fitted to. The frame's coding attributes stay; a frame
#' whose response does not have the kept rows' length is left alone.
#'
#' @noRd
influence_set_response <- function(frame, y_fit, rows) {
  yy <- frame[["y"]][[1L]]
  yi <- if (is.matrix(y_fit)) y_fit[rows, , drop = FALSE] else y_fit[rows]
  if (length(yy) != length(yi) || NROW(yy) != NROW(yi)) return(frame)
  yy[] <- as.vector(yi)
  frame[["y"]][[1L]] <- yy
  frame
}

#' Readable labels for influence-table columns in a warning.
#'
#' The table's own names are the internal ones, and a `cs()` coefficient's
#' internal name (`bcs3_1`) does not say which factor LEVEL vanished from
#' the deletion subset, which is the whole point of the message. Map the
#' `bcs<j>` part back to the term's design column through the frame, so
#' `bcs3_1` reads `bcs3_1 (cs fcc, boundary 1)`. Anything else is left as
#' it is.
#'
#' @noRd
influence_coef_labels <- function(fit, nms) {
  lab <- character(0)
  for (lp in fit$frame[["linpreds"]]) {
    for (ct in lp[["cs"]] %||% list()) {
      lab[ct[["par"]]] <- sub("^cs", "", ct[["label"]])
    }
  }
  vapply(nms, function(nm) {
    p <- sub("_[0-9]+$", "", nm)
    if (!nzchar(p) || is.na(lab[p]) || !p %in% names(lab)) return(nm)
    paste0(nm, " (cs ", lab[[p]], ", boundary ", sub("^.*_", "", nm), ")")
  }, "", USE.NAMES = FALSE)
}

#' theta labels for the influence table
#'
#' @noRd
outer_theta_names <- function(fit) {
  th <- fit$estimates[["theta"]]
  if (!length(th)) return(character(0))
  stats::setNames(th, paste0("theta_", seq_along(th)))
}

#' @export
print.frmtmb_influence <- function(x, n = 6, ...) {
  frm_check_dots(...)
  cd <- cooks.distance(x)
  cat("Case-deletion influence over ",
      if (is.null(x$groups)) "observations" else
        paste0("levels of '", x$groups, "'"),
      " (", nrow(x$fixed), " refits)\n\n", sep = "")
  ord <- order(cd, decreasing = TRUE)
  top <- utils::head(ord, n)
  print(data.frame(unit = rownames(x$fixed)[top],
                   cooks_d = signif(cd[top], 4)), row.names = FALSE)
  invisible(x)
}

#' Plot case-deletion influence
#'
#' Draws the [influence()] result as base-graphics index plots: Cook's
#' distances first, with the most influential cases labeled by name,
#' then one `dfbetas` panel per fixed-effect coefficient. Each `dfbetas`
#' panel carries the conventional `+/- 2 / sqrt(n)` reference band, `n`
#' being the number of deleted units (Belsley, Kuh and Welsch 1980).
#'
#' This is deliberately NOT a `car::influencePlot()` counterpart:
#' hatvalues and studentized residuals are OLS-geometry approximations
#' to case deletion that are ill-defined for a fit whose random effects
#' are marginalized by the Laplace approximation, and the refit-based
#' quantities plotted here are the exact version of what those
#' approximate.
#'
#' @param x A `frmtmb_influence` object from [influence()].
#' @param which Panels to draw: `1` is the Cook's distance plot, `1 + j`
#'   the `dfbetas` panel of the `j`th coefficient. Defaults to all of
#'   them.
#' @param ask Pause between panels; defaults to `TRUE` when more than
#'   one panel goes to an interactive device, the [plot.frmtmb_fit()]
#'   rule.
#' @param labels Number of extreme cases to label in each panel.
#' @param ... Passed to the underlying [graphics::plot()] calls.
#' @return `x`, invisibly. Called for the plots it draws.
#' @references
#' Belsley, D. A., Kuh, E. and Welsch, R. E. (1980)
#' *Regression Diagnostics*. Wiley.
#' @examples
#' \donttest{
#' set.seed(7)
#' dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#' dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = dd)
#' infl <- influence(fit, groups = "g")
#'
#' # Cook's distances only
#' plot(infl, which = 1)
#' }
#' @export
plot.frmtmb_influence <- function(x, which = NULL, ask = NULL,
                                  labels = 3L, ...) {
  cd <- cooks.distance(x)
  dfb <- dfbetas(x)
  units <- rownames(x$fixed)
  xlab <- if (is.null(x$groups)) "Observation" else
    paste0("Level of '", x$groups, "'")
  which <- which %||% seq_len(1L + ncol(dfb))
  ask <- ask %||% (length(which) > 1L && grDevices::dev.interactive())
  if (ask) {
    oask <- grDevices::devAskNewPage(TRUE)
    on.exit(grDevices::devAskNewPage(oask), add = TRUE)
  }
  if (1L %in% which) {
    infl_index_panel(cd, units, xlab, "Cook's D", "Cook's distance",
                     labels, band = NULL, from_zero = TRUE, ...)
  }
  # the Belsley-Kuh-Welsch size-adjusted cutoff, on the number of
  # DELETED UNITS rather than of observations: a group-deletion object
  # has one dfbetas row per group, and the band has to match the thing
  # being plotted
  band <- 2 / sqrt(nrow(dfb))
  for (j in seq_len(ncol(dfb))) {
    if (!(1L + j) %in% which) next
    infl_index_panel(dfb[, j], units, xlab, "dfbetas",
                     colnames(dfb)[j], labels, band = band,
                     from_zero = FALSE, ...)
  }
  invisible(x)
}

#' One index panel of plot.frmtmb_influence: values against unit
#' position, optional reference band, and the extreme cases labeled by
#' name. Labels go on the side that keeps them inside the plot region,
#' which is the only reason the position is computed rather than fixed.
#'
#' @noRd
infl_index_panel <- function(v, units, xlab, ylab, main, labels,
                             band = NULL, from_zero = FALSE, ...) {
  i <- seq_along(v)
  ok <- is.finite(v)
  if (!any(ok)) {
    frm_stop("Every deletion refit failed, so there is nothing to plot: ",
             "the influence table is all NA", call. = FALSE)
  }
  ylim <- range(c(v[ok], if (from_zero) 0, if (!is.null(band)) c(-band, band)))
  graphics::plot(i, v, xlab = xlab, ylab = ylab, main = main,
                 ylim = ylim, ...)
  graphics::abline(h = 0, lty = 2, col = "grey40")
  if (!is.null(band)) {
    graphics::abline(h = c(-band, band), lty = 3, col = 2)
  }
  k <- min(as.integer(labels), sum(ok))
  if (k < 1L) return(invisible(NULL))
  top <- utils::head(order(abs(v), decreasing = TRUE, na.last = NA), k)
  graphics::text(i[top], v[top], labels = units[top], cex = 0.8,
                 pos = ifelse(i[top] > length(v) / 2, 2L, 4L))
  invisible(NULL)
}

#' @rdname influence.frmtmb_fit
#' @export
cooks.distance.frmtmb_fit <- function(model, ...) {
  cooks.distance(influence(model, ...))
}

#' @rdname influence.frmtmb_fit
#' @export
dfbeta.frmtmb_influence <- function(model, ...) {
  # stats convention: the change when the unit is deleted,
  # full-data estimate minus leave-one-out estimate
  frm_check_dots(...)
  -sweep(model$fixed, 2, model$fixed_full)
}

#' @rdname influence.frmtmb_fit
#' @export
dfbetas.frmtmb_influence <- function(model, ...) {
  frm_check_dots(...)
  # dfbeta()'s columns are interop_coef_vector(simplex = FALSE): every
  # estimated coefficient plus an ordinal fit's thresholds, without the
  # mo() simplex that get_coef() carries for marginaleffects, and not
  # brms's population-level block. interop_vcov(simplex = FALSE) is the
  # covariance of that exact vector; vcov_estimated() is one block of
  # it, and dividing by a shorter vector recycles rather than erroring
  sweep(dfbeta(model), 2,
        sqrt(diag(interop_vcov(model$fit, simplex = FALSE))), `/`)
}

#' @export
cooks.distance.frmtmb_influence <- function(model, ...) {
  frm_check_dots(...)
  V <- interop_vcov(model$fit, simplex = FALSE)
  p <- ncol(V)
  d <- sweep(model$fixed, 2, model$fixed_full)
  # through the factor where the fit holds one: solve(V) stops as
  # computationally singular on a degree-7 raw polynomial and keeps
  # three or four digits at degree 6
  K <- if (all(is.finite(V))) coef_vcov_root(model$fit, simplex = FALSE)
  if (!is.null(K) && nrow(K) == p) {
    ok <- !apply(is.na(d), 1L, any)
    out <- rep(NA_real_, nrow(d))
    q <- if (any(ok)) root_inv_quad(K, t(d[ok, , drop = FALSE]))
    if (any(ok) && is.null(q)) {
      warn_cov_singular(model$fit, "cooks.distance()")
      q <- NaN
    }
    out[ok] <- q / p
    return(stats::setNames(out, rownames(model$fixed)))
  }
  Vi <- solve(V)
  out <- vapply(seq_len(nrow(d)), function(i) {
    di <- d[i, ]
    if (anyNA(di)) return(NA_real_)
    drop(t(di) %*% Vi %*% di) / p
  }, numeric(1))
  stats::setNames(out, rownames(model$fixed))
}

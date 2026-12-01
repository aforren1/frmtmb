# Derivatives of a fitted curve, and the step size that is not a
# constant.
#
# The derivative of a curve is a LINEAR functional of the same
# coefficients, so its standard error is an ordinary delta method once
# the derivative of the design is in hand. frm_curve_deriv() takes that
# derivative by central differences of the design rows, which is what
# gratia does, but not with the fixed eps = 1e-7 that was gratia's
# default up to 0.11.2 (0.12.1 scales its step too). That step is
# fine at order one and catastrophic at order two, because the second
# difference divides by eps^2 and turns floating-point cancellation into
# the dominant error. Measured against the exact derivative of
# f(t) = 2 sin(pi t) + 0.6 t on [0.05, 0.95]:
#
#   eps      max |d1 error|   max |d2 error|
#   1e-04    1.021e-07        2.234e-07
#   1e-06    4.033e-10        8.219e-04
#   1e-07    5.660e-09        8.165e-02
#   1e-08    4.652e-08        1.007e+01
#
# So the default step is scaled by the covariate's range and set per
# order: 1e-6 of the range for the first derivative, 1e-4 for the
# second, each within a factor of about 15 of its own optimum.
#
# Exact basis derivatives were the alternative and are not reachable:
# the design is rebuilt through predict(), which evaluates a basis and
# never differentiates one. Differentiating the basis itself would mean
# reading mgcv smooth objects out of the fitted frame, which is a deeper
# reach into the fit than these functions make anywhere else, for an error
# already at the tenth significant figure.

#' Derivatives of a fitted curve
#'
#' The first or second derivative of a fitted linear predictor with
#' respect to one covariate, on a grid, with delta-method standard errors
#' and the same pair of intervals [frm_curve()] gives: pointwise, and
#' simultaneous over the whole grid.
#'
#' The derivative is taken by central differences of the DESIGN, not of
#' the fitted values, so the estimate and its standard error describe one
#' function rather than two. Writing `D` for the differenced design and
#' `V` for the joint coefficient covariance, the reported curve is `D c`
#' and its covariance is `D V D'`, which is exact for the differenced
#' basis; the only approximation is the difference itself, and `eps`
#' controls that.
#'
#' @param object A `frmtmb_fit`, or a `frmtmb_curve` from [frm_curve()],
#'   in which case its grid and its `dpar`, `resp` and `re_formula` are
#'   reused. Its `allow_new_levels` is reused too when this call does
#'   not supply the argument; a value supplied here, `FALSE` included,
#'   wins.
#' @param var Name of the covariate to differentiate with respect to. It
#'   must be a numeric column of the grid.
#' @param order 1 or 2.
#' @param newdata The grid. Required when `object` is a fit; taken from
#'   the curve otherwise.
#' @param eps Step size. `NULL`, the default, is `1e-6` of the grid's
#'   range at `order = 1` and `1e-4` of it at `order = 2`.
#' @inheritParams frm_curve
#'
#' @return A `frmtmb_curve` data frame, as [frm_curve()] returns, whose
#'   `.estimate` is the derivative.
#'
#' @section On a difference curve:
#' A `frmtmb_curve` from `frm_curve(contrast = )` carries its second
#' grid here, so what is differentiated is the DIFFERENCE. `var` moves
#' in both grids together, so `contrast` must hold the same values of it
#' as `newdata` does.
#'
#' A new `newdata` on a difference curve needs a new `contrast` with it,
#' and a call that gives one grid and not the other is refused. Without
#' the refusal the answer would be the derivative of the FIRST curve
#' alone, for an object whose every row is a difference.
#'
#' @section Past a `ps()` knot span:
#' Warned once per [ps()] term per call, as [frm_curve()]'s
#' section describes, and counted over the grid you passed rather than
#' over the three-point stencil the design is built on. A difference
#' warns for each of its two grids and says which one.
#'
#' Past the outer knot the basis is exactly zero, so the DERIVATIVE
#' design is exactly zero and those rows carry a standard error of
#' exactly zero. They are covered with probability one, so they leave
#' the max-deviation simulation instead of standardizing a zero
#' deviation by a zero divisor; `simultaneous = TRUE` therefore still
#' returns a band, computed over the rows that carry uncertainty. A grid
#' on which EVERY row is past the outer knot has no such row, and the
#' call refuses rather than returning a band with no content.
#'
#' @seealso [frm_curve()], [frm_curve_feature()]
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = sort(runif(200)))
#' dd$y <- 2 * sin(pi * dd$x) + rnorm(200, 0, 0.4)
#' fit <- frm(bf(y ~ s(x, k = 8)),
#'            family = stats::gaussian(), data = dd)
#' g <- data.frame(x = seq(0.05, 0.95, length.out = 19))
#' d1 <- frm_curve_deriv(fit, var = "x", order = 1, newdata = g,
#'                       simultaneous = FALSE)
#' # the derivative of 2 sin(pi x) is 2 pi cos(pi x)
#' head(cbind(g, fitted = d1$.estimate, truth = 2 * pi * cos(pi * g$x)))
#' @export
frm_curve_deriv <- function(object, var, order = 1L, newdata = NULL,
                            contrast = NULL, dpar = NULL, resp = NULL,
                            re_formula = NA, allow_new_levels = FALSE,
                            level = 0.95, simultaneous = TRUE,
                            nsim = 10000L, eps = NULL, seed = NULL,
                            tol = 1e-6) {
  curve_check_level(level)
  curve_check_flag(allow_new_levels, "allow_new_levels")
  curve_check_flag(simultaneous, "simultaneous")
  if (!identical(order, 1L) && !identical(order, 2L) &&
      !identical(order, 1) && !identical(order, 2)) {
    frm_stop("`order` must be 1 (the slope) or 2 (the curvature). Higher ",
             "orders are not offered: a third central difference divides by ",
             "eps^3 and there is no step size at which it is accurate",
             call. = FALSE)
  }
  order <- as.integer(order)
  sp <- curve_spec(object, newdata, contrast, dpar, resp, re_formula,
                   allow_new_levels, !missing(allow_new_levels))
  curve_family_check(sp$fit, sp$resp)
  nd <- sp$newdata
  ct <- sp$contrast
  curve_check_contrast(nd, ct)
  curve_check_var(nd, var, sp$fit)
  curve_check_contrast_var(nd, ct, var)
  x <- as.numeric(nd[[var]])
  e <- curve_eps(eps, x, order, curve_has_exact_gp(sp$fit))

  # One perturbation pass over the stacked grid: the design at the three
  # stencil positions costs the same number of predict() calls as the
  # design at one, because a call already returns every row. A
  # difference stacks its second grid the same way, so the derivative of
  # the difference is the difference of the stencils rather than a
  # second pass.
  stack <- rbind(nd, nd, nd)
  stack[[var]] <- c(x - e, x, x + e)
  cstack <- NULL
  if (!is.null(ct)) {
    cstack <- rbind(ct, ct, ct)
    cstack[[var]] <- c(x - e, x, x + e)
  }
  parts <- curve_parts(sp$fit, stack, sp$dpar, sp$resp, sp$re_formula,
                       sp$allow_new_levels, tol, cstack)
  m <- nrow(nd)
  # the seam stacks the whole stencil once per layer, layer slowest
  per <- (seq_along(parts$layers %||% 1L) - 1L) * 3L * m
  lo <- as.vector(outer(seq_len(m), per, `+`))
  mid <- m + lo
  hi <- 2L * m + lo
  if (order == 1L) {
    D <- (parts$C[hi, , drop = FALSE] - parts$C[lo, , drop = FALSE]) / (2 * e)
    est <- (parts$eta[hi] - parts$eta[lo]) / (2 * e)
  } else {
    D <- (parts$C[hi, , drop = FALSE] - 2 * parts$C[mid, , drop = FALSE] +
            parts$C[lo, , drop = FALSE]) / e^2
    est <- (parts$eta[hi] - 2 * parts$eta[mid] + parts$eta[lo]) / e^2
  }
  Sigma <- curve_quad(D, parts$V, parts$root, parts$rest)
  # the derivative of the variance that is not coefficient uncertainty,
  # a kriging residual's and a new level's, from its sources: the
  # stencil applied to their covariance divided its rounding by e^4 at
  # order 2 and returned a standard error of 0 past an exact gp()'s data
  # (dev/reviews/2026-10-05-gpby.md, B1)
  Ed <- curve_extra_deriv(sp, nd, ct, var, order, e)
  # a stencil row along a lost direction, or one a rank-deficient fit
  # cannot estimate, takes the derivative's row
  st3 <- function(v) v[lo] | v[mid] | v[hi]
  se <- curve_se(diag(Sigma), if (is.null(Ed)) 0 else diag(Ed),
                 st3(parts$lost), st3(parts$na))
  if (!is.null(Ed)) Sigma <- Sigma + Ed
  parts$newdata <- nd
  parts$contrast <- ct
  # core counted the STENCIL it was handed, `c(x - e, x, x + e)`, which
  # reaches e past both ends of the grid; a grid ending exactly on a
  # knot is outside that and inside itself. Re-ask on the grid, and only
  # when the stencil saw something, because the stencil's point set
  # contains the grid's.
  span <- if (length(parts$span)) {
    curve_grid_span(sp, nd, ct)
  } else {
    character(0)
  }
  for (msg in span) {
    frm_warning(paste0(
      "frm_curve_deriv(): this grid leaves a ps() term's knot span, so ",
      "the derivative below is of a decaying partial sum rather than of ",
      "the fitted curve. Past the outer knot the derivative design is ",
      "exactly zero, so those rows carry a standard error of exactly ",
      "zero and drop out of the simultaneous band. ", msg),
      class = "frmtmb_ps_span_warning", call. = FALSE)
  }
  out <- curve_assemble(parts, est, se, Sigma, level, simultaneous, nsim,
                        FALSE, seed, nd,
                        what = paste0("derivative of order ", order, " in ",
                                   var,
                                   if (!is.null(ct)) ", differenced"))
  attr(out, "eps") <- e
  out
}

#' Resolve the (fit, grid, predictor) triple from either input form.
#'
#' A difference curve carries its second grid through here too. Dropping
#' it would be the worst kind of answer: the derivative or the feature
#' of the FIRST curve, returned without complaint, for an object whose
#' every printed row is a difference.
#'
#' A curve's stored `allow_new_levels` applies only when the caller did
#' not supply the argument (`anl_given` is `!missing()` in the exported
#' function). A value the caller supplies wins, `FALSE` included, so a
#' caller can still ask for the refusal on a curve stored with `TRUE`.
#' An OR of the two could not express that, and answered an explicit
#' `FALSE` on an unseen grid (dev/reviews/2026-09-29-splinecurve.md,
#' claim 2).
#'
#' @noRd
curve_spec <- function(object, newdata, contrast, dpar, resp, re_formula,
                       allow_new_levels, anl_given) {
  if (!inherits(object, "frmtmb_curve")) resp <- resp_read(object, resp)
  if (inherits(object, "frmtmb_curve")) {
    s <- attr(object, "spec")
    nd <- if (is.null(newdata)) s$newdata else newdata
    ct <- if (is.null(newdata)) s$contrast else contrast
    # a new grid replaces the stored one, and it has to replace the
    # stored CONTRAST with it. Keyed on `newdata` alone, a caller who
    # passes a grid and no second grid gets the FIRST curve's answer
    # back on a difference object, which is the silent wrong answer
    # this file's own comment says it must not return.
    if (!is.null(s$contrast) && !is.null(newdata) && is.null(contrast)) {
      frm_stop("`object` is a difference curve, so a new `newdata` needs a ",
               "new `contrast` with it. Without one the answer would be the ",
               "derivative or the feature of the FIRST curve alone, returned ",
               "without complaint for an object whose every row is a ",
               "difference. Pass both grids, or pass neither and the pair ",
               "the difference was built on is reused", call. = FALSE)
    }
    return(list(fit = attr(object, "fit"), newdata = nd, contrast = ct,
                dpar = s$dpar, resp = s$resp, re_formula = s$re_formula,
                allow_new_levels = if (anl_given) allow_new_levels else {
                  isTRUE(s$allow_new_levels)
                }))
  }
  if (is.null(newdata)) {
    frm_stop("`newdata` is required when the first argument is a fit: it is ",
             "the grid the curve is evaluated on. Pass a frmtmb_curve from ",
             "frm_curve() to reuse a grid instead", call. = FALSE)
  }
  list(fit = object, newdata = newdata, contrast = contrast, dpar = dpar,
       resp = resp, re_formula = re_formula,
       allow_new_levels = allow_new_levels)
}

#' The second grid of a difference must carry the SAME values of the
#' variable a derivative or a feature moves.
#'
#' Both of those functions replace `var` in each frame with the same
#' stencil or scan positions, so a contrast whose `var` column says
#' something else has had it overwritten. Refusing is the only honest
#' answer: the alternative is a number computed at positions the caller
#' never asked for.
#'
#' @noRd
curve_check_contrast_var <- function(nd, ct, var) {
  if (is.null(ct)) return(invisible(NULL))
  same <- !is.null(ct[[var]]) && is.numeric(ct[[var]]) &&
    isTRUE(all.equal(as.numeric(ct[[var]]), as.numeric(nd[[var]])))
  if (!same) {
    frm_stop("A derivative and a feature move '", var, "' in both grids ",
             "together, so `contrast` must hold the same values of it as ",
             "`newdata` does. Differencing against one fixed profile is a ",
             "curve rather than a derivative or a feature of one, and ",
             "frm_curve() reads it", call. = FALSE)
  }
  invisible(NULL)
}

#' @noRd
curve_check_var <- function(nd, var, fit = NULL) {
  if (!is.character(var) || length(var) != 1L) {
    frm_stop("`var` must name one covariate of the grid, as a string",
             call. = FALSE)
  }
  for (t in fit$frame[["me"]]$terms %||% list()) {
    if (!is.null(t$gr) && var %in% all.vars(t$x) && !is.null(nd[[t$gr]])) {
      frm_stop("`var` is '", var, "', the noisy variable of ", t$key, ". A ",
               "level of '", t$gr, "' holds one value of it, so it has no ",
               "derivative or feature within a level. frm_curve() reads it ",
               "across levels", call. = FALSE)
    }
  }
  if (is.null(nd[[var]])) {
    frm_stop("`var` names '", var, "', which is not a column of the grid. ",
             "The grid has: ", paste(names(nd), collapse = ", "),
             call. = FALSE)
  }
  if (!is.numeric(nd[[var]])) {
    frm_stop("A curve is differentiated with respect to a NUMERIC covariate ",
             "and '", var, "' is ", class(nd[[var]])[1L],
             ". A factor has no derivative; take a contrast instead",
             call. = FALSE)
  }
  invisible(NULL)
}

#' Whether a fit has an exact `gp()` block.
#'
#' @noRd
curve_has_exact_gp <- function(fit) {
  any(vapply(fit$frame[["re_blocks"]] %||% list(), function(bk) {
    identical(bk[["covstruct"]], "gp")
  }, NA))
}

#' The measured default step: a fraction of the covariate's own range,
#' per order. See the note at the top of this file for the sweep.
#'
#' A second difference through an exact `gp()` meets the rounding of its
#' kriging row, about 1e-10 at a kernel condition of 1e12, so its step is
#' longer: at 1e-4 of the range the standard error read 20 percent off on one
#' design of three, at 5e-4 a few parts in 1000, with the value 1e-4 of itself
#' against the kernel's own derivative (dev/ncgp-eps.R).
#'
#' @noRd
curve_eps <- function(eps, x, order, exact_gp = FALSE) {
  if (!is.null(eps)) {
    if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) ||
        eps <= 0) {
      frm_stop("`eps` must be one positive finite number, or NULL for the ",
               "measured default", call. = FALSE)
    }
    return(eps)
  }
  r <- diff(range(x))
  if (!is.finite(r) || r <= 0) r <- max(abs(x), 1)
  r * if (order == 1L) 1e-6 else if (exact_gp) 5e-4 else 1e-4
}

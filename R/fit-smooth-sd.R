# The fit-end refit of each smooth's standard deviation from the other
# side of its boundary.

#' Refit from the stop with the log standard deviation of each smooth
#' moved to the other side of its boundary, and keep the higher maximum.
#'
#' The Laplace likelihood of a smooth's sd can have a local maximum
#' inside, below a higher one at the boundary, where the smooth's wiggly
#' part is zero. nlminb stops at the inner one with code 0, and nothing
#' at that stop marks it: with the rest held, the log-likelihood is lower
#' at the boundary, and Newton steps toward it diverge.
#' On `bf(y ~ s(x1), sigma ~ s(x2))`
#' the fit stopped 0.53, 0.14 and 0.59 short on seeds 5, 8 and
#' 14, in silence, with the sd of `s(x2)` at exp(-0.40), exp(-0.80) and
#' exp(0.26). The converse happens too: a stop with the sd at the boundary
#' below a maximum inside that a probe with the rest held does not see
#' (se_sd_gain_up()). f11 seed 46 stopped 0.110 short with the sigma
#' smooth's sd at exp(-9.9), and `y ~ s(x) + (1 | g)` with g = cut(x, 10)
#' 0.092 short with the smooth's at exp(-10.5), where the maximum has the
#' smooth inside and the group's sd at zero.
#' Only a run of the optimizer finds
#' either, so each smooth sd gets one.
#'
#' The run starts at the stop with that log sd moved: down to the
#' boundary, or up to the log of its term's scale when the likelihood is
#' already flat in it there (smooth_sd_start()).
#' On ten designs, from the stop and from the tape's own start, both
#' found every gain above `grad_tol` and to the same value, and the
#' median run from the stop took 0.03 to 0.14 s against 0.04 to 0.31 s;
#' with two smooths of nearly the same
#' covariate, from the tape's start 3 of 20 seeds stayed short and from
#' the stop none. So a caller's
#' `start`, or a refit's template, still decides where the fit starts;
#' the run reads only the point the fit stopped at. The sds are asked in
#' turn, each from the best point so far, and a run is kept only when it
#' gains more than `grad_tol`, so a fit at its maximum is left as it is.
#'
#' Every fit with a smooth runs it, the refits of refit(), influence(),
#' anova() and the bootstrap among them, under REML and `profile = TRUE`
#' too: each is a maximum a short stop makes wrong in the same way. Not
#' under `importance` (whose diagnostics belong to its own optimum), nor
#' where the caller chose another optimizer or an earlier stop
#' (optctrl_stops_earlier()), as for sd_up_escape(). A quadrature fit
#' has no smooth. `frmtmb_control(smooth_sd_refit = FALSE)` turns it off
#' in fit_assembled() (user decision of 2026-11-24).
#'
#' Returns the better optimum, with the objective's state left at it and
#' `smooth_sd_refit` holding the gain and the sds whose runs were kept,
#' or NULL.
#'
#' @noRd
smooth_sd_refit <- function(fit, control, bounds, par_units = NULL,
                            tally = NULL) {
  obj <- fit$obj
  if (isTRUE(fit$quadrature) || !is.null(fit$importance) ||
        !length(obj$env$random) || is.function(control$optimizer) ||
        !identical(control$optimizer %||% "nlminb", "nlminb") ||
        optctrl_stops_earlier(control$optCtrl) ||
        !is.finite(fit$opt$objective)) {
    return(NULL)
  }
  ks <- smooth_sd_theta(fit)
  th <- fit$estimates[["theta"]]
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  p0 <- fit$opt$par
  if (!length(ks) || length(thpos) != length(th) ||
        length(om$comp) != length(p0)) {
    return(NULL)
  }
  # read at the stop, before any run moves the objective's state
  sc <- vapply(ks, function(k) {
    tryCatch(se_sd_scale(fit, k), error = keep_missing(NA_real_))
  }, 0)
  lower <- rep_len(bounds$lower %||% -Inf, length(p0))
  upper <- rep_len(bounds$upper %||% Inf, length(p0))
  tol <- control$grad_tol %||% 1e-3
  n_before <- if (!is.null(tally)) tally$n
  saved <- obj_state_save(obj)
  best <- fit$opt
  kept <- character(0)
  for (i in seq_along(ks)) {
    j <- thpos[ks[i]]
    p <- best$par
    if (!isTRUE(sc[i] > 0) || !is.finite(p[j])) next
    q <- smooth_sd_start(obj, p, j, sc[i], best$objective, lower, upper,
                         tol, tally)
    q <- pmin(pmax(q, lower), upper)
    o <- tryCatch(optimize_obj(obj, control, bounds, par_units,
                               start_par = q, tally = tally),
                  error = keep_missing(NULL))
    if (!is.null(o) && is.finite(o$objective) &&
          best$objective - o$objective > tol) {
      best <- o
      kept <- c(kept, names(ks)[i])
    }
  }
  if (!length(kept)) {
    obj_settle(obj, fit$opt, fit$opt, saved)
    return(NULL)
  }
  obj_settle(obj, fit$opt, best, saved)
  # a run replaces the optimum, whose records would go with it
  for (nm in c("stationary_escape", "mo_search")) {
    if (is.null(best[[nm]])) best[[nm]] <- fit$opt[[nm]]
  }
  # the total over every run of the objective, as mixture_starts()
  if (!is.null(tally) && !is.null(best$nonfinite_trials)) {
    best$nonfinite_trials <- (fit$opt$nonfinite_trials %||% 0L) +
      max(tally$n - n_before, 0L)
  }
  if (!is.null(tally)) best$evals <- tally$evals
  best$smooth_sd_refit <- list(gain = fit$opt$objective - best$objective,
                               sds = kept)
  best
}

#' Where smooth_sd_refit() starts the run of the log sd at position `j`
#' of the stop `p` (objective `f0`): at the boundary, `se_sd_far` below
#' the log of its scale `sc` (not above the stop, not below its lower
#' bound), unless the objective there is within `tol` of the stop's.
#' Then the sd is already where the likelihood is flat in it, at the
#' boundary, and the run starts up: at the log of the scale, or
#' `se_sd_far` above the stop when that is not above it.
#'
#' The side is read off the likelihood, not off a line on the scale: the
#' scale is in y's units only for a term in them, and se_sd_scale() reads
#' y's units for a nonlinear parameter on another scale (exp(B), 496.8
#' at y * 1000), so a line at 0.01 of it sent an sd inside the run up.
#' The one
#' evaluation is the run down's own first point.
#'
#' An objective that is not finite there says nothing about the side:
#' the inner solve can fail that far out while the likelihood still rises
#' toward the boundary. Taken as a tie, it sent the stops of one
#' measured case up, and they stayed 0.532, 0.142 and 0.589 short in
#' silence, where a run down from 2 or 5 below the scale reached each.
#' So the run-down
#' start moves nearer, to `smooth_sd_retry` below the scale in turn, and
#' only when none of them is finite does the run go up. A retry is below
#' the stop: where the scale's offset is not, it is that far below the
#' stop instead, and a retry that its lower bound holds at the stop is
#' not read. Clamped to the stop, a retry read the stop's own value, a
#' tie, and sent an sd inside up (`y ~ exp(B)` at y * 1000, with the
#' far start not finite).
#'
#' @noRd
smooth_sd_start <- function(obj, p, j, sc, f0, lower, upper, tol,
                            tally = NULL) {
  q <- p
  for (off in c(se_sd_far, smooth_sd_retry)) {
    at <- log(sc) - off
    if (off != se_sd_far && at >= p[j]) at <- p[j] - off
    q[j] <- max(min(p[j], at), lower[j])
    if (off != se_sd_far && q[j] == p[j]) next
    if (!is.null(tally)) tally$evals <- (tally$evals %||% 0L) + 1L
    fq <- tryCatch(se_quiet(obj$fn(q)), error = function(e) NA_real_)
    if (is.finite(fq)) break
  }
  if (isTRUE(abs(fq - f0) > tol)) return(q)
  up <- if (log(sc) > p[j]) log(sc) else p[j] + se_sd_far
  q[j] <- min(up, upper[j])
  q
}

#' How far below the log of its scale smooth_sd_start() moves the
#' run-down start, in turn, when the objective is not finite at
#' `se_sd_far` below it.
#'
#' @noRd
smooth_sd_retry <- c(2, 5)

#' The theta positions of the smooths' log standard deviations, named as
#' log_sd_theta_index() names them.
#'
#' @noRd
smooth_sd_theta <- function(fit) {
  sm <- integer(0)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (identical(bk[["covstruct"]], "smooth")) {
      sm <- c(sm, bk[["theta_idx"]])
    }
  }
  if (!length(sm)) return(integer(0))
  si <- tryCatch(log_sd_theta_index(fit), error = keep_missing(integer(0)))
  si[si %in% sm]
}

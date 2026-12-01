# Short review 2 of lane smoothsd (fix round 2): shared setup.
# capture_stop() fits with smooth_sd_refit() replaced by a recorder that
# keeps the stop the refit is handed (after the escapes, before
# sd_up_escape()) and returns NULL; run_from() runs the fit's own
# optimizer from a start on that stop's objective.
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
ssr_lane <- ns$smooth_sd_refit
capture_stop <- function(call_fit) {
  got <- new.env()
  utils::assignInNamespace("smooth_sd_refit", function(fit, control, bounds,
                                                       par_units = NULL,
                                                       tally = NULL) {
    if (is.null(got$fit)) {
      got$fit <- fit
      got$control <- control
      got$bounds <- bounds
      got$par_units <- par_units
      got$p <- fit$opt$par
      got$f0 <- fit$opt$objective
      ks <- ns$smooth_sd_theta(fit)
      got$ks <- ks
      got$thpos <- which(ns$outer_par_map(fit)$comp == "theta")
      got$sc <- vapply(ks, function(k) ns$se_sd_scale(fit, k), 0)
    }
    NULL
  }, "frmtmb")
  on.exit(utils::assignInNamespace("smooth_sd_refit", ssr_lane, "frmtmb"))
  f <- tt(call_fit())
  got$final <- f
  got
}
run_from <- function(g, q, optCtrl = NULL) {
  ctl <- g$control
  if (!is.null(optCtrl)) ctl$optCtrl <- utils::modifyList(ctl$optCtrl, optCtrl)
  t0 <- proc.time()[["elapsed"]]
  o <- tryCatch(suppressWarnings(ns$optimize_obj(g$fit$obj, ctl, g$bounds,
                                                 g$par_units, start_par = q)),
                error = function(e) NULL)
  list(o = o, t = proc.time()[["elapsed"]] - t0,
       gain = if (is.null(o) || !is.finite(o$objective)) NA_real_ else
         g$f0 - o$objective)
}

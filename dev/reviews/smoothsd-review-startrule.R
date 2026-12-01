# Review of lane smoothsd: the run's start. Three rules, each a copy of
# smooth_sd_refit() put in the namespace in this process only:
#   stop  the lane's (from the stop, that log sd low)
#   tape  the brief's (from the tape's start obj$par, that log sd low)
#   both  from the stop, and from the tape's start where that run loses
#   stopup from the stop, and where that loses from the stop with every
#         other near-zero log sd raised to its term's scale
# against the many-start reference. Lane build.
# Usage: Rscript <this> design seeds   (designs of smoothsd-review-designs2.R)
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
lane_fn <- ns$smooth_sd_refit
mk_rule <- function(rule) {
  f <- function(fit, control, bounds, par_units = NULL, tally = NULL) {
    obj <- fit$obj
    if (isTRUE(fit$quadrature) || !is.null(fit$importance) ||
          !length(obj$env$random) || is.function(control$optimizer) ||
          !identical(control$optimizer %||% "nlminb", "nlminb") ||
          optctrl_stops_earlier(control$optCtrl) ||
          !is.finite(fit$opt$objective)) {
      return(NULL)
    }
    ks <- smooth_sd_theta(fit)
    om <- outer_par_map(fit)
    thpos <- which(om$comp == "theta")
    p0 <- fit$opt$par
    if (!length(ks)) return(NULL)
    sc <- vapply(ks, function(k) {
      tryCatch(se_sd_scale(fit, k), error = keep_missing(NA_real_))
    }, 0)
    lower <- rep_len(bounds$lower %||% -Inf, length(p0))
    upper <- rep_len(bounds$upper %||% Inf, length(p0))
    tol <- control$grad_tol %||% 1e-3
    saved <- obj_state_save(obj)
    best <- fit$opt
    kept <- character(0)
    tape0 <- obj$par
    for (i in seq_along(ks)) {
      j <- thpos[ks[i]]
      p <- best$par
      if (!isTRUE(sc[i] > 0) || !is.finite(p[j]) ||
            p[j] < log(se_sd_escape_frac * sc[i])) {
        next
      }
      # stopup: the stop with every OTHER log sd that sits near zero
      # raised to its term's scale, so the run can leave that boundary
      p_up <- p
      for (k2 in unique(log_sd_theta_index(fit))) {
        j2 <- thpos[k2]
        if (j2 == j) next
        s2 <- tryCatch(se_sd_scale(fit, k2), error = keep_missing(NA_real_))
        if (isTRUE(s2 > 0) && p[j2] < log(se_sd_escape_frac * s2)) {
          p_up[j2] <- log(s2)
        }
      }
      froms <- switch(RULE, stop = list(p), tape = list(tape0),
                      both = list(p, tape0),
                      stopup = if (identical(p_up, p)) list(p) else
                        list(p, p_up))
      for (q in froms) {
        q[j] <- max(log(sc[i]) - se_sd_far, lower[j])
        q <- pmin(pmax(q, lower), upper)
        o <- tryCatch(optimize_obj(obj, control, bounds, par_units,
                                   start_par = q, tally = tally),
                      error = keep_missing(NULL))
        if (!is.null(o) && is.finite(o$objective) &&
              best$objective - o$objective > tol) {
          best <- o
          kept <- c(kept, names(ks)[i])
          break
        }
      }
    }
    if (!length(kept)) {
      obj_settle(obj, fit$opt, fit$opt, saved)
      return(NULL)
    }
    obj_settle(obj, fit$opt, best, saved)
    if (!is.null(tally)) best$evals <- tally$evals
    best$smooth_sd_refit <- list(gain = fit$opt$objective - best$objective,
                                 sds = kept)
    best
  }
  body(f) <- do.call(substitute, list(body(f), list(RULE = rule)))
  environment(f) <- ns
  f
}
rules <- list(stop = lane_fn, tape = mk_rule("tape"), both = mk_rule("both"),
              stopup = mk_rule("stopup"))
src <- readLines("dev/reviews/smoothsd-review-designs2.R")
# take rv_design() only
i0 <- grep("^rv_design <- function", src)
i1 <- grep("^for \\(seed in seeds\\)", src) - 1L
eval(parse(text = src[i0:i1]))
a <- commandArgs(TRUE)
id <- a[1]
seeds <- eval(parse(text = a[2]))
for (seed in seeds) {
  ds <- rv_design(id, seed)
  out <- character(0)
  lls <- c()
  for (r in names(rules)) {
    utils::assignInNamespace("smooth_sd_refit", rules[[r]], "frmtmb")
    t0 <- proc.time()[["elapsed"]]
    f <- tt(do.call(frm, c(list(ds$fo, data = ds$d), ds$args)))
    t <- proc.time()[["elapsed"]] - t0
    lls[r] <- llv(f)
    if (!iserr(f)) nth <- length(f$estimates$theta)
    out <- c(out, sprintf("%s %.6f t %.2f", r, llv(f), t))
  }
  utils::assignInNamespace("smooth_sd_refit", lane_fn, "frmtmb")
  ref <- ref_ll(ds$fo, ds$d, ds$args, rep(0, nth))
  ref <- max(ref, lls, na.rm = TRUE)
  cat(sprintf("design %s seed %d ref %.6f | %s | gaps %s\n", id, seed, ref,
              paste(out, collapse = " | "),
              paste(sprintf("%s %.6f", names(lls), lls - ref),
                    collapse = " ")))
}

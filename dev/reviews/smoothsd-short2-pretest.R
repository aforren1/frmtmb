# Short review 2 of lane smoothsd: could a cheap pre-test skip a run that
# ends where it started? For each run the rule makes (smooth_sd_start()),
# on the stop the refit is handed:
#   full   the lane's run (default optCtrl)
#   loose  the same start with rel.tol = 1e-4 (a pre-test); where it
#          gains more than grad_tol, a full run from its end finishes
# with iterations, time and gain of each, and the held objective at the
# start minus the stop's (a pre-test that runs nothing).
# Lane build. Usage: Rscript <this> design seeds [design seeds ...]
source("dev/reviews/smoothsd-short2-common.R")
source("dev/smoothsd-designs.R")
src <- readLines("dev/reviews/smoothsd-review-designs2.R")
i0 <- grep("^rv_design <- function", src)
i1 <- grep("^for \\(seed in seeds\\)", src) - 1L
eval(parse(text = src[i0:i1]))
csrc <- readLines("dev/reviews/smoothsd-review-cost.R")
i0 <- grep("^mk <- function", csrc)
i1 <- grep("^for \\(seed in seq_len", csrc) - 1L
eval(parse(text = sub("^mk <- function", "mk_cost <- function", csrc[i0:i1])))
mk <- function(id, seed) {
  if (id %in% smoothsd_ids) {
    ds <- smoothsd_design(id, seed)
    return(function() smoothsd_fit(ds))
  }
  if (id %in% c("add8", "t2by")) {
    ds <- mk_cost(id, seed)
    return(function() frm(ds$fo, data = ds$d))
  }
  ds <- rv_design(id, seed)
  function() do.call(frm, c(list(ds$fo, data = ds$d), ds$args))
}
a <- commandArgs(TRUE)
specs <- split(a, rep(seq_len(length(a) / 2), each = 2))
for (sp in specs) for (seed in eval(parse(text = sp[2]))) {
  id <- sp[1]
  g <- capture_stop(mk(id, seed))
  if (is.null(g$fit)) next
  tol <- g$control$grad_tol %||% 1e-3
  lower <- rep_len(g$bounds$lower %||% -Inf, length(g$p))
  upper <- rep_len(g$bounds$upper %||% Inf, length(g$p))
  saved <- ns$obj_state_save(g$fit$obj)
  for (i in seq_along(g$ks)) {
    j <- g$thpos[g$ks[i]]
    ns$obj_state_restore(g$fit$obj, saved)
    q <- ns$smooth_sd_start(g$fit$obj, g$p, j, g$sc[i], g$f0, lower, upper,
                            tol)
    dir <- if (q[j] < g$p[j]) "down" else "up"
    held <- tryCatch(g$fit$obj$fn(q), error = function(e) NA_real_) - g$f0
    ns$obj_state_restore(g$fit$obj, saved)
    rf <- run_from(g, q)
    ns$obj_state_restore(g$fit$obj, saved)
    rl <- run_from(g, q, optCtrl = list(rel.tol = 1e-4))
    fin <- NULL
    if (isTRUE(rl$gain > tol)) fin <- run_from(g, rl$o$par)
    cat(sprintf(paste0("%s seed %d theta %d %s held %.4g | full iter %s ",
                       "t %.2f gain %.6f | loose iter %s t %.2f gain %.6f",
                       " | finish %s\n"),
                id, seed, g$ks[i], dir, held,
                rf$o$iterations %||% NA, rf$t, rf$gain,
                rl$o$iterations %||% NA, rl$t, rl$gain,
                if (is.null(fin)) "-" else
                  sprintf("iter %s t %.2f gain %.6f", fin$o$iterations,
                          fin$t, fin$gain)))
  }
}

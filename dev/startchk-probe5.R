# Lane startchk probe 5: which part of the units change moves a case.
# For a case's draw 0, fits with starts = 0, then runs the 16 starts four
# ways and summarizes each (value read on the user tape):
#   raw:      box +-2, stats::nlminb() unscaled (the first build)
#   box:      box +-2 par_units, stats::nlminb() unscaled
#   scale:    box +-2 par_units, stats::nlminb(scale = 1 / par_units)
#   runner:   box +-2 par_units, optimize_obj() (the second build)
#   rawrun:   box +-2, optimize_obj()
# Per way: starts within 1e-3 of the fit, below it by more than 1e-3,
# the best end minus the fit, failed runs, seconds, evaluations.
#   mbox:     box +-2 max(1, par_units), stats::nlminb() unscaled
#   mrun:     box +-2 max(1, par_units), optimize_obj()
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe5.R <lib> <ids,comma>
a <- commandArgs(TRUE)
source("dev/startchk-corpus/lib.R")
fc_setup(a[1])
ns <- asNamespace("frmtmb")
for (id in strsplit(a[2], ",")[[1]]) tryCatch({
  cs <- fc_load_cases(id)[[1]]
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  fit <- fc_capture(cs$fit(d, control = frmtmb_control(starts = 0)))$value
  obj <- fit$obj
  pf <- as.numeric(fit$opt$par)
  np <- length(pf)
  fn0 <- function(q) {
    v <- tryCatch(as.numeric(obj$fn(q)), error = function(e) NaN)
    if (length(v) == 1L && is.finite(v)) v else NaN
  }
  vfit <- fn0(pf)
  u <- rep_len(fit$par_units %||% 1, np)
  bd <- fit$cache$bounds
  lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
  hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
  cat(sprintf("\n== %s: np %d fit value %.6f (opt %.6f); prior %s; par_units %s\n",
              id, np, vfit, fit$opt$objective,
              length(fit$resolved_prior %||% list()),
              paste(signif(u, 3), collapse = " ")))
  saved <- ns$obj_state_save(obj)
  p0 <- ns$cert_starts_cold(fit, obj)
  cat("cold start:", paste(signif(p0, 4), collapse = " "), "\n")
  k <- 16L
  st_raw <- ns$cert_starts_points(p0, k, lo, hi)
  st_u <- ns$cert_starts_points(p0, k, lo, hi, u)
  st_m <- ns$cert_starts_points(p0, k, lo, hi, pmax(1, u))
  gr <- function(q) as.numeric(obj$gr(q))
  for (how in c("raw", "box", "scale", "runner", "rawrun", "mbox", "mrun")) {
    st <- if (how %in% c("raw", "rawrun")) st_raw else if (how %in% c("mbox", "mrun")) st_m else st_u
    ev <- numeric(k)
    ne <- 0L
    fn <- function(q) {
      ne <<- ne + 1L
      fn0(q)
    }
    failed <- 0L
    t1 <- proc.time()[["elapsed"]]
    for (j in seq_len(k)) {
      r <- tryCatch(suppressWarnings(suppressMessages(switch(how,
        raw = , box = , mbox = stats::nlminb(st[j, ], fn, gr, lower = lo, upper = hi,
          control = list(iter.max = 1000, eval.max = 1000)),
        scale = stats::nlminb(st[j, ], fn, gr, scale = 1 / u, lower = lo,
          upper = hi, control = list(iter.max = 1000, eval.max = 1000)),
        {
          ctl <- fit$control
          ctl$optimizer <- "nlminb"
          ctl$restarts <- 0L
          ctl$optCtrl <- list(iter.max = 1000, eval.max = 1000)
          ns$optimize_obj(list(par = obj$par, fn = fn, gr = gr, env = obj$env),
                          ctl, list(lower = lo, upper = hi),
                          if (how %in% c("runner", "mrun")) u else NULL,
                          start_par = st[j, ])
        }))), error = function(e) e)
      if (inherits(r, "error") || !all(is.finite(r$par))) {
        failed <- failed + 1L
        ev[j] <- NA
        if (inherits(r, "error")) cat("   ", how, j, "error:",
                                      conditionMessage(r), "\n")
      } else ev[j] <- fn0(r$par)
    }
    s <- proc.time()[["elapsed"]] - t1
    ns$obj_state_restore(obj, saved)
    dv <- ev - vfit
    cat(sprintf("%-7s reach %2d below %2d best %+.5g failed %d %.2fs evals %d | %s\n",
                how, sum(abs(dv) <= 1e-3, na.rm = TRUE),
                sum(dv < -1e-3, na.rm = TRUE),
                suppressWarnings(min(dv, na.rm = TRUE)), failed, s, ne,
                paste(sprintf("%.3g", dv), collapse = " ")))
  }
}, error = function(e) cat("\n==", id, "PROBE ERROR:", conditionMessage(e), "\n"))
cat("STARTCHK PROBE5 DONE\n")

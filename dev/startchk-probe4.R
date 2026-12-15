# Lane startchk probe 4: the start runs of the check, one by one. For a
# case's draw 0, fits with starts = 0, then runs the 16 starts two ways:
#   raw:    the shipped box (+-2 in the optimizer's coordinates) and
#           stats::nlminb() on fit$obj unscaled (the first build);
#   units:  the box +-2 par_units around the cold start, and the fit's
#           own runner (optimize_obj() with par_units and restarts = 0).
# Per start: seconds, iterations, evaluations, end value minus the fit's,
# the convergence message, and the first iteration whose value is within
# 1e-3 of its end. Also the fit's own seconds, iterations, evaluations.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe4.R <lib> <ids,comma>
a <- commandArgs(TRUE)
source("dev/startchk-corpus/lib.R")
fc_setup(a[1])
ns <- asNamespace("frmtmb")
for (id in strsplit(a[2], ",")[[1]]) {
  cs <- fc_load_cases(id)[[1]]
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  t0 <- proc.time()[["elapsed"]]
  fit <- fc_capture(cs$fit(d, control = frmtmb_control(starts = 0)))$value
  tfit <- proc.time()[["elapsed"]] - t0
  obj <- fit$obj
  pf <- as.numeric(fit$opt$par)
  np <- length(pf)
  vfit <- as.numeric(obj$fn(pf))
  u <- fit$par_units %||% rep(1, np)
  u <- rep_len(u, np)
  bd <- fit$cache$bounds
  lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
  hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
  cat(sprintf("\n== %s: tier %s np %d fit %.2fs iter %s evals %s obj %.6f; par_units %s; opt_basis %s; fn scale %s\n",
              id, fit$cert$scope$tier, np, tfit,
              fit$opt$iterations %||% NA,
              paste(fit$opt$evaluations %||% NA, collapse = "/"), vfit,
              paste(signif(u, 3), collapse = " "),
              !is.null(obj$env$.frmtmb_opt_basis),
              tryCatch(ns$opt_fn_scale(obj, "nlminb"), error = function(e) NA)))
  # one fn evaluation and one gradient at the fit, timed
  te <- system.time(for (i in 1:20) obj$fn(pf))[["elapsed"]] / 20
  tg <- system.time(for (i in 1:20) obj$gr(pf))[["elapsed"]] / 20
  cat(sprintf("fn %.4fs gr %.4fs per call at the fit\n", te, tg))
  saved <- ns$obj_state_save(obj)
  p0 <- ns$cert_starts_cold(fit, obj)
  k <- 16L
  st_raw <- ns$cert_starts_points(p0, k, lo, hi)
  # the units box: the same Halton points, each coordinate's width in
  # its own units
  z <- (st_raw - matrix(p0, k, np, byrow = TRUE))
  st_u <- matrix(p0, k, np, byrow = TRUE) + z * matrix(u, k, np, byrow = TRUE)
  eps <- 1e-8 * pmax(1, abs(st_u))
  st_u <- pmin(pmax(st_u, matrix(lo, k, np, byrow = TRUE) + eps),
               matrix(hi, k, np, byrow = TRUE) - eps)
  for (how in c("raw", "units")) {
    st <- if (how == "raw") st_raw else st_u
    rows <- character()
    tot <- 0
    for (j in seq_len(k)) {
      tr <- numeric()
      ne <- 0L
      fn <- function(q) {
        ne <<- ne + 1L
        v <- tryCatch(as.numeric(obj$fn(q)), error = function(e) NaN)
        if (length(v) == 1L && is.finite(v)) {
          tr <<- c(tr, v)
          v
        } else NaN
      }
      gr <- function(q) as.numeric(obj$gr(q))
      t1 <- proc.time()[["elapsed"]]
      r <- tryCatch(suppressWarnings(suppressMessages(if (how == "raw") {
        stats::nlminb(st[j, ], objective = fn, gradient = gr, lower = lo,
                      upper = hi,
                      control = list(iter.max = 1000, eval.max = 1000))
      } else {
        o2 <- obj
        ctl <- fit$control
        ctl$restarts <- 0L
        env <- environment()
        o2 <- list(par = obj$par, fn = fn, gr = gr, env = obj$env)
        ns$optimize_obj(o2, ctl, list(lower = lo, upper = hi), u,
                        start_par = st[j, ])
      })), error = function(e) e)
      s <- proc.time()[["elapsed"]] - t1
      tot <- tot + s
      if (inherits(r, "error")) {
        rows <- c(rows, sprintf("  %2d ERROR %s (%.2fs)", j,
                                conditionMessage(r), s))
        next
      }
      ve <- tryCatch(as.numeric(obj$fn(r$par)), error = function(e) NaN)
      fin <- which(abs(tr - ve) <= 1e-3)
      rows <- c(rows, sprintf(
        "  %2d %.2fs iter %4s evals %4d end-fit %+.4g conv %s first-within-1e-3 %s best-before %.4g msg %s",
        j, s, r$iterations %||% NA, ne, ve - vfit, r$convergence,
        if (length(fin)) fin[1] else NA,
        if (length(tr)) min(tr) - vfit else NA, substr(r$message, 1, 40)))
    }
    ns$obj_state_restore(obj, saved)
    cat(sprintf("-- %s: %.2fs for %d starts\n", how, tot, k))
    cat(rows, sep = "\n")
  }
}
cat("STARTCHK PROBE4 DONE\n")

# Lane smoothsd, item 5923: where should the refit start? On the F11
# design (dev/smoothsd-f11.R), for each smooth log sd k of the default
# fit, three restarts of the fit's own optimizer (optimize_obj(), its
# bounds and units), each with that log sd at `low`:
#   tape: the tape's start (the cold start, obj$par) with theta_k = low
#   stop: the stop (opt$par) with theta_k = low
#   mix:  the cold start with every theta at the stop's, theta_k = low
# Usage: SMOOTHSD_ARM=before Rscript dev/smoothsd-probe1.R [seeds] [low]
source("dev/smoothsd-common.R")
ns <- asNamespace("frmtmb")
a <- commandArgs(TRUE)
seeds <- if (length(a)) eval(parse(text = a[1])) else 1:20
lowarg <- if (length(a) > 1) a[2] else "rel10"
fo <- bf(y ~ s(x1), sigma ~ s(x2))
for (seed in seeds) {
  d <- f11_data(seed)
  f <- frm(fo, data = d)
  obj <- f$obj
  p <- f$opt$par
  p0 <- obj$par
  om <- ns$outer_par_map(f)
  thpos <- which(om$comp == "theta")
  sdi <- ns$log_sd_theta_index(f)
  bounds <- f$cache$bounds
  cat(sprintf("seed %d ll %.6f theta %s\n", seed, -f$opt$objective,
              paste(sprintf("%.3f", f$estimates$theta), collapse = " ")))
  for (k in sdi) {
    j <- thpos[k]
    sc <- ns$se_sd_scale(f, k)
    low <- if (lowarg == "rel10") log(sc) - 10 else as.numeric(lowarg)
    for (how in c("tape", "stop", "mix")) {
      q <- switch(how, tape = p0, stop = p, mix = {
        x <- p0; x[thpos] <- p[thpos]; x
      })
      q[j] <- low
      t0 <- proc.time()[["elapsed"]]
      o <- tryCatch(ns$optimize_obj(obj, f$control, bounds, f$par_units,
                                    start_par = q),
                    error = function(e) NULL)
      t1 <- proc.time()[["elapsed"]] - t0
      cat(sprintf(paste0("  k %d sc %.3f low %.2f %s: ll %.6f gain %.6f ",
                         "t %.2f th %s\n"),
                  k, sc, low, how,
                  if (is.null(o)) NA else -o$objective,
                  if (is.null(o)) NA else f$opt$objective - o$objective,
                  t1, if (is.null(o)) "-" else
                    paste(sprintf("%.2f", o$par[thpos]), collapse = " ")))
    }
    # restore the state at the stop
    obj$fn(p)
  }
}

# Lane smoothsd, item 5923: the refit's start, from the stop or from the
# tape's start, on the designs of dev/smoothsd-designs.R. For each smooth
# log sd k of the default fit, the fit's own optimizer (optimize_obj())
# from (stop) the stop and (tape) the tape's start, each with theta_k at
# log(scale) - 10; `near` marks a log sd already below 0.01 of its scale.
# Usage: SMOOTHSD_ARM=before Rscript dev/smoothsd-probe2.R id seeds
source("dev/smoothsd-common.R")
source("dev/smoothsd-designs.R")
ns <- asNamespace("frmtmb")
a <- commandArgs(TRUE)
id <- a[1]
seeds <- eval(parse(text = a[2]))
smooth_k <- function(f) {
  k <- integer(0)
  for (bk in f$frame$re_blocks) {
    if (identical(bk$covstruct, "smooth")) k <- c(k, bk$theta_idx)
  }
  k
}
for (seed in seeds) {
  ds <- smoothsd_design(id, seed)
  t0 <- proc.time()[["elapsed"]]
  f <- tt(smoothsd_fit(ds))
  t0 <- proc.time()[["elapsed"]] - t0
  if (iserr(f)) {
    cat(sprintf("%s seed %d ERROR %s\n", id, seed, f$msg))
    next
  }
  obj <- f$obj
  p <- f$opt$par
  om <- ns$outer_par_map(f)
  thpos <- which(om$comp == "theta")
  bounds <- f$cache$bounds
  out <- character(0)
  for (k in smooth_k(f)) {
    j <- thpos[k]
    sc <- ns$se_sd_scale(f, k)
    low <- log(sc) - 10
    near <- p[j] < log(0.01 * sc)
    g <- c(stop = NA, tape = NA)
    tm <- c(stop = NA, tape = NA)
    for (how in c("stop", "tape")) {
      q <- if (how == "stop") p else obj$par
      q[j] <- low
      t1 <- proc.time()[["elapsed"]]
      o <- tryCatch(suppressWarnings(
        ns$optimize_obj(obj, f$control, bounds, f$par_units, start_par = q)),
        error = function(e) NULL)
      tm[how] <- proc.time()[["elapsed"]] - t1
      g[how] <- if (is.null(o)) NA else f$opt$objective - o$objective
      obj$fn(p)
    }
    out <- c(out, sprintf("k%d %.2f%s stop %.6f (%.2fs) tape %.6f (%.2fs)",
                          k, p[j], if (near) "*" else "", g["stop"],
                          tm["stop"], g["tape"], tm["tape"]))
  }
  cat(sprintf("%s seed %d ll %.6f code %s t %.2f warn %s | %s\n", id, seed,
              llv(f), f$opt$convergence, t0, wsum(f),
              paste(out, collapse = " | ")))
}

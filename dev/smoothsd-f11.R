# Lane smoothsd, item 5923: bf(y ~ s(x1), sigma ~ s(x2)), gaussian, the
# F11 design of dev/nlstop2-f11.R. The default fit against the refits
# with one or every log sd started at -10 (the rest at the default
# start, as dev/nlstop2-f11.R), the reference being the best of all.
# Usage: SMOOTHSD_ARM=before|after Rscript dev/smoothsd-f11.R [seeds]
source("dev/smoothsd-common.R")
a <- commandArgs(TRUE)
seeds <- if (length(a)) eval(parse(text = a[1])) else 1:20
fo <- bf(y ~ s(x1), sigma ~ s(x2))
for (seed in seeds) {
  d <- f11_data(seed)
  t0 <- proc.time()[["elapsed"]]
  r0 <- tt(frm(fo, data = d))
  t0 <- proc.time()[["elapsed"]] - t0
  th <- r0$estimates$theta
  best <- llv(r0)
  for (k in c(seq_along(th), 0L)) {
    st <- th
    if (k) st[k] <- -10 else st[] <- -10
    r <- tt(frm(fo, data = d, start = list(theta = st)))
    best <- max(best, llv(r), na.rm = TRUE)
  }
  ss <- r0$opt$smooth_sd_refit
  cat(sprintf(paste0("seed %d ll %.6f code %s t %.2f warn %s msg %d ",
                     "theta %s best %.6f gap %.6f refit %s\n"),
              seed, llv(r0), r0$opt$convergence, t0, wsum(r0),
              length(attr(r0, "m")),
              paste(sprintf("%.3f", th), collapse = " "), best,
              llv(r0) - best,
              if (is.null(ss)) "-" else paste(format(ss, digits = 4),
                                               collapse = " ")))
}

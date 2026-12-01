# Review of lane smoothsd: 5923 before/after against a many-start
# reference, at y times `yscale` (the likelihood is equivariant in the
# scale of y: log sigma shifts by log(yscale), the smooth sds of mu scale
# by yscale, the sd of a smooth in sigma's predictor does not change).
# Usage: SMOOTHSD_ARM=before|after Rscript <this> seeds yscale
source("dev/reviews/smoothsd-review-common.R")
a <- commandArgs(TRUE)
seeds <- if (length(a) >= 1) eval(parse(text = a[1])) else 1:20
ysc <- if (length(a) >= 2) as.numeric(a[2]) else 1
fo <- bf(y ~ s(x1), sigma ~ s(x2))
for (seed in seeds) {
  d <- f11_data(seed)
  d$y <- d$y * ysc
  t0 <- proc.time()[["elapsed"]]
  r0 <- tt(frm(fo, data = d))
  t0 <- proc.time()[["elapsed"]] - t0
  th <- r0$estimates$theta
  ref <- ref_ll(fo, d, list(), th)
  ss <- r0$opt$smooth_sd_refit
  # state checks: logLik equals minus the objective at opt$par
  fnv <- tryCatch(-as.numeric(r0$obj$fn(r0$opt$par)), error = function(e) NA)
  cat(sprintf(paste0("yscale %g seed %d ll %.6f code %s t %.2f warn %s ",
                     "theta %s ref %.6f (%s) gap %.6f refit %s\n"),
              ysc, seed, llv(r0), r0$opt$convergence, t0, wsum(r0),
              paste(sprintf("%.3f", th), collapse = " "), ref,
              attr(ref, "from"), llv(r0) - ref,
              if (is.null(ss)) "-" else paste(format(unlist(ss), digits = 4),
                                               collapse = " ")))
}

# Short review of lane smoothsd, fix round 1: a consequence of the scale
# read for a nonlinear parameter that is not on y's scale. The same model
# spelled two ways, gaussian(link = "log") with mu ~ s(x) + s(x2), and
# bf(y ~ exp(B), B ~ s(x) + s(x2), nl = TRUE), at y * c (c = 1, 1000);
# each fit against the many-start reference of its own spelling.
# Lane build. Usage: Rscript <this> seeds c
source("dev/reviews/smoothsd-review-common.R")
a <- commandArgs(TRUE)
seeds <- eval(parse(text = a[1]))
cc <- as.numeric(a[2])
for (seed in seeds) {
  d <- f11_data(seed)
  # a positive mean on the log scale: exp of gamSim's additive predictor
  d$y <- exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
    exp(stats::rnorm(nrow(d), 0, 0.05))
  d$y <- d$y * cc
  sp <- list(
    loglink = list(fo = bf(y ~ s(x1) + s(x2)),
                   args = list(family = gaussian(link = "log"))),
    nl = list(fo = bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE),
              args = list()))
  out <- character(0)
  for (nm in names(sp)) {
    f <- tt(do.call(frm, c(list(sp[[nm]]$fo, data = d), sp[[nm]]$args)))
    if (iserr(f)) { out <- c(out, paste(nm, "ERROR", f$msg)); next }
    ref <- ref_ll(sp[[nm]]$fo, d, sp[[nm]]$args, f$estimates$theta, nr = 4)
    out <- c(out, sprintf("%s ll %.6f gap %.6f theta %s refit %s", nm,
                          llv(f), llv(f) - ref,
                          paste(sprintf("%.2f", f$estimates$theta),
                                collapse = " "),
                          format(f$opt$smooth_sd_refit$gain %||% NA,
                                 digits = 4)))
  }
  cat(sprintf("c %g seed %d | %s\n", cc, seed, paste(out, collapse = " | ")))
}

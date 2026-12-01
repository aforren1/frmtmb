# Short review of lane smoothsd, fix round 1: where the run up from the
# boundary starts. From the stop, the smooth log sd at its boundary moved
# to log(scale) + off for off in 0, -0.5, -1, -1.5, -2, -3; a run of the
# fit's own optimizer each, timed, with the refit mocked off for the fit
# itself so the stop is the raw one. Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
ssr <- ns$smooth_sd_refit
src <- readLines("dev/reviews/smoothsd-review-designs.R")
i0 <- grep("^rv_design <- function", src)
i1 <- grep("^for \\(seed in seeds\\)", src) - 1L
eval(parse(text = src[i0:i1]))
fo <- bf(y ~ s(x1), sigma ~ s(x2))
cases <- list(list("f11 46", fo, f11_data(46), list()),
              list("smre 20", bf(y ~ s(x) + (1 | g)),
                   rv_design("smre", 20)$d, list()),
              list("f11reml 2", fo, f11_data(2), list(REML = TRUE)),
              list("f11reml 3", fo, f11_data(3), list(REML = TRUE)))
offs <- c(0, -0.5, -1, -1.5, -2, -3)
utils::assignInNamespace("smooth_sd_refit", function(...) NULL, "frmtmb")
for (cs in cases) {
  f <- do.call(frm, c(list(cs[[2]], data = cs[[3]]), cs[[4]]))
  p <- f$opt$par
  thp <- which(ns$outer_par_map(f)$comp == "theta")
  saved <- ns$obj_state_save(f$obj)
  for (k in ns$smooth_sd_theta(f)) {
    sc <- ns$se_sd_scale(f, k)
    if (p[thp[k]] >= log(0.01 * sc)) next
    for (o in offs) {
      ns$obj_state_restore(f$obj, saved)
      q <- p
      q[thp[k]] <- log(sc) + o
      t0 <- proc.time()[["elapsed"]]
      r <- ns$optimize_obj(f$obj, f$control, f$cache$bounds, f$par_units,
                           start_par = q)
      cat(sprintf("%-10s theta %d stop %.2f start %.2f (off %4.1f): gain %.6f t %.2f\n",
                  cs[[1]], k, p[thp[k]], q[thp[k]], o,
                  f$opt$objective - r$objective,
                  proc.time()[["elapsed"]] - t0))
    }
  }
  ns$obj_state_restore(f$obj, saved)
}
utils::assignInNamespace("smooth_sd_refit", ssr, "frmtmb")

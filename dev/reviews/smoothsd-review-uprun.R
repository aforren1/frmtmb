# Review of lane smoothsd: the converse run. From the stop, a smooth log
# sd that sits at the boundary moved UP to log(scale) (a run of the fit's
# own optimizer, not the held probe of se_sd_gain_up()), on f11 seed 46
# and smre seed 20, both short on both builds with the smooth's sd at its
# boundary. Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
up_run <- function(lbl, f) {
  p <- f$opt$par
  thp <- which(ns$outer_par_map(f)$comp == "theta")
  saved <- ns$obj_state_save(f$obj)
  for (k in ns$smooth_sd_theta(f)) {
    sc <- ns$se_sd_scale(f, k)
    for (v in c(log(sc), log(sc) - 2, 0)) {
      ns$obj_state_restore(f$obj, saved)
      q <- p
      q[thp[k]] <- v
      o <- ns$optimize_obj(f$obj, f$control, f$cache$bounds, f$par_units,
                           start_par = q)
      cat(sprintf("%s theta %d from %.3f: gain %.6f theta %s\n", lbl, k, v,
                  f$opt$objective - o$objective,
                  paste(sprintf("%.3f", o$par[thp]), collapse = " ")))
    }
  }
  ns$obj_state_restore(f$obj, saved)
}
up_run("f11 seed 46", frm(bf(y ~ s(x1), sigma ~ s(x2)), data = f11_data(46)))
set.seed(20)
n <- 200
x <- runif(n); g <- factor(cut(x, 10))
d <- data.frame(x, g, y = 0.5 * x + rnorm(10, 0, 0.2)[g] + rnorm(n, 0, 0.6))
up_run("smre seed 20", frm(bf(y ~ s(x) + (1 | g)), data = d))

# Review of lane smoothsd: smre seed 20 in detail. From the stop, the
# smooth's log sd low and the group's log sd at a grid of values; and the
# sd up-probe (se_sd_gain_up()) at the end of the lane's own run.
# Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
set.seed(20)
n <- 200
x <- runif(n); g <- factor(cut(x, 10))
d <- data.frame(x, g, y = 0.5 * x + rnorm(10, 0, 0.2)[g] + rnorm(n, 0, 0.6))
fo <- bf(y ~ s(x) + (1 | g))
f0 <- frm(fo, data = d)
p <- f0$opt$par
thp <- which(ns$outer_par_map(f0)$comp == "theta")
cat("stop theta", p[thp], "obj", f0$opt$objective, "\n")
cat("log_sd_theta_index:", ns$log_sd_theta_index(f0), "\n")
sc <- vapply(1:2, function(k) ns$se_sd_scale(f0, k), 0)
cat("scales", sc, "lines", log(0.01 * sc), "\n")
bnd <- f0$cache$bounds
saved <- ns$obj_state_save(f0$obj)
for (v in c(NA, -3, -2, -1, log(sc[2]), 0, 0.346)) {
  ns$obj_state_restore(f0$obj, saved)
  q <- p
  q[thp[1]] <- log(sc[1]) - 10
  if (!is.na(v)) q[thp[2]] <- v
  o <- ns$optimize_obj(f0$obj, f0$control, bnd, f0$par_units, start_par = q)
  cat(sprintf("sd_g start %6s -> obj %.6f theta %s code %d\n",
              format(round(v, 3)), o$objective,
              paste(sprintf("%.3f", o$par[thp]), collapse = " "),
              o$convergence))
}
# the lane's run end as a fit, and the sd up-probe there
ns$obj_state_restore(f0$obj, saved)
q <- p; q[thp[1]] <- log(sc[1]) - 10
o <- ns$optimize_obj(f0$obj, f0$control, bnd, f0$par_units, start_par = q)
f1 <- f0
f1$opt <- o
f1$estimates <- f0$obj$env$parList(o$par)
f1$cache <- new.env(parent = emptyenv())
gu <- ns$se_sd_gain_up(f1, 2L)
cat("se_sd_gain_up on sd_g at the run's end: gain", as.numeric(gu), "at",
    format(attr(gu, "at")), "\n")
q2 <- ns$sd_up_start(f1, f0$control, bnd)
cat("sd_up_start at the run's end:", if (is.null(q2)) "NULL" else
      paste(sprintf("%.3f", q2[thp]), collapse = " "), "\n")

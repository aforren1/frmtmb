# Review of lane smoothsd: smre seed 20 (s(x) + (1 | g), g cut from x)
# stays 0.092 short with the refit. Which start reaches the maximum?
# Lane build. Usage: Rscript <this> [seed]
source("dev/reviews/smoothsd-review-common.R")
a <- commandArgs(TRUE)
seed <- if (length(a)) as.integer(a[1]) else 20L
set.seed(seed)
n <- 200
x <- runif(n); g <- factor(cut(x, 10))
d <- data.frame(x, g, y = 0.5 * x + rnorm(10, 0, 0.2)[g] + rnorm(n, 0, 0.6))
fo <- bf(y ~ s(x) + (1 | g))
show <- function(lbl, f) {
  cat(sprintf("%-34s ll %.6f code %s theta %s ssr %s esc %s warn %s\n", lbl,
              llv(f), f$opt$convergence,
              paste(sprintf("%.3f", f$estimates$theta), collapse = " "),
              if (is.null(f$opt$smooth_sd_refit)) "-" else
                format(f$opt$smooth_sd_refit$gain),
              if (is.null(f$opt$sd_escape)) "-" else format(f$opt$sd_escape),
              wsum(f)))
}
f0 <- tt(frm(fo, data = d))
show("default", f0)
cat("default -objective:", -f0$opt$objective, "
")
print(frmtmb:::smooth_sd_theta(f0))
sc <- frmtmb:::se_sd_scale(f0, 1L)
cat("se_sd_scale s(x):", sc, " line:", log(0.01 * sc), " run start:",
    log(sc) - 10, "\n")
th <- f0$estimates$theta
# the lane's run: from the stop, the smooth's sd at its boundary
p <- f0$opt$par
thp <- which(frmtmb:::outer_par_map(f0)$comp == "theta")
q <- p; q[thp[1]] <- log(sc) - 10
o <- frmtmb:::optimize_obj(f0$obj, f0$control, list(lower = -Inf, upper = Inf),
                          f0$par_units, start_par = q)
cat(sprintf("%-34s obj ll %.6f par theta %s\n", "lane run (stop, sd1 low)",
            -o$objective, paste(sprintf("%.3f", o$par[thp]), collapse = " ")))
# from the tape's start with the smooth's sd low (the brief's rule)
show("start, theta1 = -10 (brief)", tt(frm(fo, data = d,
                                         start = list(theta = c(-10, 0)))))
show("start, theta1=-10 theta2=-1", tt(frm(fo, data = d,
                                         start = list(theta = c(-10, -1)))))
for (v in c(-3, -2, -1, 0)) {
  show(sprintf("start theta = (0, %g)", v),
       tt(frm(fo, data = d, start = list(theta = c(0, v)))))
}
set.seed(1020)
for (i in 1:6) {
  st <- stats::runif(2, -4, 2)
  show(sprintf("random start %.2f %.2f", st[1], st[2]),
       tt(frm(fo, data = d, start = list(theta = st))))
}
# from the stop, both moved: smooth low, group sd up
for (v in c(-3, -2, -1)) {
  q <- p; q[thp[1]] <- log(sc) - 10; q[thp[2]] <- v
  o <- frmtmb:::optimize_obj(f0$obj, f0$control,
                            list(lower = -Inf, upper = Inf),
                            f0$par_units, start_par = q)
  cat(sprintf("%-34s obj ll %.6f par theta %s\n",
              sprintf("stop, sd1 low, sd2 = %g", v), -o$objective,
              paste(sprintf("%.3f", o$par[thp]), collapse = " ")))
}

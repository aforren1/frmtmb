# Short review 2 of lane smoothsd: what smooth_sd_start() does when the
# objective at the run-down start is not finite. No design of this
# review gave one (smoothsd-short2-dirs-*.log, 352 sds), so it is forced
# here: smooth_sd_start() is handed an objective whose fn() returns NaN,
# on the stops of f11 seeds 5, 8, 14 (5923) and 46. Then runs on the
# real objective from the start it picks, and from nearer down starts
# (log(scale) - 2, - 5) that an inner solve might survive.
# Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-short2-common.R")
fo <- bf(y ~ s(x1), sigma ~ s(x2))
for (seed in c(5, 8, 14, 46)) {
  d <- f11_data(seed)
  g <- capture_stop(function() frm(fo, data = d))
  tol <- g$control$grad_tol
  lower <- rep_len(-Inf, length(g$p))
  upper <- rep_len(Inf, length(g$p))
  nan_obj <- list(fn = function(x) NaN)
  i <- 2L
  j <- g$thpos[g$ks[i]]
  sc <- g$sc[i]
  q <- ns$smooth_sd_start(nan_obj, g$p, j, sc, g$f0, lower, upper, tol)
  dir <- if (q[j] < g$p[j]) "down" else "up"
  r <- run_from(g, q)
  out <- sprintf("NaN at the start -> %s from %.2f: gain %.6f", dir, q[j],
                 r$gain)
  for (off in c(-2, -5)) {
    q2 <- g$p
    q2[j] <- log(sc) + off
    r2 <- run_from(g, q2)
    out <- c(out, sprintf("down from %.2f: gain %.6f", q2[j], r2$gain))
  }
  cat(sprintf("f11 seed %d sigma s(x2) stop log sd %.3f | %s\n", seed,
              g$p[j], paste(out, collapse = " | ")))
}

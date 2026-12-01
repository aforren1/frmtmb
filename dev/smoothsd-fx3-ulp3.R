# Lane smoothsd, fix round 3: the new test's assertion under rounding.
# F11 seeds 5, 8, 14, y * (1 + 2e-15 k), k = 0..20: the stop with the
# refit off, smooth_sd_start() handed an objective that is NaN at the
# far run-down start only, and a run of the fit's optimizer from the
# start it picks. The test asserts the start is below the stop and the
# run gains more than grad_tol.
# Usage: Rscript dev/smoothsd-fx3-ulp3.R [ks]
source("dev/smoothsd-common.R")
ns <- asNamespace("frmtmb")
a <- commandArgs(TRUE)
ks <- if (length(a)) eval(parse(text = a[1])) else 0:20
utils::assignInNamespace("smooth_sd_refit", function(...) NULL, "frmtmb")
fo <- bf(y ~ s(x1), sigma ~ s(x2))
for (seed in c(5, 8, 14)) {
  d0 <- f11_data(seed)
  nfail <- 0
  for (k in ks) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    f <- frm(fo, data = d)
    p <- f$opt$par
    kk <- ns$smooth_sd_theta(f)[[2L]]
    j <- which(ns$outer_par_map(f)$comp == "theta")[kk]
    sc <- ns$se_sd_scale(f, kk)
    far <- log(sc) - ns$se_sd_far
    nan_far <- list(fn = function(x) {
      if (x[j] <= far * (1 - 1e-12)) NaN else f$obj$fn(x)
    })
    tol <- f$control$grad_tol
    q <- ns$smooth_sd_start(nan_far, p, j, sc, f$opt$objective,
                            rep_len(-Inf, length(p)),
                            rep_len(Inf, length(p)), tol)
    o <- ns$optimize_obj(f$obj, f$control, f$cache$bounds, f$par_units,
                         start_par = q)
    gain <- f$opt$objective - o$objective
    ok <- q[j] < p[j] && gain > tol
    nfail <- nfail + !ok
    cat(sprintf("seed %d k %2d start %.3f stop %.3f gain %.6f ok %s\n",
                seed, k, q[j], p[j], gain, ok))
  }
  cat(sprintf("CASE seed %d: %d draws, assertion fails %d\n", seed,
              length(ks), nfail))
}

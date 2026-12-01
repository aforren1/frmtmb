# Review of lane smoothsd: priors on the sd of the smooth in sigma's
# predictor (dpar = "sigma"), f11 seeds 5, 8, 14, on the lane build and
# the base (SMOOTHSD_ARM=before). The refit may only move where the log
# posterior gains; a prior whose density is 0 at 0 keeps the sd off it.
# Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
fo <- bf(y ~ s(x1), sigma ~ s(x2))
pri <- list(
  gamma21 = set_prior("gamma(2, 1)", class = "sds", dpar = "sigma"),
  halfn = set_prior("normal(0, 1)", class = "sds", dpar = "sigma"),
  expo = set_prior("exponential(1)", class = "sds", dpar = "sigma"))
for (seed in c(5, 8, 14)) {
  d <- f11_data(seed)
  for (nm in names(pri)) {
    f <- tt(frm(fo, data = d, prior = pri[[nm]]))
    if (iserr(f)) { cat(nm, seed, "ERROR", f$msg, "\n"); next }
    ss <- f$opt$smooth_sd_refit
    # reference: the best log posterior over a few theta starts
    refp <- -f$opt$objective
    for (st in list(c(0, -10), c(0, 1), c(-10, -10), c(1, 1), c(0, -3))) {
      g <- tt(frm(fo, data = d, prior = pri[[nm]],
                  start = list(theta = st)))
      if (!iserr(g)) refp <- max(refp, -g$opt$objective)
    }
    cat(sprintf("%-8s seed %2d ref logpost %.6f gap %.6f\n", nm, seed, refp,
                -f$opt$objective - refp))
    # the log posterior the fit maximizes: minus the objective
    cat(sprintf(paste0("%-8s seed %2d ll %.6f logpost %.6f code %s warn %s ",
                       "refit %s theta %s\n"),
                nm, seed, llv(f), -f$opt$objective, f$opt$convergence,
                wsum(f), if (is.null(ss)) "-" else format(ss$gain, digits = 4),
                paste(sprintf("%.2f", f$estimates$theta), collapse = " ")))
  }
}

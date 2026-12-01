# Review of lane smoothsd: other routes and options on f11 seeds 5, 8 and
# 14 (each 0.14 to 0.59 short on the base). Lane build, or base with
# SMOOTHSD_ARM=before. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
fo <- bf(y ~ s(x1), sigma ~ s(x2))
row <- function(lbl, seed, f) {
  ss <- if (!iserr(f)) f$opt$smooth_sd_refit
  cat(sprintf("%-26s seed %2d ll %s code %s warn %s refit %s theta %s%s\n",
              lbl, seed, format(llv(f), nsmall = 6), f$opt$convergence %||% "-",
              wsum(f), if (is.null(ss)) "-" else format(ss$gain, digits = 4),
              if (iserr(f)) "-" else
                paste(sprintf("%.2f", f$estimates$theta), collapse = " "),
              if (iserr(f)) paste0(" ERROR ", f$msg) else ""))
}
`%||%` <- function(x, y) if (is.null(x)) y else x
for (seed in c(5, 8, 14)) {
  d <- f11_data(seed)
  f <- tt(frm(fo, data = d))
  row("default", seed, f)
  # a prior on the smooth sds whose density is 0 at 0
  row("prior gamma(2,1) sds", seed,
      tt(frm(fo, data = d, prior = set_prior("gamma(2, 1)", class = "sds"))))
  row("prior student_t sds", seed,
      tt(frm(fo, data = d,
             prior = set_prior("student_t(3, 0, 2.5)", class = "sds"))))
  # another optimizer: the refit is gated off
  row("optimizer optim", seed,
      tt(frm(fo, data = d, control = frmtmb_control(optimizer = "optim"))))
  # an optCtrl that asks for an earlier stop (gated off) and a later one
  row("optCtrl iter.max 999", seed,
      tt(frm(fo, data = d,
             control = frmtmb_control(optCtrl = list(iter.max = 999,
                                                     eval.max = 1000)))))
  row("optCtrl rel.tol 1e-12", seed,
      tt(frm(fo, data = d,
             control = frmtmb_control(optCtrl = list(iter.max = 1000,
                                                     eval.max = 1000,
                                                     rel.tol = 1e-12)))))
  row("autoscale TRUE", seed,
      tt(frm(fo, data = d, control = frmtmb_control(autoscale = TRUE))))
  row("restarts 0", seed,
      tt(frm(fo, data = d, control = frmtmb_control(restarts = 0))))
  if (!iserr(f)) {
    row("refit() same data", seed, tt(refit(f, newresp = d$y)))
    row("update() same data", seed, tt(update(f)))
  }
  # a caller start at the short stop of the base
  row("start theta (0, 0)", seed,
      tt(frm(fo, data = d, start = list(theta = c(0, 0)))))
}

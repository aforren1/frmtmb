# Review of lane smoothsd: f11 seed 46, 0.1096 short on both builds with
# both smooth sds at the boundary. Where is the maximum, and what does
# the sd up-probe (se_sd_gain_up()) say at the stop?
# Usage: SMOOTHSD_ARM=after Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
fo <- bf(y ~ s(x1), sigma ~ s(x2))
d <- f11_data(46)
f0 <- frm(fo, data = d)
f1 <- frm(fo, data = d, start = list(theta = c(-10, 0)))
for (f in list(f0, f1)) {
  cat(sprintf("ll %.6f theta %s refit %s escape %s\n", llv(f),
              paste(sprintf("%.3f", f$estimates$theta), collapse = " "),
              format(f$opt$smooth_sd_refit$gain %||% NA),
              format(f$opt$sd_escape %||% NA)))
}
for (k in 1:2) {
  sc <- ns$se_sd_scale(f0, k)
  g <- ns$se_sd_gain_up(f0, k)
  cat(sprintf("theta %d scale %.3f line %.3f up-probe gain %.4g at %s\n", k,
              sc, log(0.01 * sc), as.numeric(g), format(attr(g, "at"))))
}

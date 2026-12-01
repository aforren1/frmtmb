# Lane smoothsd, fix round 1: what se_sd_on_y_scale() reads on f11.
source("dev/smoothsd-common.R")
ns <- asNamespace("frmtmb")
f <- frm(bf(y ~ s(x1), sigma ~ s(x2)), data = f11_data(5))
for (bk in f$frame$re_blocks) {
  lp <- f$frame$linpreds[[bk$components[[1]]$lp_key]]
  cat("block", bk$term_label, "dpar", lp$dpar, "resp", lp$resp,
      "link"); str(lp$link)
}
for (r in f$spec$responses) {
  cat("resp_name", r$resp_name, "primary"); str(r$primary_dpars)
  str(r$family$primary_dpars)
}
cat("scales", ns$se_sd_scale(f, 1), ns$se_sd_scale(f, 2), "\n")

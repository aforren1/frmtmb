# Lane parity3: after the machine shutdown of 2026-11-24, a fit on every
# package of the lane library (a hollow directory still answers
# packageVersion(), dev/lane-rules.md), and the T1 route in place.
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
for (p in c("frmtmb", "frmtmb.sample", "frmtmb.spatial", "frmtmb.eam",
            "frmtmb.latent", "frmtmb.learn", "frmtmb.ode", "frmtmb.coupling",
            "frmtmb.survival")) {
  suppressPackageStartupMessages(loadNamespace(p))
  cat(p, format(packageVersion(p)), dirname(find.package(p)), "\n")
}
suppressPackageStartupMessages(library(frmtmb))
set.seed(1)
d <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
d$y <- rnorm(100, 1 + 0.5 * d$x + rnorm(10, 0, 0.8)[d$g], 1)
fit <- frm(y ~ x + (1 | g), data = d)
cat("logLik", format(as.numeric(logLik(fit)), digits = 12), "\n")
cat("ranef Est.Error[1]", format(ranef(fit)$g[1, "Est.Error", 1], digits = 12),
    "\n")
cat("T1 branch present:", any(grepl("joint_root", deparse(frmtmb:::re_cov_ctx))),
    "\n")

# Reviewer: bernoulli fits with random intercept under links whose
# log-odds form the lane changed, base vs lane (fit time).
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-probit2.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
set.seed(2)
n <- 20000
d <- data.frame(x = rnorm(n), grp = factor(sample(1:200, n, TRUE)))
d$yb <- rbinom(n, 1, pnorm(0.3 + 0.5 * d$x + rnorm(200, 0, 0.5)[d$grp]))
for (lk in c("probit", "cloglog", "cauchit")) {
  tf <- numeric(2)
  ll <- NA
  for (r in 1:2) {
    tf[r] <- system.time(fit <- suppressWarnings(
      frm(yb ~ x + (1 | grp), data = d, family = bernoulli(lk))))[["elapsed"]]
    ll <- as.numeric(logLik(fit))
  }
  cat(sprintf("FIT bernoulli %-8s (1|grp) n=2e4 min %.2f s (%s) logLik %.10f\n",
              lk, min(tf), paste(sprintf("%.2f", tf), collapse = ","), ll))
}
cat("DONE probit2", arm, "\n")

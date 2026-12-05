# Reviewer: cost of the probit log-odds on the tape, base vs lane, and a
# bernoulli("probit") / binomial("probit") fit, which read it too.
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-probit.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
L <- frmtmb:::frmtmb_links
set.seed(1)
x <- rnorm(1e5)
for (lk in c("probit", "cauchit", "cloglog", "logit")) {
  q <- L[[lk]]$logit_eta
  if (is.null(q)) {
    cat(sprintf("TAPE %-8s no logit_eta\n", lk))
    next
  }
  tp <- RTMB::MakeTape(function(p) sum(frmtmb:::log_inv_logit(q(p * x))), 1)
  t <- system.time(for (i in 1:50) {
    tp(1)
    tp$jacobian(1)
  })[["elapsed"]]
  cat(sprintf("TAPE %-8s n=1e5 50 x (fn + jac) %.3f s\n", lk, t))
}
n <- 20000
d <- data.frame(x = rnorm(n), grp = factor(sample(1:200, n, TRUE)))
d$yb <- rbinom(n, 1, pnorm(0.3 + 0.5 * d$x + rnorm(200, 0, 0.5)[d$grp]))
for (lk in c("probit", "cauchit")) {
  tf <- vapply(1:2, function(r) system.time(fit <- suppressWarnings(
    frm(yb ~ x + (1 | grp), data = d, family = bernoulli(lk))))[["elapsed"]], 0)
  cat(sprintf("FIT bernoulli %-8s (1|grp) n=2e4 min %.2f s (%s) logLik %.10f\n",
              lk, min(tf), paste(sprintf("%.2f", tf), collapse = ","),
              as.numeric(logLik(fit))))
}
cat("DONE probit", arm, "\n")

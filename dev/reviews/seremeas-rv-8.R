# Review of lane seremeas: diagnose() on the bernoulli ar(cov = TRUE) fit
# of test-osa-cdf.R, where the check measured ar[1]'s row again and then
# lost sderr and ar[1] "flat". What pdHess says against the reference
# Hessian (least eigenvalue -1.6e-9, rv-1).
#   Rscript dev/reviews/seremeas-rv-8.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")), "arm", arm, "\n")
set.seed(1)
d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, each = 10)))
d$t <- rep(1:10, 20)
d$bin <- stats::rbinom(200, 1, stats::plogis(0.2 + 0.4 * d$x +
                                               stats::rnorm(20, 0, 0.6)[d$g]))
fit <- suppressWarnings(suppressMessages(
  frm(bin ~ x + ar(t, g, cov = TRUE), family = bernoulli(), data = d)))
out <- utils::capture.output(dg <- suppressWarnings(diagnose(fit)))
cat(grep("positive definite|measured again|NaN|flat", out, value = TRUE), sep = "\n")
cat("pdHess", dg$pdHess, "remeasured", dg$remeasured, "\n")
s <- frmtmb:::sdr_of(fit)
cat("lost [", paste(names(s$se_lost), s$se_lost), "]\n")
cat("DONE\n")

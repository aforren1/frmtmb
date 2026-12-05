# Lane ppout, fix round 1, finding 10: the mi() row of
# test-draws-methods.R ("a missing mi() response is no observation on
# draws"), its new assertion run behaviorally on both builds: the
# default bayes_R2() of a gaussian mi() fit has no NA (brms 2.24.0's
# model form reads no response). The fixture is the test's, seed 21.
# Usage: Rscript dev/ppout-mi-r2.R <arm>   (after | before)
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a)) a[1] else "after"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.sample)
})
cat("arm", arm, "| frmtmb.sample", dirname(find.package("frmtmb.sample")),
    "| brms", as.character(packageVersion("brms")), "\n")
set.seed(21)
n <- 60
d <- data.frame(x = stats::rnorm(n))
d$y <- 1 + d$x + stats::rnorm(n)
d$ymi <- ifelse(stats::runif(n) < 0.2, NA, d$y)
fit <- frm(ymi | mi() ~ x, data = d)
ds <- suppressWarnings(suppressMessages(
  frm_sample(fit, chains = 1, iter = 300, refresh = 0, seed = 2)))
r2 <- bayes_R2(ds, summary = FALSE)
cat(sprintf("MI default bayes_R2: %d draws, NA in %d; expect_false(anyNA()) %s\n",
            length(r2), sum(is.na(r2)),
            if (anyNA(r2)) "FAILS" else "passes"))

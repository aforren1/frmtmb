# Review fix M2: why the short draw of ordbeta_no0 (k 18) has no fitted()
# standard errors on rellib-r31 and on the lane build alike.
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (identical(a[1], "after")) "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
f <- suppressWarnings(runoff_fixtures$ordbeta_no0(18))
cat("level", f$cert$level, "\n")
s <- frmtmb:::sdr_of(f)
print(dim(s$cov_fixed_prop)); print(signif(diag(s$cov_fixed_prop), 4))
print(signif(diag(s$cov.fixed), 4))
ft <- withCallingHandlers(fitted(f), warning = function(w) {
  cat("WARNING", class(w)[1], ":", conditionMessage(w), "\n"); invokeRestart("muffleWarning")
})
print(summary(ft[, "Est.Error"]))

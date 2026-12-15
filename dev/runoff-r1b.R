# Re-review R1: on the draws where the Hessian lost the run-off itself
# (ordbeta no0 k 15, xi ~ g k 5), are what predictions read and the
# fitted() SEs those of the neighbouring draws?
lib1 <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(lib1)) lib1 <- "C:/Users/adf44/source/r/wt-runoff-lib"
.libPaths(c(lib1,
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
for (a in list(list("ordbeta_no0", 14:16), list("ordbeta_no0_xig", 4:6))) {
  for (k in a[[2]]) {
    f <- suppressWarnings(suppressMessages(runoff_fixtures[[a[[1]]]](k)))
    s <- ns$sdr_of(f)
    ft <- suppressWarnings(fitted(f))[, "Est.Error"]
    cat(sprintf("%s k=%2d | diag prop %s | fitted SE min %.6g median %.6g max %.6g NaN %d\n",
                a[[1]], k, paste(signif(diag(s$cov_fixed_prop), 4), collapse = " "),
                min(ft, na.rm = TRUE), median(ft, na.rm = TRUE), max(ft, na.rm = TRUE),
                sum(!is.finite(ft))))
    if (k %in% c(15, 5)) { print(signif(s$cov_fixed_prop, 4)); print(signif(s$cov.fixed, 4)); print(s$se_null) }
  }
}

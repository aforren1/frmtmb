# Re-review R1: thres_probit draw 0 after the R1 change, what se_null,
# its marks and what predictions read hold, and which P(Y = 3) rows lose
# their SE. Usage: Rscript dev/runoff-r1c.R [lib]
lib1 <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(lib1)) lib1 <- "C:/Users/adf44/source/r/wt-runoff-lib"
.libPaths(c(lib1, "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
f <- suppressWarnings(runoff_fixtures$thres_probit(0))
s <- ns$sdr_of(f)
print(s$se_lost); print(s$se_null); print(s$se_null_flat)
print(signif(diag(s$cov_fixed_prop), 4))
ft <- suppressWarnings(fitted(f))
bad <- which(!is.finite(ft[, "Est.Error", 3]))
cat("P(Y=3) NaN rows:", bad, "\n")
print(signif(ft[bad, "Estimate", ], 4))
jc <- ns$get_joint_cov(f)
print(names(jc)); print(jc$null); print(jc$flat)

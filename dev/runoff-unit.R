# The jc_nonest_null() unit case of test-ordinal-disc-thres.R, on the lane build.
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", format(packageVersion("RTMB")), "frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
N <- matrix(c(0, 1), 2L, 1L); attr(N, "limit") <- TRUE; attr(N, "runoff") <- TRUE
G <- rbind(c(1, 1e-4), c(1, 1e-2))
print(as.vector(ns$jc_nonest_null(list(null = N), G, 1:2)))
attr(N, "runoff") <- FALSE
print(as.vector(ns$jc_nonest_null(list(null = N), G, 1:2)))

# Lane certlow: library header for every probe. The first command-line
# argument picks the arm: "before" (rellib-r31 alone) or "after" (the
# lane's library first). Prints the versions every log must carry.
certlow_arm <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) && a[[1]] %in% c("before", "after")) a[[1]] else "after"
}
certlow_libs <- function(arm = certlow_arm()) {
  base <- c("C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6")
  if (arm == "after") c("C:/Users/adf44/source/r/wt-certlow-lib", base) else base
}
.libPaths(certlow_libs())
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", certlow_arm(), "\n")
cat("lib:", dirname(find.package("frmtmb")), " R:", R.home(), "\n")
cat("frmtmb", format(packageVersion("frmtmb")),
    " RTMB", format(packageVersion("RTMB")),
    " brms", format(packageVersion("brms")),
    " BLAS", if (nzchar(extSoftVersion()[["BLAS"]])) basename(extSoftVersion()[["BLAS"]]) else "reference",
    " LAPACK", basename(La_library()), "\n")
ns <- asNamespace("frmtmb")

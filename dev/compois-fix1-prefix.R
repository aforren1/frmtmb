# Lane compois, fix round 1: the new tests against the code they fix.
# Loads the lane build, puts back the pre-fix compois_cdf_sum()
# (dev/compois-out/families-cdf.R.pre-fix1) or the pre-fix
# brms_dpar_class() (the base sample.R, which the lane had kept), and
# runs one test file.
#   Rscript dev/compois-fix1-prefix.R <package> <test file> <cdf|prior>
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
a <- commandArgs(TRUE)
suppressMessages({library(testthat); library(frmtmb)})
if (a[3] == "cdf") {
  e <- new.env()
  sys.source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-out/families-cdf.R.pre-fix1",
             envir = e)
  f <- e$compois_cdf_sum
  environment(f) <- asNamespace("frmtmb")
  utils::assignInNamespace("compois_cdf_sum", f, "frmtmb")
} else {
  suppressMessages(library(frmtmb.sample))
  f <- function(rspec, dp) {
    fam <- rspec$family
    if (dp %in% fam[["simplex"]][["sigma"]]) return("sigma")
    if (!is.null(fam[["mix"]])) return(sub("[0-9]+$", "", dp))
    if (identical(fam[["family"]], "compois") && identical(dp, "nu")) {
      return("shape")
    }
    dp
  }
  environment(f) <- asNamespace("frmtmb.sample")
  utils::assignInNamespace("brms_dpar_class", f, "frmtmb.sample")
}
Sys.setenv(NOT_CRAN = "true")
res <- as.data.frame(test_file(a[2], package = a[1],
                               env = testthat::test_env(a[1]),
                               reporter = "silent"))
print(res[res$failed > 0 | res$error, c("test", "nb", "failed", "error")],
      row.names = FALSE)
cat(sprintf("RESULT %s pass=%d fail=%d err=%d\n", basename(a[2]),
            sum(res$passed), sum(res$failed), sum(res$error)))

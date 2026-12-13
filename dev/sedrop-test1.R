# Lane sedrop: one test file in one R process.
#   Rscript dev/sedrop-test1.R before|after <package> <test file>
# "after": the lane library, then rellib-r29; "before": rellib-r29 alone.
local({
  a <- commandArgs(TRUE)
  arm <- a[1]
  p <- a[2]
  f <- a[3]
  libs <- c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6")
  if (identical(arm, "after")) {
    libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
  }
  .libPaths(libs)
  mk <- "C:/Users/adf44/Documents/.R/Makevars.win"
  if (!nzchar(Sys.getenv("R_MAKEVARS_USER")) && file.exists(mk)) {
    Sys.setenv(R_MAKEVARS_USER = mk)
  }
  Sys.setenv(NOT_CRAN = "true")
  suppressMessages(library(testthat))
  suppressMessages(library(p, character.only = TRUE))
  cat("lib: ", p, " ", as.character(utils::packageVersion(p)), " ",
      dirname(find.package(p)), "; frmtmb ",
      as.character(utils::packageVersion("frmtmb")), " ",
      dirname(find.package("frmtmb")), "\n", sep = "")
  cat("R:", R.home(), " BLAS:", extSoftVersion()[["BLAS"]],
      " LAPACK:", La_library(), "\n")
  t0 <- proc.time()[[3]]
  res <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                             reporter = "silent")
  df <- as.data.frame(res)
  cat(sprintf("RESULT %s pass=%d fail=%d error=%d skip=%d warn=%d %.1fs\n",
              basename(f), sum(df$passed), sum(df$failed),
              sum(df$error), sum(df$skipped), sum(df$warning),
              proc.time()[[3]] - t0))
  for (r in res) {
    for (x in r$results) {
      if (!inherits(x, "expectation_success")) {
        cat("  [", class(x)[1L], "] ", r$test, ": ",
            substr(conditionMessage(x), 1L, 400L), "\n", sep = "")
      }
    }
  }
})

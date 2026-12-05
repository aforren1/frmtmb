# Reviewer: run only row 12e of test-brms-likelihood.R (the edited
# cratio("cloglog") line on seed 20260930) on the lane build, brms 2.24.0.
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true", FRMTMB_BRMS_FIT_TESTS = "true",
           FRMTMB_STAN_CACHE = normalizePath("dev/stan-cache"),
           R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressPackageStartupMessages({
  library(testthat)
  library(frmtmb)
})
cat("lib: frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"),
    "| brms", format(packageVersion("brms")), find.package("brms"),
    "| testthat", format(packageVersion("testthat")), "\n")
f <- "tests/testthat/test-brms-likelihood.R"
t0 <- proc.time()[["elapsed"]]
for (desc in c("row 12e: disc on every ordinal family")) {
  r <- testthat::test_file(f, package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           desc = desc, reporter = "summary")
  df <- as.data.frame(r)
  print(df[, c("test", "nb", "failed", "skipped", "error", "warning",
               "real")])
}
cat("elapsed", proc.time()[["elapsed"]] - t0, "\n")
cat("DONE row12e\n")

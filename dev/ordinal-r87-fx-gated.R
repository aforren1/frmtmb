# Lane ordinal, fix round 1: the gated tests this lane touched, each run
# alone by its description (testthat::test_file(desc =)), lane build,
# brms 2.24.0, FRMTMB_BRMS_FIT_TESTS=true.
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
cat("lib: frmtmb", find.package("frmtmb"), "| brms",
    format(packageVersion("brms")), find.package("brms"), "\n")
runs <- list(
  "tests/testthat/test-brms-likelihood.R" = c(
    "row 12e: disc on every ordinal family",
    "row 12h: acat off the logit",
    "row 16g: hurdle cumulative, probit, with disc ~ 0 + x",
    "row 16h: logit hurdle cumulative with disc or cs()",
    "row 22c: the softit link is brms 2.24.0's model"),
  "tests/testthat/test-nl-brms.R" = c(
    "an nl body under the cauchit link is brms's model"),
  "tests/testthat/test-ordinal-mixture-brms.R" = c(
    "hurdle_cumulative() with thres(gr = ) and cs() is brms's"))
for (f in names(runs)) {
  for (desc in runs[[f]]) {
    t0 <- proc.time()[["elapsed"]]
    r <- testthat::test_file(f, package = "frmtmb",
                             env = testthat::test_env("frmtmb"),
                             desc = desc, reporter = "silent")
    d <- as.data.frame(r)
    for (t in r) for (e in t$results) {
      if (!inherits(e, "expectation_success")) {
        cat("  [", class(e)[1], "] ", substr(gsub("\n", " ",
            conditionMessage(e)), 1, 300), "\n", sep = "")
      }
    }
    cat(sprintf("GATED %s [%s] nb=%d failed=%d skipped=%d error=%s warning=%d time=%.0fs\n",
                basename(f), desc, sum(d$nb), sum(d$failed),
                sum(d$skipped), any(d$error), sum(d$warning),
                proc.time()[["elapsed"]] - t0))
  }
}
cat("GATED DONE\n")

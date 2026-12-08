# Run one test file of one package against the lane build or the base.
#   Rscript dev/parity4-runtest.R <lib|base> <package> <test file path>
# Prints a RESULT line with pass, fail, error, skip and warning counts,
# and each failure, error, skip and warning.
args <- commandArgs(TRUE)
lib <- if (args[1] != "base") args[1] else NULL
pkg <- args[2]
f <- args[3]
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
if (!nzchar(Sys.getenv("FRMTMB_STAN_CACHE"))) {
  Sys.setenv(FRMTMB_STAN_CACHE =
               "C:/Users/adf44/source/r/frmtmb-wt-parity4/dev/stan-cache")
}
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressMessages({
  library(testthat)
  library(pkg, character.only = TRUE)
})
cat("lib:", find.package(pkg), pkg, format(packageVersion(pkg)),
    "frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    "brms", format(packageVersion("brms")), "\n")
t0 <- proc.time()[["elapsed"]]
res <- testthat::test_file(f, package = pkg, env = testthat::test_env(pkg),
                           reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
cnt <- c(pass = 0, fail = 0, error = 0, skip = 0, warning = 0)
for (r in res) {
  for (e in r$results) {
    k <- if (inherits(e, "expectation_success")) "pass"
      else if (inherits(e, "expectation_error")) "error"
      else if (inherits(e, "expectation_failure")) "fail"
      else if (inherits(e, "expectation_skip")) "skip"
      else if (inherits(e, "expectation_warning")) "warning" else NA
    if (is.na(k)) next
    cnt[[k]] <- cnt[[k]] + 1
    if (k != "pass") {
      cat(toupper(k), "in", r$test, ":", conditionMessage(e), "\n")
    }
  }
}
cat(sprintf("RESULT %s %s pass=%d fail=%d error=%d skip=%d warning=%d (%.0f s)\n",
            pkg, basename(f), cnt[["pass"]], cnt[["fail"]], cnt[["error"]],
            cnt[["skip"]], cnt[["warning"]], proc.time()[["elapsed"]] - t0))

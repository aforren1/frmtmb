# One test file, one R process, on lane misc's libraries.
# Usage: Rscript misc-run-test.R <package> <test-file> [arm]
# arm "lane" (default): wt-misc-lib, uplib-r87, rellib-r25, user library.
# arm "base": the same without wt-misc-lib (frmtmb 0.86.0, brms 2.24.0).
# arm "base319": rellib-r25 and the user library (brms 2.23.0, mice
# 3.19.0).
local({
a <- commandArgs(trailingOnly = TRUE)
p <- a[1]
f <- a[2]
arm <- if (length(a) > 2) a[3] else "lane"
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-misc-lib",
            if (arm != "base319") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
mk <- "C:/Users/adf44/Documents/.R/Makevars.win"
if (!nzchar(Sys.getenv("R_MAKEVARS_USER")) && file.exists(mk)) {
  Sys.setenv(R_MAKEVARS_USER = mk)
}
if (!nzchar(Sys.getenv("FRMTMB_STAN_CACHE"))) {
  Sys.setenv(FRMTMB_STAN_CACHE =
               "C:/Users/adf44/source/r/frmtmb-wt-misc/dev/stan-cache")
}
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(p, character.only = TRUE))
v <- function(q) {
  if (requireNamespace(q, quietly = TRUE)) {
    paste(q, utils::packageVersion(q), dirname(find.package(q)))
  } else paste(q, "absent")
}
cat("lib: ", p, " ", as.character(utils::packageVersion(p)), " ",
    dirname(find.package(p)), "; ", v("frmtmb"), "; ", v("brms"), "; ",
    v("mice"), "\n", sep = "")
t0 <- proc.time()[["elapsed"]]
res <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                           reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
el <- proc.time()[["elapsed"]] - t0
for (i in seq_len(nrow(df))) {
  if (df$failed[i] > 0 || isTRUE(df$error[i])) {
    cat("FAILED TEST:", df$test[i], "\n")
  }
}
# print every failing expectation with its message
for (r in res) {
  for (e in r$results) {
    if (inherits(e, c("expectation_failure", "expectation_error"))) {
      cat("--", class(e)[1], ":", r$test, "\n", conditionMessage(e), "\n")
    }
    if (inherits(e, "expectation_warning")) {
      cat("-- WARNING:", r$test, ":", conditionMessage(e), "\n")
    }
    if (inherits(e, "expectation_skip")) {
      cat("-- SKIP:", r$test, ":", conditionMessage(e), "\n")
    }
  }
}
cat(sprintf("RESULT %s pass=%d fail=%d error=%d skip=%d warn=%d %.1fs\n",
            basename(f), sum(df$passed), sum(df$failed), sum(df$error),
            sum(df$skipped), sum(df$warning), el))
})

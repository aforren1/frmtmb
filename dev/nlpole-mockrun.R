# Lane nlpole: the test file on the lane's build with one rule taken out,
# to see that the test of that rule fails without it. MOCK = rises (the
# end that does not rise toward a wall is kept, as in the lane's first
# build), jumps (nl_pole_jumps() returns NULL).
#   MOCK=rises|jumps Rscript dev/nlpole-mockrun.R
mock <- Sys.getenv("MOCK", "rises")
.libPaths(c("C:/Users/adf44/source/r/wt-nlpole-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "mock:", mock, "\n")
f <- get("nl_wall_rises", ns)
if (mock == "rises") {
  b <- paste(deparse(body(f)), collapse = "\n")
  b2 <- gsub("if [(]!up[)]\\s*return[(]TRUE[)]", "NULL", b)
  stopifnot(!identical(b, b2))
  body(f) <- parse(text = b2)[[1]]
  assignInNamespace("nl_wall_rises", f, ns)
} else {
  assignInNamespace("nl_pole_jumps", function(wr, yr) NULL, ns)
}
res <- testthat::test_file("tests/testthat/test-fit-restart.R",
                           package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent")
for (t in res) for (e in t$results) {
  if (inherits(e, c("expectation_failure", "expectation_error",
                    "expectation_warning"))) {
    cat("FAILED [", class(e)[1], "]", t$test, ":",
        substr(gsub("\\s+", " ", conditionMessage(e)), 1, 300), "\n")
  }
}
r <- as.data.frame(res)
cat(sprintf("RESULT mock %s pass=%d fail=%d err=%d skip=%d warn=%d\n", mock,
            sum(r$passed), sum(r$failed), sum(r$error), sum(r$skipped),
            sum(r$warning)))

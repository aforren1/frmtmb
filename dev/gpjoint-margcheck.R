# Lane gpjoint, review M1: test-gp-start.R on the lane build with the
# install8 marginal route put back (beside an approximate gp() the
# marginal's start alone, no working start after it), to see the new test
# fail with it.
#   Rscript dev/gpjoint-margcheck.R
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
suppressPackageStartupMessages(library(testthat))
ns <- asNamespace("frmtmb")
src <- deparse(ns$gp_start_scan)
i <- grep("marg <- list(par = p, alt = alt)", src, fixed = TRUE)
stopifnot(length(i) == 1L)
src[i] <- sub("marg <- list(par = p, alt = alt)", "return(finish(obj, alt))",
              src[i], fixed = TRUE)
f <- eval(parse(text = src))
environment(f) <- ns
unlockBinding("gp_start_scan", ns)
assign("gp_start_scan", f, envir = ns)
lockBinding("gp_start_scan", ns)
cat("lib: frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| install8 marginal route injected\n")
r <- testthat::test_file("tests/testthat/test-gp-start.R", package = "frmtmb",
                         env = testthat::test_env("frmtmb"),
                         reporter = "silent", stop_on_failure = FALSE)
for (t in r) for (e in t$results) {
  if (inherits(e, c("expectation_failure", "expectation_error"))) {
    cat("DETAIL", class(e)[1], "[", t$test, "]",
        gsub("\n", " | ", conditionMessage(e)), "\n")
  }
}
res <- as.data.frame(r)
cat(sprintf("RESULT test-gp-start.R pass=%d fail=%d err=%d skip=%d warn=%d\n",
            sum(res$passed), sum(res$failed), sum(res$error),
            sum(res$skipped), sum(res$warning)))

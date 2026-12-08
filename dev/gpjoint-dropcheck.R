# Lane gpjoint, review H1: test-gp-start.R on the lane build with the
# profile stop of install8 put back (a direction ends at its first step
# more than 20 below the fit), to see the new test fail with it.
#   Rscript dev/gpjoint-dropcheck.R
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
suppressPackageStartupMessages(library(testthat))
ns <- asNamespace("frmtmb")
src <- deparse(ns$gp_profile_relin)
i <- grep("p[-at] <- o$par", src, fixed = TRUE)
stopifnot(length(i) == 1L)
src[i] <- paste(src[i], "; if (o$objective - f0 > 20) break")
f <- eval(parse(text = src))
environment(f) <- ns
unlockBinding("gp_profile_relin", ns)
assign("gp_profile_relin", f, envir = ns)
lockBinding("gp_profile_relin", ns)
cat("lib: frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| stop at 20 injected\n")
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

# Lane gpdraw fix round: tests/testthat/test-gp-draw-inner.R on the lane
# build with the joint draw switched off (gp_joint_plan() returning NULL),
# which leaves the draw of the first review: the field given the group
# effects at their first-order draw. Shows the new block fails there.
.libPaths(c("C:/Users/adf44/source/r/wt-gpdraw-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
unlockBinding("gp_joint_plan", ns)
assign("gp_joint_plan", function(fit) NULL, envir = ns)
lockBinding("gp_joint_plan", ns)
res <- test_file("C:/Users/adf44/source/r/frmtmb-wt-gpdraw/tests/testthat/test-gp-draw-inner.R",
                 package = "frmtmb", env = testthat::test_env("frmtmb"),
                 reporter = "silent")
for (t in res) {
  for (x in t$results) {
    if (inherits(x, "expectation_failure") ||
          inherits(x, "expectation_error")) {
      cat("DETAIL FAIL [", t$test, "] ",
          gsub("\n", " | ", conditionMessage(x)), "\n", sep = "")
    }
  }
}
r <- as.data.frame(res)
cat("RESULT prefix test-gp-draw-inner.R pass=", sum(r$passed), " fail=",
    sum(r$failed), " err=", sum(r$error), " skip=", sum(r$skipped),
    " warn=", sum(r$warning), "\n", sep = "")

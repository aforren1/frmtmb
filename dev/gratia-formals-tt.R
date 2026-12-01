# Lane gratia: does testthat's expect_lt()/expect_gt() take `info`?
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
cat("testthat", format(packageVersion("testthat")), "\n")
cat("expect_lt:", names(formals(testthat::expect_lt)), "\n")
cat("expect_gt:", names(formals(testthat::expect_gt)), "\n")
cat("expect_length:", names(formals(testthat::expect_length)), "\n")
r <- tryCatch(testthat::expect_lt(2, 1, label = "needs gratia >= 0.12.1"),
              expectation_failure = function(e) conditionMessage(e))
cat("label message:", r, "\n")

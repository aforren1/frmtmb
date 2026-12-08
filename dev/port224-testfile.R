# One test file in one R process, lane port224's way.
#
#   Rscript dev/port224-testfile.R <package> <test file> <arm>
#
# arm "after": the lane's library ahead of the base build; "before": the
# base build alone (rellib-r27). NOT_CRAN=true; FRMTMB_BRMS_FIT_TESTS is
# taken from the environment. Prints the lib: line and one RESULT line,
# and every failing expectation.
a <- commandArgs(trailingOnly = TRUE)
p <- a[1]
f <- a[2]
arm <- a[3]
lib <- "C:/Users/adf44/source/r/wt-port224-lib"
base <- "C:/Users/adf44/source/r/rellib-r27"
user <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(if (identical(arm, "before")) c(base, user) else c(lib, base, user))
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(p, character.only = TRUE))
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(utils::packageVersion("frmtmb")), p,
    dirname(system.file(package = p)), format(utils::packageVersion(p)),
    "\n")
cat("brms:", tryCatch(format(utils::packageVersion("brms")),
                      error = function(e) "absent"),
    "FRMTMB_BRMS_FIT_TESTS =", Sys.getenv("FRMTMB_BRMS_FIT_TESTS"), "\n")
r <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                         reporter = "check", stop_on_failure = FALSE)
d <- as.data.frame(r)
cat("RESULT ", p, " ", basename(f), " pass=", sum(d$passed), " fail=",
    sum(d$failed), " err=", sum(d$error), " skip=", sum(d$skipped),
    " warn=", sum(d$warning), " blocks=", nrow(d), "\n", sep = "")

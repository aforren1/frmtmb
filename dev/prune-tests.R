# One test file with some fit paths off.
#   Rscript dev/prune-tests.R <lib> <file> <none|all|path,path> <mask|starts> <out-dir>
# "starts" makes frm_no_starts() plain frm(), so a file that turns the
# start check off reads what a user on the defaults gets. A failure under
# "mask" that passes under "starts" is a loss only with starts = 0.
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({library(testthat); library(frmtmb)})
source("dev/prune-lib.R")
pr_install(pr_arg(a[3]))
pr_watch()
td <- normalizePath(dirname(a[2]), "/")
pkg <- basename(dirname(dirname(td)))
if (!startsWith(pkg, "frmtmb")) pkg <- "frmtmb"
env <- test_env(package = pkg)
if (a[4] == "starts") {
  # the file's own `frm <- frm_no_starts` must read this one, not the helper's
  source_test_helpers(td, env = env)
  env$frm_no_starts <- frmtmb::frm
}
t0 <- proc.time()[[3]]
r <- as.data.frame(test_file(file.path(td, basename(a[2])), package = pkg,
  env = env, load_helpers = a[4] != "starts", load_package = "installed",
  reporter = "check", stop_on_failure = FALSE))
one <- basename(a[2])
bad <- r[r$failed > 0 | r$error, ]
dir.create(file.path(a[5], "res"), showWarnings = FALSE, recursive = TRUE)
write.table(data.frame(pkg = pkg, file = one, tests = nrow(r),
  failed = sum(r$failed), errors = sum(r$error), skipped = sum(r$skipped),
  warnings = sum(r$warning), sec = round(proc.time()[[3]] - t0, 1),
  bad = paste(bad$test, collapse = " || ")),
  file.path(a[5], "res", paste0(pkg, "-", one, ".tsv")), sep = "\t",
  quote = FALSE, row.names = FALSE)
ac <- pr_acted()
if (length(ac)) cat("ACTED", one, paste(names(ac), ac, sep = "="), "\n")
cat("RESULT", one, "tests", nrow(r), "fail", sum(r$failed), "err",
    sum(r$error), "\n")

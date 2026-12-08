# Lane routeb: the new tests of test-slope-center.R against two reverts,
# made in the session: (clamp) autoscale_route_b() without the clamp in
# the user's coordinates (its se_cor_clamp_theta() reads -Inf), and
# (compare) autoscale_starts() reading each start on its own tape (its
# autoscale_centered_value() returns the start's own objective).
# Usage: Rscript dev/routeb-revert.R <clamp|compare>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(testthat)})
ns <- asNamespace("frmtmb")
cat("revert", a[1], "frmtmb", as.character(packageVersion("frmtmb")), "lib:",
    dirname(find.package("frmtmb")), "\n")
if (a[1] == "clamp") {
  f <- get("autoscale_route_b", ns)
  e <- new.env(parent = ns)
  e$se_cor_clamp_theta <- function() -Inf
  environment(f) <- e
  assignInNamespace("autoscale_route_b", f, "frmtmb")
} else {
  f <- get("autoscale_starts", ns)
  e <- new.env(parent = ns)
  e$autoscale_centered_value <- function(fit) fit$opt$objective
  environment(f) <- e
  assignInNamespace("autoscale_starts", f, "frmtmb")
}
Sys.setenv(NOT_CRAN = "true")
r <- as.data.frame(test_file("tests/testthat/test-slope-center.R",
                             package = "frmtmb", env = test_env("frmtmb"),
                             reporter = "silent"))
for (i in seq_len(nrow(r))) {
  cat(sprintf("%-75s fail=%d err=%s\n", substr(r$test[i], 1, 75), r$failed[i],
              r$error[i]))
}
cat("END\n")

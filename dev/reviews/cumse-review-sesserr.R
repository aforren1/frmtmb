# Review of lane cumse: does a test file reach a function the lane changed?
# Runs one test file on the lane's build with a counter on each changed
# function, then prints the counts and the session's peak memory.
#   Rscript cumse-review-sesserr.R <test file name>
f <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c("C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "file", f, "\n")
ns <- asNamespace("frmtmb")
fns <- c("joint_cov_whole", "joint_cov_inverse", "joint_cov_held",
         "joint_cov_inverse_of", "par_se_beta_joint", "jc_at",
         "jcs_root_rows", "jcs_fd_root", "fit_draw_space", "hyp_par_cov",
         "vcov_estimated", "se_lost_message", "get_joint_cov")
cnt <- new.env()
for (fn in fns) {
  assign(fn, 0L, envir = cnt)
  local({
    nm <- fn
    suppressMessages(trace(nm, where = ns, print = FALSE,
                           tracer = bquote(assign(.(nm),
                             get(.(nm), envir = .(cnt)) + 1L,
                             envir = .(cnt)))))
  })
}
gc(reset = TRUE)
path <- file.path("C:/Users/adf44/source/r/frmtmb-wt-cumse/tests/testthat", f)
res <- testthat::test_file(path, package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent")
df <- as.data.frame(res)
cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d\n", f,
            sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped)))
for (fn in fns) cat(sprintf("  calls %-22s %d\n", fn, get(fn, envir = cnt)))
g <- gc()
cat("max used Mb (Ncells, Vcells):", g[, ncol(g)], "\n")

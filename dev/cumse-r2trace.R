# Lane cumse, fix round 2: one test file in one process, as
# dev/release/run-tests.R runs it, with two counters on the
# standard-error check: the time spent in cov_from_hessian() (the check's
# entry; on the lane it includes se_axis_remeasure()), and, on the lane,
# every call of se_axis_remeasure() that changed a Hessian, with the rows
# it changed and their diagonals before and after.
#   Rscript dev/cumse-r2trace.R <base|lane> <test file>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
f <- a[2]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cnt <- new.env()
cnt$t <- 0
cnt$n <- 0L
cnt$stack <- numeric(0)
cnt$axis <- 0L
suppressMessages(trace("cov_from_hessian", where = ns, print = FALSE,
  tracer = quote(assign("stack", c(get("stack", envir = .cnt),
                                   proc.time()[["elapsed"]]),
                        envir = .cnt)),
  exit = quote({
    st <- get("stack", envir = .cnt)
    assign("t", get("t", envir = .cnt) +
             proc.time()[["elapsed"]] - st[length(st)], envir = .cnt)
    assign("stack", st[-length(st)], envir = .cnt)
    assign("n", get("n", envir = .cnt) + 1L, envir = .cnt)
  })))
if (exists("se_axis_remeasure", envir = ns)) {
  suppressMessages(trace("se_axis_remeasure", where = ns, print = FALSE,
    tracer = quote(assign("d0", diag(H), envir = .cnt)),
    exit = quote({
      rv <- returnValue()
      if (!is.null(rv)) {
        rows <- attr(rv$H, "remeasured")
        assign("axis", get("axis", envir = .cnt) + 1L, envir = .cnt)
        cat("AXIS rows", paste(rows, collapse = ","), "diag before",
            format(get("d0", envir = .cnt)[rows], digits = 4), "after",
            format(diag(rv$H)[rows], digits = 4), "\n")
      }
    })))
}
assign(".cnt", cnt, envir = globalenv())
res <- test_file(f, package = "frmtmb", env = testthat::test_env("frmtmb"),
                 reporter = "silent")
df <- as.data.frame(res)
cat(sprintf(paste("TRACE %s %s: cov_from_hessian calls %d, %.2f s;",
                  "axis changes %d; pass %d fail %d err %d skip %d\n"),
            arm, basename(f), cnt$n, cnt$t, cnt$axis,
            sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped)))

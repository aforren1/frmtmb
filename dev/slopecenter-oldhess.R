# Lane slopecenter, fix round 1: the new test of review finding F1 seen
# failing. In this session only, outer_re_hessian() is put back to the
# first lane build's (fit_outer_hessian()'s coordinates, no design
# block), and test-slope-center.R runs against it.
# Usage: Rscript dev/slopecenter-oldhess.R
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({library(testthat); library(frmtmb)})
ns <- asNamespace("frmtmb")
old <- function(fit, p, free = seq_along(p), M = NULL) {
  U <- ns$outer_re_basis(fit)
  if (is.null(U) || !identical(unname(as.numeric(fit$opt$par)),
                               unname(as.numeric(p)))) {
    return(NULL)
  }
  rec <- unlist(lapply(attr(U, "blocks"), `[[`, "pos"))
  if (length(intersect(setdiff(seq_along(p), free), rec))) return(NULL)
  h <- tryCatch(ns$fit_outer_hessian(fit), error = function(e) NULL)
  if (is.null(h$Hq) || is.null(h$J) || !all(is.finite(h$Hq))) return(NULL)
  Eq <- h$Eq %||% matrix(0, length(p), length(p))
  list(H = h$Hq[free, free, drop = FALSE],
       E = Eq[free, free, drop = FALSE], M = h$J[, free, drop = FALSE])
}
environment(old) <- ns
unlockBinding("outer_re_hessian", ns)
assign("outer_re_hessian", old, envir = ns)
res <- test_file("tests/testthat/test-slope-center.R", package = "frmtmb",
                 env = test_env("frmtmb"), reporter = "silent")
r <- as.data.frame(res)
cat(sprintf("RESULT test-slope-center.R pass=%d fail=%d err=%d skip=%d warn=%d\n",
            sum(r$nb) - sum(r$failed) - sum(r$skipped), sum(r$failed),
            sum(r$error), sum(r$skipped), sum(r$warning)))
for (t in res) for (e in t$results) {
  if (inherits(e, c("expectation_failure", "expectation_error",
                    "expectation_warning"))) {
    cat("  ", class(e)[1], "[", t$test, "]:",
        substr(gsub("\n", " ", conditionMessage(e)), 1, 200), "\n")
  }
}

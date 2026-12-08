# Check b of the 0.88.0 consolidation (main, 2026-12-07): the fits of a
# test file whose Hessian the standard-error check's re-measure changed.
# Runs one test file with frm() traced on exit and records, per fit in
# call order: the formula, the number of rows, the outer parameters'
# standard errors (sqrt of cov.fixed's diagonal) and the rows the check
# re-measured (sdr$se_axis$rows; absent on 0.87.1). The comparer is
# dev/rel088-chkb-compare.R.
#   Rscript dev/rel088-chkb-run.R <libs ;-separated> <pkg> <test file> <out.rds>
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
pkg <- args[2]
tf <- args[3]
out <- args[4]
Sys.setenv(NOT_CRAN = "true")
mk <- "C:/Users/adf44/Documents/.R/Makevars.win"
if (!nzchar(Sys.getenv("R_MAKEVARS_USER"))) Sys.setenv(R_MAKEVARS_USER = mk)
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
suppressMessages(library(pkg, character.only = TRUE))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), " ", pkg,
    format(packageVersion(pkg)), "\n")
rec <- new.env()
rec$fits <- list()
hook <- quote({
  fit <- returnValue()
  if (inherits(fit, "frmtmb_fit")) {
    s <- tryCatch(frmtmb:::sdr_of(fit), error = function(e) NULL)
    cf <- s$cov.fixed
    se <- if (!is.null(cf)) sqrt(pmax(diag(cf), 0)) else NULL
    if (!is.null(se) && is.null(names(se))) names(se) <- rownames(cf)
    rec$fits[[length(rec$fits) + 1L]] <- list(
      formula = paste(deparse(fit$call$formula %||% fit$call[[2L]]),
                      collapse = " "),
      n = tryCatch(stats::nobs(fit), error = function(e) NA),
      se = se, ll = tryCatch(as.numeric(logLik(fit)),
                             error = function(e) NA_real_),
      axis = s$se_axis$rows, lost = s$se_lost)
  }
})
environment(hook)
suppressMessages(trace("frm", exit = hook, where = asNamespace("frmtmb"),
                       print = FALSE))
res <- test_file(tf, package = pkg, env = testthat::test_env(pkg),
                 reporter = "silent")
r <- as.data.frame(res)
cat("RESULT", basename(tf), "pass=", sum(r$passed), "fail=", sum(r$failed),
    "err=", sum(r$error), "fits", length(rec$fits), "\n")
saveRDS(rec$fits, out)
cat("CHKB RUN DONE\n")

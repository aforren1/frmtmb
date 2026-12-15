# Lane startchk probe 13: run one test file (optionally one test, by its
# description) and print, for every start check, what it found and what
# it reported: the first fit's and the reported fit's log-likelihood and
# code, the evidence, and the records it raised. "ll first" is read on
# entry, before route B can replace the fit.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe13.R <file> [desc]
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(testthat))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "testthat",
    as.character(packageVersion("testthat")), "\n")
Sys.setenv(NOT_CRAN = "true")
ns <- asNamespace("frmtmb")
suppressMessages(trace("cert_starts_route", where = ns, print = FALSE,
  tracer = quote(assign("P13_LL0", tryCatch(-fit$opt$objective, error = function(x) NA), globalenv())),
  exit = quote({
    r <- returnValue()
    e <- r$fit$cache$cert_starts
    ll0 <- get("P13_LL0", globalenv())
    ll1 <- tryCatch(-r$fit$opt$objective, error = function(x) NA)
    why <- vapply(r$records, function(x) x$reason %||% "", "")
    cat(sprintf(paste0("STARTCHK fo=%s | ll first %.6f code %s | ll reported %.6f code %s",
                       " | moved %s gain %s reach %s refit %s tape %s | rec %s\n"),
                paste(deparse(r$fit$call$formula %||% fit$call[[2]]), collapse = ""),
                ll0, fit$opt$convergence, ll1, r$fit$opt$convergence,
                e$moved, format(signif(e$gain %||% NA_real_, 4)), e$reach, e$refit, e$tape,
                paste(why[why %in% c("starts_moved", "starts_refit", "starts_disagree")],
                      collapse = ",")))
  })))
f <- file.path("C:/Users/adf44/source/r/frmtmb-wt-startchk/tests/testthat", a[1])
desc <- if (length(a) > 1) a[2]
res <- if (is.null(desc)) {
  test_file(f, reporter = SummaryReporter$new(max_reports = 1000L), package = "frmtmb", env = test_env("frmtmb"))
} else {
  test_file(f, reporter = SummaryReporter$new(max_reports = 1000L), package = "frmtmb", env = test_env("frmtmb"),
            desc = desc)
}
cat("PROBE13 DONE\n")

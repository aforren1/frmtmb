# Reviewer: run one test file with the no-maximum skip disabled; for every
# route whose first fit carries a no-maximum verdict, print what the check
# does (moved, gain, refit, reported fit's code and records).
#   bash dev/fitcorpus/rscript.sh dev/startchk-rev-nomax.R <abs test file> [desc]
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-rev-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(testthat))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "lib", find.package("frmtmb"), "\n")
Sys.setenv(NOT_CRAN = "true")
ns <- asNamespace("frmtmb")
orig_nomax <- get("cert_starts_nomax", ns)
assign("RV_ORIG", orig_nomax, globalenv())
unlockBinding("cert_starts_nomax", ns)
assign("cert_starts_nomax", function(fit, recs) character(0), ns)
lockBinding("cert_starts_nomax", ns)
suppressMessages(trace("cert_starts_route", where = ns, print = FALSE,
  tracer = quote({
    assign("RV_NM", get("RV_ORIG", globalenv())(fit, recs), globalenv())
    assign("RV_LL0", tryCatch(-fit$opt$objective, error = function(x) NA), globalenv())
    assign("RV_C0", fit$opt$convergence, globalenv())
  }),
  exit = quote({
    nm <- get("RV_NM", globalenv())
    if (length(nm)) {
      r <- returnValue()
      e <- r$fit$cache$cert_starts
      why <- vapply(r$records, function(x) x$reason %||% "", "")
      cat(sprintf("NOMAX %s | fo=%s | ll first %.6f code %s | ll reported %.6f code %s | moved %s gain %s reach %s refit %s | rec %s | refit nomax %s\n",
                  paste(nm, collapse = ","), paste(deparse(fit$call[[2]]), collapse = ""),
                  get("RV_LL0", globalenv()), get("RV_C0", globalenv()),
                  -r$fit$opt$objective, r$fit$opt$convergence,
                  e$moved, format(signif(e$gain %||% NA_real_, 4)), e$reach, e$refit,
                  paste(why, collapse = ","),
                  paste(get("RV_ORIG", globalenv())(r$fit, r$records), collapse = ",")))
    }
  })))
args <- list(a[1], reporter = SummaryReporter$new(max_reports = 1000L), package = "frmtmb",
             env = test_env("frmtmb"))
if (length(a) > 1) args$desc <- a[2]
res <- do.call(test_file, args)
df <- as.data.frame(res)
cat(sprintf("TOTAL pass %d fail %d err %d warn %d skip %d\n", sum(df$passed), sum(df$failed),
            sum(df$error), sum(df$warning), sum(df$skipped)))
cat("REVRUN DONE\n")

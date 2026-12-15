# Reviewer: run one test file against the review lib; print one STARTCHK
# line per start-check route (first fit, reported fit, evidence, records).
#   bash dev/fitcorpus/rscript.sh dev/startchk-rev-run.R <abs test file> [desc]
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-rev-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(testthat))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "brms", as.character(packageVersion("brms")),
    "lib", find.package("frmtmb"), "\n")
Sys.setenv(NOT_CRAN = "true")
ns <- asNamespace("frmtmb")
suppressMessages(trace("cert_starts_route", where = ns, print = FALSE,
  tracer = quote(assign("RV_LL0", tryCatch(-fit$opt$objective, error = function(x) NA), globalenv())),
  exit = quote({
    r <- returnValue()
    e <- r$fit$cache$cert_starts
    ll0 <- get("RV_LL0", globalenv())
    ll1 <- tryCatch(-r$fit$opt$objective, error = function(x) NA)
    why <- vapply(r$records, function(x) x$reason %||% "", "")
    nm <- r$fit$cache$cert_starts_nomax
    cat(sprintf(paste0("STARTCHK fo=%s | ll first %.6f code %s | ll reported %.6f code %s",
                       " | moved %s gain %s reach %s refit %s tape %s nomax %s | rec %s\n"),
                paste(deparse(fit$call[[2]]), collapse = ""),
                ll0, fit$opt$convergence, ll1, r$fit$opt$convergence,
                e$moved, format(signif(e$gain %||% NA_real_, 4)), e$reach, e$refit, e$tape,
                paste(nm, collapse = ","), paste(why, collapse = ",")))
  })))
f <- a[1]
desc <- if (length(a) > 1) a[2]
args <- list(f, reporter = SummaryReporter$new(max_reports = 1000L), package = "frmtmb",
             env = test_env("frmtmb"))
if (!is.null(desc)) args$desc <- desc
res <- do.call(test_file, args)
df <- as.data.frame(res)
cat(sprintf("TOTAL pass %d fail %d err %d warn %d skip %d\n", sum(df$passed), sum(df$failed),
            sum(df$error), sum(df$warning), sum(df$skipped)))
cat("REVRUN DONE\n")

# Lane startchk probe 15: the gp() moves of test-gp-start.R. For each
# check that moves, the test it is in (from the location reporter's
# "Start test" lines), the call's arguments beyond formula and data, the
# first and the reported log-likelihood against the gain read, the
# reported fit's code, its records, and each gp() block's sdgp and
# length scales at the first fit and at the reported one.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe15.R [file]
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(testthat))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
Sys.setenv(NOT_CRAN = "true")
ns <- asNamespace("frmtmb")
gp_pars <- function(f) tryCatch(gp_pars1(f), error = function(e) paste("gp read failed:", conditionMessage(e)))
gp_pars1 <- function(f) {
  bks <- Filter(function(b) identical(b[["covstruct"]], "gp"),
                f$frame[["re_blocks"]] %||% list())
  if (!length(bks)) return("no exact gp block")
  th <- f$estimates[["theta"]]
  paste(vapply(bks, function(b) {
    v <- exp(th[b[["theta_idx"]]])
    paste0(b[["term_label"]] %||% "gp", " sdgp ", format(signif(v[1], 4)),
           " l ", paste(format(signif(v[-1], 4)), collapse = ","))
  }, ""), collapse = "; ")
}
suppressMessages(trace("cert_starts_route", where = ns, print = FALSE,
  tracer = quote({
    assign("P15_FIRST", fit, globalenv())
    assign("P15_RECS", recs, globalenv())
  }),
  exit = quote({
    r <- returnValue()
    e <- r$fit$cache$cert_starts
    f0 <- get("P15_FIRST", globalenv())
    if (isTRUE(e$moved)) {
      why0 <- unique(vapply(get("P15_RECS", globalenv()), function(x) x$reason %||% "", ""))
      why1 <- unique(vapply(r$records, function(x) x$reason %||% "", ""))
      args <- setdiff(names(as.list(f0$call))[-1], c("formula", "data", ""))
      cat(sprintf(paste0("MOVE | ll first %.4f reported %.4f gain read %.4f reach %s refit %s",
                         " | code first %s reported %s | args %s\n",
                         "  first recs: %s\n  reported recs: %s\n  gp first: %s\n  gp reported: %s\n"),
                  -f0$opt$objective, -r$fit$opt$objective, e$gain, e$reach, e$refit,
                  f0$opt$convergence, r$fit$opt$convergence,
                  paste(args, collapse = ","), paste(why0, collapse = ","),
                  paste(why1, collapse = ","), gp_pars(f0), gp_pars(r$fit)))
    }
  })))
f <- file.path("C:/Users/adf44/source/r/frmtmb-wt-startchk/tests/testthat",
               if (length(a)) a[1] else "test-gp-start.R")
res <- test_file(f, reporter = LocationReporter$new(), package = "frmtmb",
                 env = test_env("frmtmb"))
cat("PROBE15 DONE\n")

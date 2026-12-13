# Review of the flat fix: run one core test file as the suite does
# (testthat, NOT_CRAN), list each warning that escapes, by test, and
# every fit the flat test flagged (cert_build() traced at its exit): the
# reading, the named parameters, the other records, the SE analysis.
#   Rscript dev/rel089-flatfix/review/warnprobe.R <test file> <out prefix>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(frmtmb))
library(testthat)
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
`%||%` <- function(a, b) if (is.null(a)) b else a
flagged <- new.env(); flagged$r <- list()
trace("cert_build", where = ns, print = FALSE, exit = quote({
  if (isTRUE(flat$flat)) {
    an <- if (is.environment(fit$cache)) fit$cache$se_fit_an
    rr <- vapply(recs, function(r) paste0(r$level, ":", r$reason, "[",
                                          paste(r$pars, collapse = "+"), "]"), "")
    H <- tryCatch(fit$obj$he(fit$opt$par), error = function(e) NULL)
    x <- list(model = paste(deparse(fit$call), collapse = " "),
              ratio = flat$ratio, coords = flat$coords, source = flat$source,
              pars = paste(flat$pars, collapse = "+"),
              recs = paste(rr, collapse = " "),
              tier = an$tier %||% NA,
              lost = paste(paste0(names(an$lost), ":", an$lost), collapse = "+"),
              maxgrad = max(abs(fit$obj$gr(fit$opt$par))),
              conv = fit$opt$convergence %||% NA,
              est = paste(signif(fit$opt$par, 6), collapse = " "),
              npar = paste(names(fit$opt$par), collapse = " "))
    e <- get("flagged", globalenv())
    e$r <- c(e$r, list(x))
  }
}))
f <- file.path("tests/testthat", a[1])
res <- testthat::test_file(f, package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent")
d <- as.data.frame(res)
cat("file", basename(f), "tests", nrow(d), "pass", sum(d$passed), "fail",
    sum(d$failed), "error", sum(d$error), "warning", sum(d$warning), "\n")
for (t in res) {
  for (e in t$results) {
    if (inherits(e, "expectation_warning") || inherits(e, "expectation_failure") ||
        inherits(e, "expectation_error")) {
      cat("--", class(e)[1], "in test:", t$test, "\n")
      cat(conditionMessage(e), "\n")
    }
  }
}
cat("== flagged fits:", length(flagged$r), "\n")
for (x in flagged$r) {
  cat("--\n")
  for (n in names(x)) cat(" ", n, ":", x[[n]], "\n")
}
cat("WARNPROBE DONE\n")

# Review 4 recheck, Q1: does the new NaN rule in brms_fixef_extra_vcov()
# (a nonzero design row with a variance not above 0) turn any finite
# standard error into NaN on the test fits? Every call is computed with
# the installed function and with the same function minus that line; a
# row NaN now and not before is logged with its old variance.
#   Rscript dev/rel089-flatfix/review/probe17.R <out-log> <test files...>
a <- commandArgs(TRUE)
logf <- a[1]; files <- a[-1]
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(testthat)})
ns <- asNamespace("frmtmb")
f_new <- get("brms_fixef_extra_vcov", ns)
txt <- deparse(f_new)
hit <- grepl("rowSums(A != 0)", txt, fixed = TRUE)
stopifnot(sum(hit) == 1L)
f_old <- eval(parse(text = txt[!hit]))
environment(f_old) <- ns
cur <- new.env()
cur$file <- ""; cur$calls <- 0L; cur$diff <- 0L; cur$zero_old <- 0L
cat("BLAS:", extSoftVersion()[["BLAS"]], "\n", file = logf)
wrap <- function(fit, rows) {
  vn <- f_new(fit, rows)
  vo <- tryCatch(f_old(fit, rows), error = function(e) NULL)
  cur$calls <- cur$calls + 1L
  if (!is.null(vn) && !is.null(vo)) {
    dn <- diag(vn); do <- diag(vo)
    nw <- is.nan(dn) & !is.nan(do)
    cur$zero_old <- cur$zero_old + sum(!is.nan(do) & do <= 0)
    if (any(nw)) {
      cur$diff <- cur$diff + 1L
      cat(sprintf("NEWNAN %s family %s: %s\n", cur$file,
                  paste(vapply(fit$spec$responses, function(r) r$family$family, ""), collapse = "+"),
                  paste(rownames(vn)[nw], signif(do[nw], 4), collapse = "; ")),
          file = logf, append = TRUE)
    }
  }
  vn
}
environment(wrap) <- environment()
assignInNamespace("brms_fixef_extra_vcov", wrap, ns)
Sys.setenv(NOT_CRAN = "true")
for (f in files) {
  cur$file <- basename(f)
  c0 <- cur$calls
  r <- tryCatch(as.data.frame(testthat::test_file(f, reporter = "silent", package = "frmtmb",
                                                   load_package = "installed")),
                error = function(e) { cat("ERROR", f, conditionMessage(e), "\n", file = logf, append = TRUE); NULL })
  cat(sprintf("FILE %s calls %d failed %s\n", basename(f), cur$calls - c0,
              if (is.null(r)) NA else sum(r$failed)), file = logf, append = TRUE)
}
cat(sprintf("TOTAL calls %d with a new NaN %d; old diagonal entries <= 0 (finite): %d\nPROBE17 DONE\n",
            cur$calls, cur$diff, cur$zero_old), file = logf, append = TRUE)

# Reviewer of lane hmmst, punch verification: run test-hmm-starts.R on
# the lane build with the `$best` condition of hmm_starts() replaced in
# the namespace, so the tests are seen against a rule that differs from
# the shipped one in that one expression only.
#   Rscript dev/hmmst-rev-mutant.R <mutant>
#   M1  the rule the review read: conv && !warned && lli > bl + mode_tol
#   M2  likelihood only, no preference for a refit frm() did not warn on:
#       conv && lli > bl + mode_tol
#   M0  no change (the build as shipped)
local({
.libPaths(c("C:/Users/adf44/source/r/wt-hmmst-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
mut <- commandArgs(trailingOnly = TRUE)[1L]
suppressMessages(library(testthat))
p <- "frmtmb.latent"
suppressMessages(library(p, character.only = TRUE))
cat("lib: ", p, " ", as.character(utils::packageVersion(p)), " ",
    dirname(find.package(p)), "; frmtmb ",
    as.character(utils::packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "\n", sep = "")
ns <- asNamespace(p)
fn <- get("hmm_starts", envir = ns)
# the one `if` whose condition reads best_warned, replaced in place
swap <- function(e, new) {
  if (!is.call(e)) return(list(e = e, n = 0L))
  hits <- 0L
  if (identical(e[[1L]], as.name("if")) &&
      any(grepl("best_warned", deparse(e[[2L]]), fixed = TRUE))) {
    cat("found condition:", paste(deparse(e[[2L]]), collapse = " "), "\n")
    if (!is.null(new)) e[[2L]] <- new
    hits <- 1L
  }
  for (i in seq_along(e)[-1L]) {
    a <- tryCatch(e[[i]], error = function(err) NULL)
    if (is.call(a)) {
      r <- swap(a, new)
      e[[i]] <- r$e
      hits <- hits + r$n
    }
  }
  list(e = e, n = hits)
}
new <- switch(mut,
  M0 = NULL,
  M1 = quote(conv && !warned && is.finite(lli) && lli > bl + mode_tol),
  M2 = quote(conv && lli > bl + mode_tol),
  stop("unknown mutant ", mut))
r <- swap(body(fn), new)
stopifnot(r$n == 1L)
if (!is.null(new)) {
  body(fn) <- r$e
  utils::assignInNamespace("hmm_starts", fn, ns = p)
  cat("mutant", mut, "installed:", paste(deparse(new), collapse = " "), "\n")
} else {
  cat("mutant M0: no change\n")
}
f <- "C:/Users/adf44/source/r/frmtmb-wt-hmmst/extensions/frmtmb.latent/tests/testthat/test-hmm-starts.R"
res <- test_file(f, package = p, env = testthat::test_env(p),
                 reporter = "silent")
for (t in res) {
  for (x in t$results) {
    k <- if (inherits(x, "expectation_failure")) "FAIL" else
      if (inherits(x, "expectation_error")) "ERROR" else
        if (inherits(x, "expectation_skip")) "SKIP" else
          if (inherits(x, "expectation_warning")) "WARN" else NA
    if (!is.na(k)) {
      cat("DETAIL ", k, " [", t$test, "] ",
          substr(gsub("\n", " | ", conditionMessage(x)), 1, 300), "\n",
          sep = "")
    }
  }
}
d <- as.data.frame(res)
cat("RESULT ", mut, " test-hmm-starts.R pass=", sum(d$passed), " fail=",
    sum(d$failed), " err=", sum(d$error), " skip=", sum(d$skipped),
    " warn=", sum(d$warning), "\n", sep = "")
})

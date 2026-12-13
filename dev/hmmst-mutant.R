# Lane hmmst, punch round 2: run test-hmm-starts.R on the lane build with
# hmm_starts_pick() replaced in the namespace, so the tests are seen
# against a rule that differs from the shipped one in that function only.
# After dev/hmmst-rev-mutant.R (the reviewer's), whose in-loop condition no
# longer exists.
#   Rscript dev/hmmst-mutant.R <mutant>
#   P0  no change (the build as shipped)
#   P1  never a warned refit (the rule of build 1): warned rows are not
#       candidates
#   P2  likelihood only, no preference for a refit without a warning (the
#       reviewer's M2): the original if a candidate, else the highest
#       candidate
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
stopifnot(exists("hmm_starts_pick", envir = ns, inherits = FALSE))
p1 <- function(ll, warned, pass, mode_tol) {
  pass <- pass & is.finite(ll) & !warned
  top <- max(ll[pass])
  cand <- pass & ll >= top - mode_tol
  if (cand[1L]) return(1L)
  cand[1L] <- FALSE
  k <- which(cand)
  if (length(k)) k[which.max(ll[k])] else 1L
}
p2 <- function(ll, warned, pass, mode_tol) {
  pass <- pass & is.finite(ll)
  top <- max(ll[pass])
  cand <- pass & ll >= top - mode_tol
  if (cand[1L]) return(1L)
  cand[1L] <- FALSE
  k <- which(cand)
  if (length(k)) k[which.max(ll[k])] else 1L
}
new <- switch(mut, P0 = NULL, P1 = p1, P2 = p2,
              stop("unknown mutant ", mut))
if (!is.null(new)) {
  environment(new) <- ns
  utils::assignInNamespace("hmm_starts_pick", new, ns = p)
  cat("mutant", mut, "installed\n")
} else {
  cat("mutant P0: no change\n")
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

# Shows that tracing does not change a fit: each case's draw 0 is fitted
# untraced, then traced, then untraced again, in one process (a fresh
# process can differ by a few ulps by core type, dev/rtmb-pitfalls.md
# item 21), and the three are compared with identical(): the estimates,
# the objective, the convergence code, the warning and message classes,
# and the standard errors of summary().
#   Rscript dev/fitcorpus/trace-check.R <library> <ids>
# Run from the worktree root.
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
cases <- fc_load_cases(a[2])
for (p in unique(unlist(lapply(cases, `[[`, "packages")))) {
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}
one <- function(cs) {
  d <- fc_draw_data(cs, 0)
  cap <- fc_capture(cs$fit(d))
  f <- cap$value
  if (inherits(f, "error")) return(list(err = conditionMessage(f)))
  cap2 <- fc_capture(fc_pkg_se(f))
  list(par = f$opt$par, obj = f$opt$objective, conv = f$opt$convergence,
       w = c(cap$wcls, cap2$wcls), m = cap$mcls, se = cap2$value)
}
untrace_all <- function() {
  for (key in fc_trace_env$traced) {
    pkg <- sub("::.*", "", key)
    nm <- sub(".*::", "", key)
    suppressMessages(untrace(nm, where = asNamespace(pkg)))
  }
}
res <- list()
for (cs in cases) {
  A <- one(cs)
  fc_trace_install()
  B <- one(cs)
  n_tr <- length(fc_trace_env$traced)
  untrace_all()
  C <- one(cs)
  res[[cs$id]] <- c(identical(A, B), identical(A, C))
  cat(sprintf("%-36s traced(%d fns) identical to untraced: %s; untraced twice identical: %s\n",
              cs$id, n_tr, identical(A, B), identical(A, C)))
}
ok <- vapply(res, function(x) x[1], NA)
cat(sprintf("TRACE-CHECK: %d of %d cases identical traced and untraced\n",
            sum(ok), length(ok)))

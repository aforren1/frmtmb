# Lane dcorpus, punch round 1: probes of the new cases. For each: the fit,
# its keys, conditions and objective; for the eam weights cases the
# profile of the objective in each outer parameter's direction of travel
# (every other parameter re-optimized), to see whether it falls without
# end (no maximum).
#   Rscript dev/dcorpus-probe2.R <ids>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
for (cs in fc_load_cases(a[1])) {
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- cs$data(cs$seed)
  cap <- fc_capture(cs$fit(d))
  f <- cap$value
  cat("==", cs$id, "\n")
  if (inherits(f, "error")) {
    cat("  ERROR", conditionMessage(f), "\n")
    next
  }
  keys <- fc_outer_keys(f)
  p0 <- f$opt$par
  cat("  fn", f$obj$fn(p0), "conv", f$opt$convergence, "\n  warnings",
      paste(unique(cap$wcls), collapse = ";"), "| messages",
      paste(unique(cap$mcls), collapse = ";"), "\n")
  cat("  par", paste(keys, signif(p0, 6), collapse = "; "), "\n")
  if (!grepl("^d-ext-eam-wcens", cs$id)) next
  fn <- fc_safe_fn(f$obj)
  gr <- fc_safe_gr(f$obj)
  for (j in seq_along(p0)) {
    for (s in c(-10, -5, 5, 10)) {
      b <- p0[j] + s
      o <- tryCatch(stats::nlminb(p0[-j], function(v) {
        q <- p0; q[-j] <- v; q[j] <- b; fn(q) },
        function(v) { q <- p0; q[-j] <- v; q[j] <- b; gr(q)[-j] },
        control = list(iter.max = 500)), error = function(e) NULL)
      cat(sprintf("  profile %-28s at %+8.3f (fit %+8.3f): %s\n", keys[j], b,
                  p0[j], if (is.null(o)) "error" else format(o$objective,
                                                             digits = 10)))
    }
  }
}
cat("PROBE2 DONE\n")

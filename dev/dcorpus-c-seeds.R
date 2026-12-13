# Fits one case over several data seeds and prints each fit's estimates
# and warnings, to pick a seed whose maximum is interior.
#   Rscript dev/dcorpus-c-seeds.R <library> <id> <seeds comma-separated>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
cs <- fc_load_cases(a[2])[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
for (s in as.integer(strsplit(a[3], ",")[[1]])) {
  d <- cs$data(s)
  t0 <- proc.time()[["elapsed"]]
  cap <- fc_capture(cs$fit(d))
  el <- proc.time()[["elapsed"]] - t0
  f <- cap$value
  if (inherits(f, "error")) {
    cat("seed", s, "ERROR", conditionMessage(f), "\n")
    next
  }
  cap2 <- fc_capture(fc_pkg_se(f))
  cat(sprintf("seed %d  %.2f s  nll %.6f  conv %d\n", s, el, f$opt$objective,
              f$opt$convergence))
  cat("  par:", paste(names(cap2$value)[seq_along(f$opt$par)],
                      signif(f$opt$par, 4), collapse = "; "), "\n")
  cat("  se :", paste(signif(cap2$value, 3), collapse = " "), "\n")
  w <- c(cap$wmsg, cap2$wmsg)
  if (length(w)) cat("  WARN:", substr(w, 1, 120), sep = "\n   ")
  cat("\n")
}

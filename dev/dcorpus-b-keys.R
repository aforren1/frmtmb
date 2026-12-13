# Helper b of lane dcorpus: fit a case once and print its parameter keys,
# estimates, the package's SEs, conditions and time, to write ref$starts
# and ref$box.
#   Rscript dev/dcorpus-b-keys.R <library> <id>[,<id>...]
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
for (id in strsplit(a[2], ",")[[1]]) {
  cs <- fc_load_case(file.path(fc_root(), "cases", paste0(id, ".R")))
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- cs$data(cs$seed)
  t0 <- proc.time()[["elapsed"]]
  cap <- fc_capture(cs$fit(d))
  el <- proc.time()[["elapsed"]] - t0
  cat("==", id, "n", nrow(d), "fit", round(el, 1), "s\n")
  f <- cap$value
  if (length(cap$wmsg)) cat(paste0("  W [", cap$wcls, "] ", cap$wmsg),
                            sep = "\n")
  if (length(cap$mmsg)) cat(paste0("  M [", cap$mcls, "] ", cap$mmsg),
                            sep = "\n")
  if (inherits(f, "error")) {
    cat("  ERROR", conditionMessage(f), "\n")
    next
  }
  keys <- fc_outer_keys(f)
  se <- tryCatch(suppressWarnings(fc_pkg_se(f)), error = function(e) NULL)
  print(data.frame(key = keys, par = as.numeric(f$opt$par),
                   start = as.numeric(f$obj$par),
                   se = if (is.null(se)) NA else as.numeric(se[keys])),
        digits = 7)
  cat("  conv", f$opt$convergence, f$opt$message, " fn",
      format(f$obj$fn(f$opt$par), digits = 15), " logLik",
      format(as.numeric(logLik(f)), digits = 15), "\n")
}

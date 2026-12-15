# Lane startchk: is fit$obj the dry-run tape (same names, same value at
# the fit's point)? Per case draw 0.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe1.R <lib> <ids,comma>
a <- commandArgs(TRUE)
source("dev/startchk-corpus/lib.R")
fc_setup(a[1])
ns <- asNamespace("frmtmb")
for (id in strsplit(a[2], ",")[[1]]) {
  cs <- fc_load_cases(id)[[1]]
  for (p in cs$packages) suppressPackageStartupMessages(library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  fit <- fc_capture(cs$fit(d))$value
  tp <- fc_capture(cs$fit(d, dry_run = "objective"))$value
  ob <- tp$obj
  same <- identical(names(ob$par), names(fit$obj$par))
  p <- as.numeric(fit$opt$par)
  f1 <- as.numeric(fit$obj$fn(p)); f2 <- as.numeric(ob$fn(p))
  t0 <- Sys.time(); invisible(fc_capture(cs$fit(d, dry_run = "objective")))
  tt <- as.numeric(Sys.time() - t0, units = "secs")
  ct <- tryCatch(ns$centered_tape(fit), error = function(e) NULL)
  cat(sprintf("%s same_names %s f_fitobj %.10f f_dry %.10f opt %.10f diff %.2e tape_sec %.3f centered %s tier %s units %s\n",
              id, same, f1, f2, fit$opt$objective, f1 - f2, tt, !is.null(ct),
              fit$cert$scope$tier, paste(signif(range(fit$par_units %||% 1), 3), collapse = "..")))
}
cat("PROBE1 DONE\n")

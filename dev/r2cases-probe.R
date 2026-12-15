# Lane r2cases: fits draw 0 of each named case (optionally at another data
# seed, "id@seed") on <lib> and prints the time, the optimizer's code, the
# certificate's level, the warning and message classes and the outer SEs.
# Used to choose the new cases' designs before their references.
#   bash dev/fitcorpus/rscript.sh dev/r2cases-probe.R <lib> <id[@seed],...>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
specs <- strsplit(a[2], ",", fixed = TRUE)[[1]]
for (sp in specs) {
  id <- sub("@.*", "", sp)
  cs <- fc_load_cases(id)[[1]]
  seed <- if (grepl("@", sp)) as.integer(sub(".*@", "", sp)) else cs$seed
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- cs$data(seed)
  t0 <- proc.time()[["elapsed"]]
  cap <- fc_capture(cs$fit(d))
  t1 <- proc.time()[["elapsed"]] - t0
  fit <- cap$value
  if (inherits(fit, "error")) {
    cat(sprintf("PROBE %s seed %d ERROR %s (%.1fs)\n", id, seed,
                conditionMessage(fit), t1))
    next
  }
  cap2 <- fc_capture({ s <- summary(fit); fc_pkg_se(fit) })
  se <- if (inherits(cap2$value, "error")) NULL else cap2$value
  cat(sprintf(paste0("PROBE %s seed %d t %.2f conv %s obj %.8f level %s ",
                     "W[%s] M[%s]\n"), id, seed, t1, fit$opt$convergence,
              fit$opt$objective, fit$cert$level %||% "NA",
              paste(unique(c(cap$wcls, cap2$wcls)), collapse = ";"),
              paste(unique(c(cap$mcls, cap2$mcls)), collapse = ";")))
  cat("  par:", paste(sprintf("%s=%.4g", fc_outer_keys(fit), fit$opt$par),
                      collapse = " "), "\n")
  if (length(se)) cat("  se:", paste(sprintf("%s=%.4g", names(se), se),
                                     collapse = " "), "\n")
  if (length(cap$wmsg)) cat("  wmsg:", paste(substr(unique(cap$wmsg), 1, 100),
                                             collapse = " | "), "\n")
}
cat("PROBE DONE\n")

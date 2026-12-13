# Reviewer of lane nestq, lane build: alpha = 0 fits of seeds 20261209
# (profiled), 20261211, 20261213; reported value against the reviewer's
# integral at the reported point; time per stage. Saves the end points to
# dev/nestq-rev-lane.rds for dev/nestq-rev-base.R.
.libPaths(c("C:/Users/adf44/source/r/wt-nestq-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
cat("installed quad_nest_fit has rounds_from:",
    any(grepl("rounds_from", deparse(ns$quad_nest_fit))), "\n")
source("dev/nestq-rev-common.R")

# call counts and inclusive time of the stages
TM <- new.env()
TM$n <- list(); TM$t <- list()
tmark <- function(fn) {
  suppressMessages(trace(fn, where = ns, print = FALSE,
    tracer = bquote({
      TM$start[[.(fn)]] <- c(TM$start[[.(fn)]], proc.time()[[3]])
    }),
    exit = bquote({
      s <- TM$start[[.(fn)]]
      TM$t[[.(fn)]] <- (TM$t[[.(fn)]] %||% 0) + proc.time()[[3]] - s[length(s)]
      TM$start[[.(fn)]] <- s[-length(s)]
      TM$n[[.(fn)]] <- (TM$n[[.(fn)]] %||% 0) + 1
    })))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
for (fn in c("quad_nest_fit", "escape_stationary", "mo_search",
             "quad_nest_anchor", "quad_nest_objective", "optimize_obj"))
  tmark(fn)

out <- list()
for (seed in c(20261209L, 20261211L, 20261213L)) {
  d <- sim(seed)
  TM$n <- list(); TM$t <- list(); TM$start <- list()
  prof <- seed == 20261209L
  if (prof) Rprof("dev/nestq-rev-lane.prof", interval = 0.02)
  r <- fit_w(d, start0(d))
  if (prof) Rprof(NULL)
  f <- r$fit
  p <- f$opt$par
  ti <- proc.time()[[3]]
  ex <- my_nll(p, d)
  tex <- proc.time()[[3]] - ti
  cat(sprintf("\nseed %d alpha0: %.1fs rounds %s settled %s code %d alpha %.6g\n",
              seed, r$sec, f$quad_nested$rounds, f$quad_nested$settled,
              f$opt$convergence, p[[4]]))
  cat("  reported -logLik", f10(-as.numeric(logLik(f))), " opt$objective",
      f10(f$opt$objective), "\n")
  cat("  reviewer integral at the point", f10(ex), sprintf("(%.1fs)", tex),
      " integral - reported", sprintf("%+.6f", ex - f$opt$objective), "\n")
  cat("  rule_error in quad_nested:", format(f$quad_nested$rule_error), "\n")
  cat("  escape record:", paste(names(f$opt$stationary_escape),
      format(f$opt$stationary_escape, digits = 4), sep = "=", collapse = " "), "\n")
  cat("  laplace escape record:", paste(names(f$opt$stationary_escape_laplace),
      format(f$opt$stationary_escape_laplace, digits = 4), sep = "=", collapse = " "), "\n")
  for (w in r$warn) cat("  warning", w, "\n")
  cat("  stage calls / inclusive seconds (nested calls double-count):\n")
  for (fn in names(TM$n)) cat(sprintf("    %-22s %4d %8.2f\n", fn, TM$n[[fn]], TM$t[[fn]]))
  out[[as.character(seed)]] <- list(par = p, obj = f$opt$objective, sec = r$sec,
                                    integral = ex, warn = r$warn)
}
saveRDS(out, "dev/nestq-rev-lane.rds")
sp <- summaryRprof("dev/nestq-rev-lane.prof")
cat("\nRprof seed 20261209, by.total (top 40):\n")
print(head(sp$by.total, 40))
cat("done\n")

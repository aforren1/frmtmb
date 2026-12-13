# Probe of control cases before their reference run: fits draw 0 of each
# case once, prints the time, every warning and message class, the outer
# keys with estimates and standard errors, and, where the case names an
# independent route, that route's value and SEs beside the fit's.
#   Rscript dev/dcorpus-c-probe.R <library> <ids comma-separated>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
cases <- fc_load_cases(a[2])
for (cs in cases) {
  cat("\n=====", cs$id, "\n")
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- cs$data(cs$seed)
  cat("rows", nrow(d), "\n")
  t0 <- proc.time()[["elapsed"]]
  cap <- fc_capture(cs$fit(d))
  el <- proc.time()[["elapsed"]] - t0
  fit <- cap$value
  cat(sprintf("fit %.2f s\n", el))
  if (length(cap$wcls)) cat("WARN:", paste(cap$wcls, cap$wmsg, sep = ": ",
                                           collapse = "\n  "), "\n")
  if (length(cap$mcls)) cat("MSG:", paste(cap$mcls, substr(cap$mmsg, 1, 100),
                                          sep = ": ", collapse = "\n  "), "\n")
  if (inherits(fit, "error")) {
    cat("ERROR:", conditionMessage(fit), "\n")
    next
  }
  cap2 <- fc_capture({
    s <- summary(fit)
    fc_pkg_se(fit)
  })
  if (length(cap2$wcls)) cat("SUMMARY WARN:", paste(cap2$wcls, cap2$wmsg,
                                                    sep = ": ",
                                                    collapse = "\n  "), "\n")
  se <- cap2$value
  keys <- fc_outer_keys(fit)
  cat("conv", fit$opt$convergence, fit$opt$message, " nll",
      format(fit$opt$objective, digits = 12), "\n")
  est <- c(fit$opt$par, rep(NA, max(0, length(se) - length(keys))))
  print(data.frame(key = names(se), est = signif(est, 6),
                   se = signif(se, 5)), row.names = FALSE)
  if (is.function(cs$ref$indep)) {
    ic <- fc_capture(cs$ref$indep(d))
    if (inherits(ic$value, "error")) {
      cat("INDEP ERROR:", conditionMessage(ic$value), "\n")
    } else {
      iv <- ic$value
      cat("INDEP", iv$how, " nll", format(iv$nll + (iv$const %||% 0),
                                          digits = 12),
          " diff fit-indep", format(fit$opt$objective - iv$nll -
                                      (iv$const %||% 0), digits = 4), "\n")
      if (length(iv$se)) {
        k <- intersect(names(iv$se), names(se))
        print(data.frame(key = k, se_fit = signif(se[k], 6),
                         se_indep = signif(iv$se[k], 6),
                         rel = signif(se[k] / iv$se[k] - 1, 3)),
              row.names = FALSE)
        miss <- setdiff(names(iv$se), names(se))
        if (length(miss)) cat("indep keys not in fit:", miss, "\n")
      }
    }
  }
}
cat("PROBE DONE\n")

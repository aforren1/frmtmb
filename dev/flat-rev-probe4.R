# Reviewer of lane flat: the two cases nearest the threshold, over new
# data seeds instead of ulp draws: d-nl-ridge-weakprior and
# n-skewn-three-bodies (a true product alias). Corpus read-only from
# frmtmb-wt-dcorpus. Library: wt-flat-lib over rellib-r29.
#   Rscript dev/flat-rev-probe4.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
for (id in c("d-nl-ridge-weakprior", "n-skewn-three-bodies")) {
  cs <- fc_load_cases(id)[[1]]
  cat("\n==", id, " case seed", cs$seed, "\n")
  cat(sprintf("%6s %12s %12s %6s %s\n", "seed", "ratio", "max|g|", "flat",
              "warnings"))
  for (s in cs$seed + 0:19) {
    d <- cs$data(s)
    cap <- fc_capture(cs$fit(d))
    fit <- cap$value
    if (inherits(fit, "error")) {
      cat(sprintf("%6d error %s\n", s, substr(conditionMessage(fit), 1, 80)))
      next
    }
    st <- ns$obj_state_save(fit$obj)
    g <- tryCatch(max(abs(as.numeric(fit$obj$gr(fit$opt$par)))),
                  error = function(e) NA)
    ns$obj_state_restore(fit$obj, st)
    r <- ns$cert_flat_check(fit)
    cat(sprintf("%6d %12.3g %12.3g %6s %s\n", s, r$ratio, g, r$flat,
                paste(unique(cap$wcls), collapse = ";")))
  }
}
cat("\nPROBE4 DONE\n")

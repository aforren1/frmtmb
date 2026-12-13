# Reviewer of lane flat: what a user reads for the parameters `pars`
# names on the gp cases (summary(), confint(), the flat test).
#   Rscript dev/flat-rev-names.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
for (id in c("d-gp-hsgp-sigz", "d-gp-hbypois")) {
  cs <- fc_load_cases(id)[[1]]
  fit <- fc_capture(cs$fit(fc_draw_data(cs, 0)))$value
  r <- ns$cert_flat_check(fit)
  cat("\n==", id, " pars:", r$pars, "\n")
  cat("cert_flat_names:", ns$cert_flat_names(fit), "\n")
  s <- fc_capture(summary(fit))$value
  cat("summary() component names:", names(s), "\n")
  for (nm in intersect(c("gp", "random", "spec_pars", "fixed"), names(s))) {
    x <- s[[nm]]
    cat(" ", nm, ":", if (is.list(x) && !is.data.frame(x))
      paste(names(x), vapply(x, function(y) paste(rownames(y), collapse = ","), ""))
      else rownames(x), "\n")
  }
}
cat("NAMES DONE\n")

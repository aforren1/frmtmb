# Lane flat: first look at cert_flat_check() on a few corpus draws:
# names, ratio, agreement of cert_flat_jacobian() with numDeriv, and the
# SE check's Hessian.
#   Rscript dev/flat-explore.R
wt <- "C:/Users/adf44/source/r/frmtmb-wt-flat"
setwd(wt)
source("dev/flat-corpus/lib.R")
fc_root <- function() file.path(wt, "dev/flat-corpus")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
for (id in c("d-alias-ri-reml", "c-gau-glm-a", "c-ber-rs-a")) {
  cs <- fc_load_cases(id)[[1]]
  d <- fc_draw_data(cs, 0)
  cap <- fc_capture(cs$fit(d))
  fit <- cap$value
  cat("\n==", id, " warn:", cap$wcls, " msg:", cap$mcls, "\n")
  print(names(fit$opt$par))
  print(ns$outer_par_labels(fit))
  print(ns$cert_flat_names(fit))
  r <- ns$cert_flat_check(fit)
  str(r)
  if (length(fit$obj$env$random)) {
    p <- as.numeric(fit$opt$par)
    Hn <- numDeriv::jacobian(function(q) as.numeric(fit$obj$gr(q)), p,
                             method = "Richardson")
    Hm <- ns$cert_flat_jacobian(function(q) as.numeric(fit$obj$gr(q)), p)
    cat("identical to numDeriv:", identical(Hn, Hm), "\n")
  }
  hf <- fit$cache$hessian_fixed
  cat("hessian_fixed at fit time:", !is.null(hf), " se_explained:",
      format(fit$cache$se_explained), "\n")
  Hse <- if (!is.null(hf)) hf$H else ns$fit_outer_hessian(fit)$H
  r2 <- ns$cert_flat_check(fit, hess = Hse)
  str(r2)
  ci <- tryCatch(rownames(confint(fit)), error = function(e) conditionMessage(e))
  print(ci)
}

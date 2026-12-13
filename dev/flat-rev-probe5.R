# Reviewer of lane flat: is the test's own Richardson Hessian on the two
# year-slope cases (d-slope-smooth-flat, d-slope-prior, draw 0) a reading
# of the likelihood or of the differences? Same Jacobian at three step
# sizes (numDeriv d = 1e-3, 1e-4 = the test's, 1e-5), and the SE check's
# Hessian (fit_outer_hessian()). Corpus read-only from frmtmb-wt-dcorpus.
#   Rscript dev/flat-rev-probe5.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
rd <- function(H) {
  H <- (H + t(H)) / 2
  dg <- diag(H)
  if (!all(is.finite(H))) return("not finite")
  if (!all(dg > 0)) return(sprintf("diag <= 0 at %s",
                                   paste(which(dg <= 0), collapse = ",")))
  S <- H / sqrt(dg %o% dg)
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  sprintf("ratio %.3g  scaled eig [%s]  diag [%s]", min(ev) / max(abs(ev)),
          paste(signif(ev, 3), collapse = " "),
          paste(signif(dg, 3), collapse = " "))
}
for (id in c("d-slope-smooth-flat", "d-slope-prior", "d-alias-ri-reml")) {
  cs <- fc_load_cases(id)[[1]]
  fit <- fc_capture(cs$fit(fc_draw_data(cs, 0)))$value
  obj <- fit$obj
  p <- as.numeric(fit$opt$par)
  st <- ns$obj_state_save(obj)
  cat("\n==", id, " np", length(p), " names",
      paste(ns$cert_flat_names(fit), collapse = ","), "\n")
  cat("  p:", signif(p, 4), "\n")
  g <- as.numeric(obj$gr(p))
  cat("  gradient:", signif(g, 3), "\n")
  for (dd in c(1e-3, 1e-4, 1e-5)) {
    ns$obj_state_restore(obj, st)
    H <- numDeriv::jacobian(function(q) as.numeric(obj$gr(q)), p,
                            method = "Richardson",
                            method.args = list(d = dd, eps = dd))
    cat(sprintf("  Richardson d = %.0e: %s\n", dd, rd(H)))
    cat(sprintf("     asymmetry max|H - t(H)| / max|H| %.3g\n",
                max(abs(H - t(H))) / max(abs(H))))
  }
  ns$obj_state_restore(obj, st)
  hs <- ns$fit_outer_hessian(fit)
  cat("  SE check's Hessian:", rd(hs$H), "\n")
  ns$obj_state_restore(obj, st)
}
cat("\nPROBE5 DONE\n")

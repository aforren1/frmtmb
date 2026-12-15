# The run-off direction of an ordbeta() fit with no exact 0 against the
# covariance's own largest-variance direction, in cov_fixed_raw and in
# cov_fixed_prop
args <- commandArgs(TRUE)
arm <- if (length(args)) args[[1]] else "after"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
options(width = 150, digits = 8)
for (fx in c("ordbeta_no0", "ordbeta_no0_xig")) {
  fit <- suppressWarnings(runoff_fixtures[[fx]](0))
  sdr <- frmtmb:::sdr_of(fit)
  on <- frmtmb:::outer_par_names(fit)
  cat("\n==", fx, "\n")
  print(fit$estimates[c("beta", "betad")])
  for (nmv in c("cov_fixed_raw", "cov_fixed_prop", "cov.fixed")) {
    V <- sdr[[nmv]]
    if (is.null(V)) next
    cat(nmv, "se:", format(sqrt(diag(V)), digits = 6), "\n")
    f <- which(is.finite(diag(V)))
    e <- eigen(V[f, f], symmetric = TRUE)
    cat("  top eigvec:", format(e$vectors[, 1], digits = 4), " value",
        format(e$values[1], digits = 4), "\n")
  }
  N <- fit$cache$se_runoff_null %||% fit$cache$se_flat_null
  cat("N:\n"); print(N)
  H <- tryCatch(solve(sdr$cov_fixed_raw), error = function(e) NULL)
  Ha <- tryCatch(frmtmb:::fit_outer_hessian(fit)$H, error = function(e) NULL)
  if (!is.null(Ha)) {
    cat("AD/outer Hessian along N:", format(drop(crossprod(N, Ha %*% N)),
                                            digits = 4), "\n")
    cat("diag:", format(diag(Ha), digits = 4), "\n")
  }
}

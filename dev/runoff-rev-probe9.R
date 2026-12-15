# Third review, lane runoff.
# A. softit (now strict) against logit and cauchit on the run-off
#    fixtures' data: marks, level, fitted() NaN per category.
# B. Where the hold on the full inverse departs from the limit model
#    (ordbeta_no0 k = 3, the largest in probe8): the entry, in absolute
#    and correlation scale, and the fitted() SEs from each.
# Usage: runoff-rev-probe9.R <after|base>
arm <- commandArgs(TRUE)[[1]]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
cat("\n== A. links on the run-off fixtures' data ==\n")
nan_cat <- function(f) {
  ft <- suppressWarnings(fitted(f))
  paste(apply(ft[, "Est.Error", ], 2, function(s) sum(!is.finite(s))),
        collapse = "/")
}
row <- function(lbl, f) {
  U <- ns$sdr_of(f)$se_null
  cat(sprintf("%-28s %-6s %-40s limit %s runoff %s | NaN/cat %s\n", lbl,
              f$cert$level, paste(names(f$cert$reasons), collapse = ","),
              paste(as.integer(attr(U, "limit")), collapse = ""),
              paste(as.integer(attr(U, "runoff")), collapse = ""),
              nan_cat(f)))
}
for (lk in c("logit", "softit", "cauchit")) {
  for (k in 0:4) {
    f <- suppressWarnings(fx_thres(k, cumulative(lk)))
    row(paste("cumulative", lk, "k", k), f)
    f <- suppressWarnings(fx_thres(k, acat(lk)))
    row(paste("acat", lk, "k", k), f)
  }
}
# the probit fixture's data under softit
for (k in 0:4) {
  set.seed(3)
  x <- rnorm(200)
  y <- cut(x + rnorm(200), c(-Inf, -0.5, 0.5, Inf), labels = FALSE)
  f <- suppressWarnings(frm(y | thres(4) ~ x,
                            data = data.frame(y = y, x = x * (1 + 2e-15 * k)),
                            family = cumulative("softit")))
  row(paste("probit data, softit k", k), f)
}
cat("\n== B. hold against the limit model, ordbeta_no0 ==\n")
for (k in c(3, 14, 15)) {
  f <- suppressWarnings(runoff_fixtures$ordbeta_no0(k))
  s <- ns$sdr_of(f)
  P <- s$cov_fixed_prop
  N <- f$cache$se_runoff_null
  N <- unclass(N); attributes(N) <- list(dim = dim(N))
  H <- ns$fit_outer_hessian(f)$H
  q <- qr(N)
  Z <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
  Tm <- Z %*% solve(crossprod(Z, H %*% Z), t(Z))
  dT <- diag(Tm)
  sc <- sqrt(outer(dT, dT))
  dd <- abs(P - Tm) / sc
  w <- which(dd == max(dd), arr.ind = TRUE)[1, ]
  cat(sprintf("k=%2d worst (%d,%d): P %.6e limit %.6e rel %.2e | diag rel %s\n",
              k, w[1], w[2], P[w[1], w[2]], Tm[w[1], w[2]], max(dd),
              paste(signif(abs(diag(P) - dT) / dT, 2), collapse = " ")))
  cat("  run-off variance N'V0N:",
      signif(drop(crossprod(N, (s$cov_fixed_raw %||% s$cov.fixed) %*% N)), 4),
      "\n")
  # fitted() SE from P against from the limit model, by the delta method
  # through the fit's own fitted() Jacobian is not exposed; compare the
  # mean's SE where both read only the mean's parameters
  cat("  mean-block rel diff (1:2):",
      signif(max(abs(P[1:2, 1:2] - Tm[1:2, 1:2]) / sc[1:2, 1:2]), 3), "\n")
}
cat("PROBE9 DONE\n")

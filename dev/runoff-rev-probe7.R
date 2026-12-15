# Review probe of lane runoff. Usage: runoff-rev-probe.R <after|base>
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
cap <- function(expr) {
  w <- list()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
wcls <- function(w) paste(vapply(w, function(x) {
  r <- tryCatch(paste(ns$cert_reason(x), collapse = "+"),
                error = function(e) NA)
  paste0(class(x)[1], "/", r)
}, ""), collapse = ";")
lostf <- function(fit) {
  l <- ns$sdr_of(fit)$se_lost
  if (!length(l)) return("-")
  paste(names(l), l, sep = "=", collapse = ",")
}
rs <- function(fit) paste(names(fit$cert$reasons), collapse = ",")
cat("\n== U1. fitted() SEs around the draws whose run-off is not held ==\n")
for (nm in c("ordbeta_no0", "ordbeta_no0_xig")) {
  ks <- if (nm == "ordbeta_no0") c(14, 15, 16) else c(4, 5, 6)
  for (k in ks) {
    f <- cap(runoff_fixtures[[nm]](k))$value
    sdr <- ns$sdr_of(f)
    ft <- cap(fitted(f))$value
    se <- ft[, "Est.Error"]
    cat(sprintf("%s k=%d level %s | se_null cols %d, marks limit %s | fitted SE min %.5g median %.5g max %.5g | NaN %d\n",
                nm, k, f$cert$level, NCOL(sdr$se_null),
                paste(attr(sdr$se_null, "limit"), collapse = ","),
                min(se, na.rm = TRUE), median(se, na.rm = TRUE),
                max(se, na.rm = TRUE), sum(!is.finite(se))))
  }
}
cat("PROBE DONE\n")

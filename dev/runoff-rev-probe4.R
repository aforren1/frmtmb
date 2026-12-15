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
nanfit <- function(lbl, r) {
  f <- r$value
  if (inherits(f, "error")) { cat(lbl, "ERROR\n"); return(invisible()) }
  ftw <- cap(fitted(f))
  ft <- ftw$value
  se <- if (length(dim(ft)) == 3L) ft[, "Est.Error", ] else ft[, "Est.Error"]
  cat(lbl, ":", f$cert$level, "| fitted NaN", sum(!is.finite(se)), "of",
      length(se), "|", wcls(ftw$w), "\n")
  if (length(dim(ft)) == 3L) print(apply(se, 2, function(s) sum(!is.finite(s))))
}
cat("\n== Q1. ordbeta no exact 1 (kappa runs off) ==\n")
set.seed(3)
x <- rnorm(200)
y <- stats::plogis(0.3 + 0.5 * x + rnorm(200, 0, 0.8))
y[1:20] <- 0
nanfit("no1", cap(frm(y ~ x, data = data.frame(y = y, x = x),
                      family = ordbeta())))
cat("\n== Q2. thres acat, sum_to_zero, probit; 20 draws each ==\n")
for (fx in c("thres_acat", "thres_sum_to_zero", "thres_probit")) {
  cnt <- character(0)
  for (k in 0:19) {
    f <- cap(runoff_fixtures[[fx]](k))$value
    ft <- cap(fitted(f))$value
    cnt <- c(cnt, paste(apply(ft[, "Est.Error", ], 2,
                              function(s) sum(!is.finite(s))), collapse = "/"))
  }
  cat(fx, "NaN per category over draws:\n"); print(table(cnt))
}
cat("PROBE DONE\n")

# sum_to_zero thresholds above the highest category taken: which
# internal parameters run off
args <- commandArgs(TRUE)
arm <- if (length(args)) args[[1]] else "before"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
options(width = 160)
set.seed(41)
x <- rnorm(250)
y <- cut(1.2 * x + rlogis(250), c(-Inf, -1, 1, Inf), labels = FALSE)
d <- data.frame(y = y, x = x)
one <- function(fam, nth) {
  w <- character()
  fit <- withCallingHandlers(
    frm(stats::as.formula(paste0("y | thres(", nth, ") ~ x")), data = d,
        family = fam),
    warning = function(c) {
      w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
    }, message = function(c) invokeRestart("muffleMessage"))
  cat("\n==", fam$family, fam$threshold %||% "", "thres(", nth, ") code",
      fit$opt$convergence, "level", fit$cert$level, "\n")
  cat(substr(w, 1, 150), sep = "\n")
  V <- frmtmb:::sdr_of(fit)$cov.fixed
  print(rbind(est = fit$opt$par, se = sqrt(diag(V))))
  print(round(cov2cor(V), 3))
  invisible(fit)
}
for (nth in 3:4) {
  one(cumulative(threshold = "sum_to_zero"), nth)
  one(acat(threshold = "sum_to_zero"), nth)
  one(sratio(threshold = "sum_to_zero"), nth)
}
# the guard-absent case for the s2z gap: four categories taken
y4 <- cut(1.2 * x + rlogis(250), c(-Inf, -1.5, 0, 1.5, Inf), labels = FALSE)
d <- data.frame(y = y4, x = x)
one(cumulative(threshold = "sum_to_zero"), 3)

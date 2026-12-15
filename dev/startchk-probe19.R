# Lane startchk probe 19: frmtmb.sample's test-mo-simplex-draws, "as_tmbstan()
# leaves a MAP fit's priored simplex out": its MAP fit of ls ~ mo(income)
# under dirichlet(c(2, 2, 2)) is moved with reach 1. The first fit
# (starts = 0) against the default, with each one's conditions, code,
# gradient and simplex.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe19.R
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
set.seed(1234)
lev <- c("below_20", "20_to_40", "40_to_100", "greater_100")
income <- factor(sample(lev, 100, TRUE), levels = lev, ordered = TRUE)
d <- data.frame(income = income, ls = c(30, 60, 70, 75)[income] + rnorm(100, sd = 7))
pr <- set_prior("dirichlet(c(2, 2, 2))", class = "simo", coef = "moincome1")
show <- function(tag, ctl) {
  cnd <- character(0)
  fit <- withCallingHandlers(frm(ls ~ mo(income), data = d, prior = pr, control = ctl),
    warning = function(w) { cnd <<- c(cnd, paste("W:", substr(conditionMessage(w), 1, 160)))
                            invokeRestart("muffleWarning") },
    message = function(m) { cnd <<- c(cnd, paste("M:", substr(conditionMessage(m), 1, 160)))
                            invokeRestart("muffleMessage") })
  e <- fit$cert$evidence$starts
  cat(sprintf("%s: objective %.6f code %s maxgrad %.3g level %s\n", tag, fit$opt$objective,
              fit$opt$convergence, tryCatch(max(abs(fit$obj$gr(fit$opt$par))), error = function(e) NA), fit$cert$level))
  cat("  par:", paste(names(fit$opt$par), signif(fit$opt$par, 5), collapse = "; "), "\n")
  if (!is.null(e)) cat(sprintf("  starts: moved %s gain %.6g reach %s refit %s tape %s; ends %s\n",
                               e$moved, e$gain, e$reach, e$refit, e$tape,
                               paste(signif(e$runs[, "value"] - e$value, 4), collapse = ",")))
  for (x in cnd) cat("  ", x, "\n")
  fit
}
f0 <- show("starts = 0", frmtmb_control(starts = 0))
f1 <- show("default", frmtmb_control())
cat("PROBE19 DONE\n")

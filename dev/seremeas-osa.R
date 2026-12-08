# Lane seremeas: the bernoulli ar(t, g, cov = TRUE) fit of
# test-osa-cdf.R ("bernoulli residuals are calibrated under group-level
# terms", seed 1): its warnings, lost reasons and SEs, and on the lane
# what se_axis_remeasure() changes.
#   Rscript dev/seremeas-osa.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
ns <- asNamespace("frmtmb")
orig <- get("se_axis_remeasure", ns)
wrap <- function(fit, H, E) {
  r <- orig(fit, H, E)
  if (!is.null(r)) {
    cat("REMEASURE changed rows", attr(r$H, "remeasured"), "\n")
    cat("H before:\n"); print(signif(H, 4))
    cat("E before:\n"); print(signif(E, 3))
    cat("H after:\n"); print(signif(r$H, 4))
  }
  r
}
unlockBinding("se_axis_remeasure", ns)
assign("se_axis_remeasure", wrap, envir = ns)
lockBinding("se_axis_remeasure", ns)
set.seed(1)
d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, each = 10)))
d$t <- rep(1:10, 20)
d$bin <- stats::rbinom(200, 1, stats::plogis(0.2 + 0.4 * d$x +
                                               stats::rnorm(20, 0, 0.6)[d$g]))
fit <- withCallingHandlers(
  frm(bin ~ x + ar(t, g, cov = TRUE), family = bernoulli(), data = d),
  warning = function(w) {
    cat("FIT W:", substr(conditionMessage(w), 1, 300), "\n")
    invokeRestart("muffleWarning")
  }, message = function(m) {
    cat("FIT M:", substr(conditionMessage(m), 1, 200), "\n")
    invokeRestart("muffleMessage")
  })
s <- frmtmb:::sdr_of(fit)
cat("code", fit$opt$convergence, "par", format(fit$opt$par, digits = 5), "\n")
cat("lost [", paste(names(s$se_lost), s$se_lost), "]\n")
print(signif(sqrt(diag(s$cov.fixed)), 4))

# Review of lane seremeas: se_boundary_names() now calls a log sd lost
# "nonfinite" a boundary (sd at zero) when the objective is level over a
# step back up. The guard-absent direction: a group sd that runs UP (each
# group all 0 or all 1), where a nonfinite row is not an sd at zero.
#   Rscript dev/reviews/seremeas-rv-7.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")), "arm", arm, "\n")
cap <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, conditionMessage(x))
    invokeRestart("muffleMessage")
  })
  list(value = v, warnings = w, messages = m)
}
show <- function(label, r) {
  fit <- r$value
  s <- frmtmb:::sdr_of(fit)
  cat(" FIT", label, "code", fit$opt$convergence, "par", sprintf("%.5g", fit$opt$par), "\n")
  for (w in unique(r$warnings)) cat("     W:", substr(gsub("\n", " ", w), 1, 150), "\n")
  for (m in unique(r$messages)) cat("     M:", substr(gsub("\n", " ", m), 1, 150), "\n")
  cat("   lost [", paste(names(s$se_lost), s$se_lost), "]\n")
  cat("   outer SE", sprintf("%.5g", sqrt(diag(s$cov.fixed))), "\n")
  set.seed(9)
  pr <- cap(predict(fit, newdata = fit$data[1:4, ], ndraws = 200))
  cat("   predict Est.Error", sprintf("%.4g", pr$value[, "Est.Error"]), "\n")
  for (w in unique(pr$warnings)) cat("     predict W:", substr(gsub("\n", " ", w), 1, 150), "\n")
}
for (s in 1:3) {
  set.seed(s)
  g <- factor(rep(1:20, each = 8))
  x <- stats::rnorm(160)
  yb <- as.integer(rep(stats::rbinom(20, 1, 0.5), each = 8))
  show(paste("bernoulli groups all 0 or all 1, seed", s),
       cap(frm(y ~ x + (1 | g), family = bernoulli(), data = data.frame(y = yb, x, g))))
  yp <- stats::rpois(160, exp(1 + rep(stats::rnorm(20, 0, 1), each = 8)))
  yp[as.integer(g) <= 6] <- 0L
  show(paste("poisson six groups all zero, seed", s),
       cap(frm(y ~ x + (1 | g), family = poisson(), data = data.frame(y = yp, x, g))))
}
cat("DONE\n")

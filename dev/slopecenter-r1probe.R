# Lane slopecenter, fix round 2, R1: where the joint precision of a fit
# with a centered block comes from when centered_joint() is switched
# off in the session, and whether joint_lossy_warn() is reached.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
swap <- function(name, value) {
  unlockBinding(name, ns); assign(name, value, envir = ns)
  lockBinding(name, ns)
}
swap("centered_joint", function(...) NULL)
trace("joint_lossy_warn", quote(print(vapply(sys.calls(), function(z)
        substr(paste(deparse(z[[1]]), collapse = ""), 1, 40), ""))),
      where = ns, print = FALSE)
trace("autoscale_sdreport", quote(cat("autoscale_sdreport jp =", jp, "\n")),
      where = ns, print = FALSE)
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
d <- year_data(12, 0.1)
f <- frm(y ~ x + (1 + x | g), data = d)
cat("prefit_point:", !is.null(f$opt$prefit_point), "\n")
s <- ns$sdr_of(f)
cat("jointPrecision in sdr:", !is.null(s$jointPrecision), "\n")
x <- withCallingHandlers(fitted(f), warning = function(w) {
  cat("WARNING:", class(w)[1], substr(conditionMessage(w), 1, 80), "\n")
  invokeRestart("muffleWarning")
})
fp <- withCallingHandlers(
  frm(y ~ x + (1 + x | g), data = d,
      prior = set_prior("normal(0, 1000)", class = "b")),
  warning = function(w) {
    cat("WARNING fit:", class(w)[1], substr(conditionMessage(w), 1, 80), "\n")
    invokeRestart("muffleWarning")
  })
cat("prior fit, outer_re_basis:", !is.null(ns$outer_re_basis(fp)), "\n")
x <- withCallingHandlers(fitted(fp), warning = function(w) {
  cat("WARNING:", class(w)[1], substr(conditionMessage(w), 1, 80), "\n")
  invokeRestart("muffleWarning")
})

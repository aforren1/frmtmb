# Review 4 recheck, item 5: the xbeta fit of test-xbeta-zibb-hurdle-cum.R
# line 454 (phi 1e4 and 2e4, seed 4200), on the library given; mode
# "before" loads the tree's pre-review-4 R files (r4/before/R) into the
# namespace first.
#   Rscript dev/rel089-flatfix/review/probe18.R <lib> <now|before>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", a[1], format(packageVersion("frmtmb")), "mode", a[2], "| BLAS:", extSoftVersion()[["BLAS"]], "\n")
if (identical(a[2], "before")) {
  e <- new.env(parent = ns)
  for (f in list.files("dev/rel089-flatfix/r4/before/R", full.names = TRUE)) sys.source(f, envir = e)
  n <- 0L
  for (nm in ls(e)) if (is.function(e[[nm]]) && exists(nm, envir = ns, inherits = FALSE)) {
    assignInNamespace(nm, e[[nm]], ns); n <- n + 1L
  }
  cat("replaced", n, "functions\n")
}
for (phi in c(1e4, 2e4)) {
  set.seed(4200)
  z <- stats::rbeta(1000, 0.047 * phi, 0.953 * phi)
  d <- data.frame(y = pmin(pmax(1.1 * z - 0.05, 0), 1))
  w <- character(0)
  fit <- withCallingHandlers(frm(y ~ 1, family = xbeta(), data = d),
    warning = function(x) { w <<- c(w, substr(conditionMessage(x), 1, 110)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  cat(sprintf("phi %g: code %s (%s) logLik %.10f evals %s level %s\n", phi, fit$opt$convergence, fit$opt$message,
              as.numeric(logLik(fit)), paste(fit$opt$evals, collapse = ","), fit$cert$level))
  cat("  par:", paste(names(fit$opt$par), sprintf("%.10g", fit$opt$par), collapse = " "), "\n")
  for (x in w) cat("  WARN:", x, "\n")
}
cat("PROBE18 DONE\n")

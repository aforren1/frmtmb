# gp(x, by = g, scale = FALSE) where one level's x has one value (the
# backlog's reproducer), with the calls at the stop
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(1)
d <- data.frame(x = c(runif(30, 0, 10), 5, 5, 5),
                g = factor(c(rep(c("a", "b"), 15), "c", "c", "c")))
d$y <- sin(d$x) + 0.05 * rnorm(nrow(d))
r <- tryCatch(
  withCallingHandlers(frm(bf(y ~ g + gp(x, by = g, scale = FALSE)), data = d),
    warning = function(w) {
      cat("WARNING:", conditionMessage(w), "\n")
      invokeRestart("muffleWarning")
    },
    error = function(e) {
      cat("CALLS:\n")
      for (cl in utils::tail(sys.calls(), 14)) {
        cat("  ", substr(deparse1(cl), 1, 140), "\n")
      }
    }),
  error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    NULL
  })
if (!is.null(r)) {
  cat("fit ok; logLik", format(as.numeric(logLik(r)), digits = 12), "\n")
}
cat("DONE\n")

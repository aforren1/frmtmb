# The warnings of test-optim-ctrl.R's iter.max = 1 fit, over 20 ulp
# perturbations of x. Usage: Rscript misc-optim-warn.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
lib <- if (length(a) > 1) a[2] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(a[1])
set.seed(2)
d0 <- data.frame(x = stats::rnorm(80))
d0$y <- stats::rpois(80, exp(0.3 + 0.4 * d0$x))
for (k in 0:19) {
  d <- d0
  d$x <- d$x * (1 + 2e-15 * k)
  ws <- character()
  withCallingHandlers(
    frm(bf(y ~ x), family = poisson(), data = d,
        control = frmtmb_control(optimizer = "optim",
                                 optCtrl = list(iter.max = 1))),
    warning = function(w) {
      ws <<- c(ws, substr(conditionMessage(w), 1, 60))
      invokeRestart("muffleWarning")
    })
  cat(k, length(ws), paste(ws, collapse = " || "), "\n")
}
sink()

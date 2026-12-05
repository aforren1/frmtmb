# mixture(refcat = NA) on a two-component gaussian mixture with
# theta1 ~ x and theta2 ~ x, against the reference-category fit of the
# same model (theta2 ~ x): logLik, mixing proportions and predictions
# must agree; the theta coefficients sit on a flat direction.
# Usage: Rscript misc-refcat-probe.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
set.seed(1450)
n <- 400
x <- rnorm(n)
cls <- rbinom(n, 1, plogis(-0.3 + 0.8 * x))
d <- data.frame(x = x, y = ifelse(cls == 1, rnorm(n, 4, 1), rnorm(n, 0, 1)))
ws <- character()
catch <- function(expr) withCallingHandlers(expr, warning = function(w) {
  ws <<- c(ws, conditionMessage(w))
  invokeRestart("muffleWarning")
})
r <- tryCatch(catch(frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                        family = mixture(gaussian(), gaussian(),
                                         refcat = NA), data = d)),
              error = function(e) {
                cat("ERROR:", conditionMessage(e), "\n")
                NULL
              })
cat("warnings of the refcat = NA fit:\n")
for (w in ws) cat(" -", w, "\n")
if (!is.null(r)) {
  ws <- character()
  f0 <- catch(frm(bf(y ~ 1, theta2 ~ x),
                  family = mixture(gaussian(), gaussian()), data = d))
  cat("warnings of the reference fit:", length(ws), "\n")
  cat("fixef rownames:", rownames(fixef(r)), "\n")
  print(fixef(r))
  cat("logLik NA", format(as.numeric(logLik(r)), digits = 12),
      " ref", format(as.numeric(logLik(f0)), digits = 12), "\n")
  p_na <- mixture_probs(r)
  p_0 <- mixture_probs(f0)
  cat("mixture_probs max abs", format(max(abs(p_na - p_0)), digits = 3), "\n")
  e_na <- fitted(r)[, "Estimate"]
  e_0 <- fitted(f0)[, "Estimate"]
  cat("fitted max rel", format(max(abs(e_na - e_0)) / max(abs(e_0)),
                               digits = 3), "\n")
  th1 <- fitted(r, dpar = "theta1")[, "Estimate"]
  cat("theta1 weight, refcat NA vs ref fit, max abs:",
      format(max(abs(th1 - (1 - fitted(f0, dpar = "theta2")[, "Estimate"]))),
             digits = 3), "\n")
  b <- fixef(r)[, "Estimate"]
  b0 <- fixef(f0)[, "Estimate"]
  cat("theta2 - theta1 (NA fit):",
      b[["theta2_Intercept"]] - b[["theta1_Intercept"]],
      b[["theta2_x"]] - b[["theta1_x"]], " ref fit theta2:",
      b0[["theta2_Intercept"]], b0[["theta2_x"]], "\n")
  print(summary(r))
}
sink()

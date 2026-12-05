# refcat = NA without a prior, after the fix: which outputs still warn.
# Usage: Rscript misc-wse-predict.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
set.seed(1450)
n <- 400
x <- rnorm(n)
cls <- rbinom(n, 1, plogis(-0.3 + 0.8 * x))
d <- data.frame(x = x, y = ifelse(cls == 1, rnorm(n, 4, 1), rnorm(n, 0, 1)))
w <- function(lab, expr) {
  ws <- character()
  r <- withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, substr(conditionMessage(w), 1, 120))
    invokeRestart("muffleWarning")
  })
  cat(lab, ":", length(ws), "warning(s)\n")
  for (m in ws) cat("   ", m, "\n")
  r
}
f <- w("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                  family = mixture(gaussian(), gaussian(), refcat = NA),
                  data = d))
f0 <- frm(bf(y ~ 1, theta2 ~ x), family = mixture(gaussian(), gaussian()),
          data = d)
a1 <- w("fitted(dpar = theta1) in sample", fitted(f, dpar = "theta1"))
r1 <- fitted(f0, dpar = "theta2")
cat("in-sample SE ratio to reference, range:",
    format(range(a1[, "Est.Error"] / r1[, "Est.Error"]), digits = 7), "\n")
invisible(w("fitted()", fitted(f)))
set.seed(1)
invisible(w("predict()", predict(f, newdata = data.frame(x = c(-1, 0, 1)))))
invisible(w("frm_linpred(theta1, response, se.fit)",
            frm_linpred(f, dpar = "theta1", type = "response", se.fit = TRUE)))
sink()

# mixture(refcat = NA): which calls warn, and does a prior on the shared
# theta coefficients remove the flat direction? Usage:
# Rscript misc-refcat-probe2.R <out> [lib]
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
    ws <<- c(ws, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  cat(lab, ": ", length(ws), " warning(s)\n", sep = "")
  for (m in ws) cat("   ", substr(m, 1, 160), "\n")
  r
}
mixna <- mixture(gaussian(), gaussian(), refcat = NA)
print(mixna)
f <- w("fit", frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixna,
                  data = d))
invisible(w("fitted()", fitted(f)))
invisible(w("fitted(dpar = theta1)", fitted(f, dpar = "theta1")))
invisible(w("predict()", predict(f)))
invisible(w("mixture_probs()", mixture_probs(f)))
invisible(w("logLik()", logLik(f)))
invisible(w("frm_linpred(theta2, response)",
            frm_linpred(f, dpar = "theta2", type = "response")))
pr <- c(set_prior("normal(0, 1)", class = "Intercept", dpar = "theta1"),
        set_prior("normal(0, 1)", class = "Intercept", dpar = "theta2"),
        set_prior("normal(0, 1)", class = "b", dpar = "theta1"),
        set_prior("normal(0, 1)", class = "b", dpar = "theta2"))
fp <- w("fit with priors on every theta coefficient",
        frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixna, data = d,
            prior = pr))
print(fixef(fp))
invisible(w("fitted() with priors", fitted(fp)))
pr1 <- c(set_prior("normal(0, 1)", class = "Intercept", dpar = "theta1"),
         set_prior("normal(0, 1)", class = "b", dpar = "theta1"))
fp1 <- w("fit with priors on theta1 only",
         frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixna, data = d,
             prior = pr1))
print(fixef(fp1))
fn <- w("refcat = NA, no theta formula",
        frm(bf(y ~ 1), family = mixna, data = d))
f0 <- frm(bf(y ~ 1), family = mixture(gaussian(), gaussian()), data = d)
cat("no-formula logLik identical:", identical(as.numeric(logLik(fn)),
                                               as.numeric(logLik(f0))), "\n")
sink()

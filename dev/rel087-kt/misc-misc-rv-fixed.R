# Review of lane misc: fixed mixing proportions with and without refcat = NA,
# and the SE of a predicted weight over 20 ulp draws under a weak prior.
# Usage: Rscript misc-rv-fixed.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "brms", as.character(packageVersion("brms")), "\n")
show <- function(lab, expr) {
  r <- tryCatch(expr, error = function(e) paste("ERROR:", substr(conditionMessage(e), 1, 300)))
  cat(lab, ":", if (is.numeric(r)) format(r, digits = 12) else r, "\n")
}
set.seed(1450)
n <- 400
x <- rnorm(n)
cls <- rbinom(n, 1, plogis(-0.3 + 0.8 * x))
d <- data.frame(x = x, y = ifelse(cls == 1, rnorm(n, 4, 1), rnorm(n, 0, 1)))
show("fixed theta1 = 0.3, theta2 = 0.7, default", as.numeric(logLik(frm(bf(y ~ 1, theta1 = 0.3, theta2 = 0.7), family = mixture(gaussian(), gaussian()), data = d))))
show("fixed theta1 = 0.3, theta2 = 0.7, refcat NA", as.numeric(logLik(frm(bf(y ~ 1, theta1 = 0.3, theta2 = 0.7), family = mixture(gaussian(), gaussian(), refcat = NA), data = d))))
show("fixed theta1 = 0.3 only, default", as.numeric(logLik(frm(bf(y ~ 1, theta1 = 0.3), family = mixture(gaussian(), gaussian()), data = d))))

cat("\n== ulp draws: SE of fitted(dpar = 'theta1') under normal(0, 5) priors vs full delta method\n")
pr <- c(set_prior("normal(0, 5)", class = "Intercept", dpar = "theta1"),
        set_prior("normal(0, 5)", class = "Intercept", dpar = "theta2"),
        set_prior("normal(0, 5)", class = "b", dpar = "theta1"),
        set_prior("normal(0, 5)", class = "b", dpar = "theta2"))
nd <- data.frame(x = c(-1, 0, 1))
nm <- c("theta1_Intercept", "theta1_x", "theta2_Intercept", "theta2_x")
rat <- numeric(0); nwarn <- 0L; maxse <- 0
for (k in 0:19) {
  dk <- d
  dk$y <- d$y * (1 + 2e-15 * k)
  w <- 0L
  fp <- withCallingHandlers(frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                                family = mixture(gaussian(), gaussian(), refcat = NA),
                                data = dk, prior = pr),
                            warning = function(w_) { w <<- w + 1L; invokeRestart("muffleWarning") })
  fx <- withCallingHandlers(fitted(fp, dpar = "theta1", newdata = nd),
                            warning = function(w_) { w <<- w + 1L; invokeRestart("muffleWarning") })
  nwarn <- nwarn + w
  V <- vcov(fp)
  b <- fixef(fp)[nm, "Estimate"]
  p1 <- 1 / (1 + exp((b[3] + b[4] * nd$x) - (b[1] + b[2] * nd$x)))
  g <- p1 * (1 - p1)
  G <- cbind(g, g * nd$x, -g, -g * nd$x)
  se <- sqrt(rowSums((G %*% V[nm, nm]) * G))
  rat <- c(rat, fx[, "Est.Error"] / se)
  maxse <- max(maxse, fx[, "Est.Error"])
}
cat("draws 20, warnings", nwarn, " ratio frmtmb/full min", format(min(rat), digits = 4),
    "max", format(max(rat), digits = 4), " largest reported SE of a probability", format(maxse, digits = 4), "\n")
cat("DONE\n")
sink()

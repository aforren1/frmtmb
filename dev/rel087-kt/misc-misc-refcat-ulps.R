# test-mixture-refcat-na.R's assertions over 20 ulp perturbations of y
# (y * (1 + 2e-15 k), k = 0..19): one warning naming the four theta
# coefficients, logLik and weights against the reference fit, and the
# prior fit silent. Usage: Rscript misc-refcat-ulps.R <out> [lib]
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
x <- stats::rnorm(n)
cls <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.8 * x))
d0 <- data.frame(x = x, y = ifelse(cls == 1, stats::rnorm(n, 4, 1),
                                   stats::rnorm(n, 0, 1)))
nms <- c("theta1_(Intercept)", "theta1_x", "theta2_(Intercept)", "theta2_x")
mixna <- mixture(gaussian(), gaussian(), refcat = NA)
pr <- c(set_prior("normal(0, 1)", class = "Intercept", dpar = "theta1"),
        set_prior("normal(0, 1)", class = "b", dpar = "theta1"))
for (k in 0:19) {
  d <- d0
  d$y <- d$y * (1 + 2e-15 * k)
  msg <- character()
  f <- withCallingHandlers(
    frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixna, data = d),
    warning = function(w) {
      msg <<- c(msg, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  f0 <- frm(bf(y ~ 1, theta2 ~ x), family = mixture(gaussian(), gaussian()),
            data = d)
  ll <- as.numeric(logLik(f))
  b <- fixef(f)[, "Estimate"]
  r0 <- fixef(f0)
  dse <- max(vapply(c("Intercept", "x"), function(cf) {
    nm <- paste0("theta2_", cf)
    abs(b[[nm]] - b[[paste0("theta1_", cf)]] - r0[nm, "Estimate"]) /
      r0[nm, "Est.Error"]
  }, 0))
  p <- mixture_probs(f)
  p0 <- mixture_probs(f0)
  mp <- 0
  fp <- withCallingHandlers(
    frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x), family = mixna, data = d,
        prior = pr),
    warning = function(w) {
      mp <<- mp + 1
      invokeRestart("muffleWarning")
    })
  cat(sprintf(paste("k %2d warnings %d names %s | logLik rel %.2e | dtheta/SE",
                    "%.2e | probs/sd %.2e | prior fit warnings %d, SE finite",
                    "%s\n"),
              k, length(msg),
              all(vapply(nms, function(z) any(grepl(z, msg, fixed = TRUE)),
                         NA)),
              abs(ll - as.numeric(logLik(f0))) / abs(ll), dse,
              max(abs(p - p0)) / stats::sd(p0[, 2]), mp,
              all(is.finite(fixef(fp)[, "Est.Error"]))))
}
sink()

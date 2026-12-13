# Review of the defect fixes, B: what vcov(), fixef() and summary() show
# for the mixture's lost thresholds (tau_raw2_3, tau_raw3_1) and the
# step-function component, on the library given (0.88.0 or the build).
#   Rscript dev/rel089-flatfix/review/probe15.R <lib>
lib <- commandArgs(TRUE)[1]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "| BLAS:", extSoftVersion()[["BLAS"]], "\n")
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
               rlogis(n), runif(n), runif(n, 0.5, 2)))
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
w <- character(0)
fit <- withCallingHandlers(frm(bf(y ~ x), family = mixture(cumulative("probit"), sratio("cloglog"), acat()), data = d),
  warning = function(x) { w <<- c(w, substr(conditionMessage(x), 1, 120)); invokeRestart("muffleWarning") },
  message = function(m) invokeRestart("muffleMessage"))
cat("fit warnings:\n"); for (x in w) cat("  ", x, "\n")
cat("estimates (outer):\n"); print(signif(fit$opt$par, 5))
vv <- withCallingHandlers(vcov(fit), warning = function(x) { cat("  vcov WARN:", substr(conditionMessage(x), 1, 150), "\n"); invokeRestart("muffleWarning") })
cat("vcov() SE:\n"); print(signif(sqrt(diag(vv)), 5))
fe <- suppressWarnings(fixef(fit))
cat("fixef():\n"); print(signif(fe, 5))
s <- suppressWarnings(summary(fit))
cat("summary fixed:\n"); print(signif(s$fixed[, 1:4], 5))
ci <- tryCatch(suppressWarnings(confint(fit)), error = function(e) conditionMessage(e))
cat("confint():\n"); print(ci)
cat("PROBE15 DONE\n")

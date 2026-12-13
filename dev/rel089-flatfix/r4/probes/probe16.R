# Review of the defect fixes, B: the reading of the mixture with only
# component 1 (the step function) and the two lost thresholds held, so
# that the placed thresholds of components 2 and 3 stay in.
#   Rscript dev/rel089-flatfix/review/probe16.R
.libPaths(c(Sys.getenv("PROBE_LIB", "C:/Users/adf44/source/r/rellib-r30"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("BLAS:", extSoftVersion()[["BLAS"]], "\n")
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
               rlogis(n), runif(n), runif(n, 0.5, 2)))
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
fit <- suppressWarnings(suppressMessages(frm(bf(y ~ x), family = mixture(cumulative("probit"), sratio("cloglog"), acat()), data = d)))
lab <- ns$cert_flat_names(fit); on <- ns$outer_par_names(fit)
H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
held <- c(grep("^mu1_|mu1_Intercept", lab), match(c("tau_raw2_3", "tau_raw3_1"), on))
free <- setdiff(seq_along(on), held)
rd <- ns$cert_flat_read(H[free, free, drop = FALSE])
cat(sprintf("component 1 + SE lost held: ratio %.3g flat %s over %s\n", rd$ratio, rd$flat, paste(lab[free], collapse = ", ")))

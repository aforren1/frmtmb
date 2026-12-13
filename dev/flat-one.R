# Lane flat: why the one-parameter test errors.
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(5)
d0 <- data.frame(y = stats::rpois(50, 3) + 0)
fit <- tryCatch(frm(y ~ 1, data = d0, family = poisson()), error = function(e) e)
print(fit$message)
print(class(fit))
d0$y <- d0$y * (1 + 2e-15)
fit <- tryCatch(frm(y ~ 1, data = d0, family = poisson()), error = function(e) e)
print(conditionMessage(fit))
fit <- frm(y ~ 1, data = data.frame(y = stats::rpois(50, 3)), family = poisson())
print(fit$opt$par)
str(asNamespace("frmtmb")$cert_flat_check(fit))

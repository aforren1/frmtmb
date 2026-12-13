# Is fit$cert on 0.88.0 a partial match of another element?
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(1)
d <- data.frame(y = rnorm(50), x = rnorm(50))
fit <- frm(y ~ x, data = d)
cat("names with cert:", grep("^cert", names(fit), value = TRUE), "\n")
cat("class of fit:", class(fit), "| typeof:", typeof(fit), "\n")
cat("fit$cert class:", class(fit$cert), "\n")

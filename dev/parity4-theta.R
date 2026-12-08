# summary() of a two-component gaussian mixture: theta's row, against
# vcov(full = TRUE) and fitted(dpar = "theta1"). Seed 3, 160 rows.
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(3)
n <- 160
k <- stats::runif(n) < 0.4
d <- data.frame(y = ifelse(k, stats::rnorm(n, -2, 1), stats::rnorm(n, 2, 1)))
fit <- frm(bf(y ~ 1), family = mixture(gaussian(), gaussian()), data = d)
s <- summary(fit)
print(s$spec_pars)
print(names(fit$estimates))
V <- vcov(fit, full = TRUE)
print(rownames(V))
th <- grep("theta", rownames(V))
cat("theta rows:", rownames(V)[th], "se", sqrt(diag(V)[th]), "\n")
ft <- fitted(fit, dpar = "theta1")
print(utils::head(ft, 2))
cat("DONE\n")

# update(fit, bf(y ~ x2)) on a fit with a sigma formula: does the stored
# sigma formula survive, as brms 2.24.0 pools it?
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(1)
d <- data.frame(x = rnorm(100), x2 = rnorm(100), zz = rnorm(100))
d$y <- rnorm(100, 1 + d$x, exp(0.3 * d$zz))
fit <- frm(bf(y ~ x, sigma ~ zz), family = gaussian(), data = d)
u1 <- update(fit, bf(y ~ x2))
cat("bf(y ~ x2):", rownames(fixef(u1)), "\n")
u2 <- update(fit, y ~ x2)
cat("y ~ x2:", rownames(fixef(u2)), "\n")
u3 <- update(fit, formula. = bf(y ~ x2))
cat("formula. = bf(y ~ x2):", rownames(fixef(u3)), "\n")
u4 <- update(fit, bf(y ~ x2), newdata = d)
cat("bf(y ~ x2) + newdata:", rownames(fixef(u4)), "\n")
cat("DONE\n")

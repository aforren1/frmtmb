# the triage's own spelling of update(fit, bf(y ~ x2)): default family,
# formula() and names(coef()) of the update
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(3)
n <- 160
z <- rbinom(n, 1, 0.4)
d <- data.frame(y = ifelse(z == 1, rnorm(n, 3), rnorm(n, 0)), x = rnorm(n),
                w = rnorm(n), x2 = rnorm(n), zz = rnorm(n))
f0 <- frm(bf(y ~ x, sigma ~ zz), data = d)
f1 <- update(f0, bf(y ~ x2))
print(formula(f1))
print(names(coef(f1)))
print(rownames(fixef(f1)))
str(coef(f1), max.level = 1)
cat("DONE\n")

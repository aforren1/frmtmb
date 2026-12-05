# Lane ordbeta, probe 6: what eval_dpars() holds for a mixture of two
# ordered betas, and what residuals(type = "pearson") returns.
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(309)
n <- 400
x <- rnorm(n)
mu <- plogis(0.2 + 0.7 * x)
m <- qlogis(mu)
v <- runif(n)
y <- ifelse(v < plogis(-2 - m), 0, ifelse(v >= plogis(1.5 - m), 1,
            rbeta(n, mu * 6, (1 - mu) * 6)))
dd <- data.frame(y = y, x = x)
fit <- frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = dd)
dp <- frmtmb:::eval_dpars(fit)[[1L]]
str(dp)
r <- residuals(fit, type = "pearson")
str(r)
f1 <- frm(bf(y ~ x), family = ordbeta(), data = dd)
str(residuals(f1, type = "pearson"))
cat("DONE\n")

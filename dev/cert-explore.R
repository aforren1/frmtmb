.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(frmtmb)
set.seed(1)
d <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
d$y <- rnorm(60, 1 + d$x)
fit <- frm(y ~ x + (1 + x | g), data = d)
bk <- fit$frame$re_blocks[[1]]
str(bk[setdiff(names(bk), c("Z", "levels"))], max.level = 1, give.attr = FALSE)
str(bk$components, max.level = 2)
lp <- fit$frame$linpreds[[1]]
print(names(lp))
print(names(fit$spec$responses[[1]]))
print(names(fit$spec$responses[[1]]$family))
print(fit$spec$responses[[1]]$family$link)
print(class(fit$spec$responses[[1]]$family$link))
print(names(fit$frame))
print(ls(fit$cache))

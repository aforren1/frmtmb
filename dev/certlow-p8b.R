# Lane certlow item 8: why a cumulative logit fit reads tier T2 (debug).
source("dev/certlow-head.R")
set.seed(1)
n <- 300
d <- data.frame(x = stats::rnorm(n))
d$y <- as.integer(cut(0.5 * d$x + stats::rlogis(n), c(-Inf, -1, 0, 1, Inf)))
fit <- frm(y ~ x, data = d, family = cumulative())
fam <- fit$spec$responses[[1]]$family
cat("family tier", ns$cert_family_tier(fam), " pkg", attr(fam, "frmtmb_package"),
    " name", fam$family, " links", names(fam$links), "\n")
for (lp in fit$frame$linpreds) cat("lp dpar", lp$dpar, " const", !is.null(lp$constant), " ncolX", NCOL(lp$X), " smooths", length(lp$smooths), "\n")
cat("REML", isTRUE(fit$REML), " blocks", length(fit$frame$re_blocks), " autocor", length(fit$frame$autocor), " me", length(fit$frame$me$terms), " mi", length(fit$frame$mi_map), "\n")
cat("tier", ns$cert_tier(fit), "\n")
fit2 <- frm(y ~ x, data = d, family = cumulative(),
            prior = c(set_prior("normal(0, 5)", class = "Intercept", coef = "1"),
                      set_prior("normal(0, 2)", class = "Intercept", coef = "2")))
str(unclass(fit2$prior)[[1]], max.level = 1)

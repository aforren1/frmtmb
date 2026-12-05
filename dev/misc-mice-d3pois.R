# Poisson D3 of the test-pooled-anova.R case written out by hand
# (Meng and Rubin 1992 at the pooled coefficients), against mice::D3()
# of the mice on the path. Usage: Rscript misc-mice-d3pois.R <arm> <out>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
out <- a[2]
.libPaths(c(if (arm == "320") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
sink(out)
cat("mice", as.character(packageVersion("mice")), "\n")
set.seed(9)
n <- 200
dp <- data.frame(x = rnorm(n), z = rnorm(n))
dp$y <- rpois(n, exp(0.3 + 0.4 * dp$x + 0.2 * dp$z))
dp$x[runif(n) < 0.2] <- NA
imp <- mice::mice(dp, m = 8, seed = 3, printFlag = FALSE)
cmp <- mice::complete(imp, "all")
g1 <- with(imp, glm(y ~ x + z, family = poisson,
                    control = glm.control(epsilon = 1e-14, maxit = 100)))
g0 <- with(imp, glm(y ~ x, family = poisson,
                    control = glm.control(epsilon = 1e-14, maxit = 100)))
dev_pooled <- function(fits, form) {
  b <- rowMeans(sapply(fits, coef))
  vapply(seq_along(cmp), function(i) {
    X <- model.matrix(form, cmp[[i]])
    -2 * sum(dpois(cmp[[i]]$y, exp(drop(X %*% b)), log = TRUE))
  }, 0)
}
m <- 8
k <- 1
devM <- mean(-2 * sapply(g0$analyses, logLik) + 2 * sapply(g1$analyses, logLik))
devL <- mean(dev_pooled(g0$analyses, ~ x) - dev_pooled(g1$analyses, ~ x + z))
r <- (m + 1) / (k * (m - 1)) * (devM - devL)
cat(sprintf("hand: stat %.10g riv %.10g\n", devL / (k * (1 + r)), r))
d3 <- mice::D3(g1, g0)
cat("mice: ", format(as.numeric(d3$result), digits = 10), "\n")
cat("mice dev.L (dev0.L - dev1.L) mean:",
    mean(d3$deviances$dev0.L - d3$deviances$dev1.L), " hand:", devL, "\n")
sink()

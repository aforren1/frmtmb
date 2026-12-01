# Reviewer, fix round 2: is the contrast section's "0.52 away" still true on gratia 0.12.1?
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressMessages({library(mgcv); library(gratia)})
cat("lib: gratia", as.character(packageVersion("gratia")), "\n")
set.seed(3); n <- 400
d <- data.frame(x = sort(runif(n)), fac = factor(rep(c("A", "B"), length.out = n)))
d$y <- ifelse(d$fac == "A", 2 * sin(pi * d$x), 1.4 * sin(pi * d$x + 0.6)) + rnorm(n, 0, 0.35)
gm <- gam(y ~ fac + s(x, by = fac, k = 8), data = d, method = "ML")
g <- seq(0.02, 0.98, length.out = 25)
nd <- rbind(data.frame(x = g, fac = factor("A", levels = c("A", "B"))),
            data.frame(x = g, fac = factor("B", levels = c("A", "B"))))
t1 <- difference_smooths(gm, select = "s(x)", group_means = TRUE, data = nd)
t0 <- difference_smooths(gm, select = "s(x)", group_means = FALSE, data = nd)
cat(sprintf("GM max|TRUE - FALSE| = %.4f, coef facB = %.4f\n",
            max(abs(t1$.diff - t0$.diff)), coef(gm)[["facB"]]))

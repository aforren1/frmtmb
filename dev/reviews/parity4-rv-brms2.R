# Reviewer of lane parity4: brms 2.24.0 standata for gp(by =, scale =
# FALSE) with a one-value level, and stancode for mo(x) * f (3 levels).
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressMessages(library(brms))
cat("brms", format(packageVersion("brms")), "\n")
set.seed(1)
d <- data.frame(x = c(runif(30, 0, 10), 5, 5, 5),
                g = factor(c(rep(c("a", "b"), 15), "c", "c", "c")))
d$y <- sin(d$x) + 0.05 * rnorm(nrow(d))
sd <- standata(y ~ g + gp(x, by = g, scale = FALSE), data = d)
cat("Nsubgp_1:", sd$Nsubgp_1, "\n")
set.seed(1)
dm <- data.frame(x = sample(0:3, 300, TRUE), f = factor(sample(c("a", "b", "c"), 300, TRUE)))
dm$y <- rnorm(300)
sc <- stancode(y ~ mo(x) * f, data = dm)
cat(grep("mu\\[n\\] \\+=", strsplit(sc, "\n")[[1]], value = TRUE), sep = "\n")
sdm <- standata(y ~ mo(x) * f, data = dm)
cat("Csp_1 ones", sum(sdm$Csp_1), "Csp_2 ones", sum(sdm$Csp_2), " fb", sum(dm$f == "b"), "fc", sum(dm$f == "c"), "\n")
cat("DONE\n")

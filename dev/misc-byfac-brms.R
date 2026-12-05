# brms 2.24.0 on s(x, by = f) with a new level of f in newdata, and with
# f as characters. Usage: Rscript misc-byfac-brms.R <out>
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(brms))
sink(commandArgs(trailingOnly = TRUE)[1])
cat("brms", as.character(packageVersion("brms")), "\n")
set.seed(5)
n <- 200
d <- data.frame(x = runif(n), f = factor(sample(c("a", "b"), n, TRUE)))
d$y <- ifelse(d$f == "a", sin(2 * pi * d$x), cos(2 * pi * d$x)) +
  rnorm(n, 0, 0.3)
fit <- brm(y ~ s(x, by = f), data = d, empty = TRUE)
for (f in list(c("a", "b", "c"), factor(c("a", "b", "c")), c("a", "b"))) {
  nd <- data.frame(y = 0, x = 0.2, f = f)
  r <- tryCatch({
    sd <- standata(fit, newdata = nd)
    paste("ok, Zs_1_1 rows", nrow(sd$Zs_1_1))
  }, error = function(e) paste("ERROR:", gsub("\n", " ", conditionMessage(e))))
  cat(class(f), paste(as.character(f), collapse = ","), ":", r, "\n")
}
sink()

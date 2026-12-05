# s(x, by = f) with a level of f the fit did not see, with and without f
# in the parametric part. Usage: Rscript misc-byfac.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
set.seed(5)
n <- 200
d <- data.frame(x = runif(n), f = factor(sample(c("a", "b"), n, TRUE)))
d$y <- ifelse(d$f == "a", sin(2 * pi * d$x), cos(2 * pi * d$x)) +
  rnorm(n, 0, 0.3)
nd <- data.frame(x = c(0.2, 0.2, 0.2), f = c("a", "b", "c"))
if (identical(Sys.getenv("MISC_BYFAC_FACTOR"), "1")) nd$f <- factor(nd$f)
for (fm in list(y ~ f + s(x, by = f), y ~ s(x, by = f))) {
  fit <- frm(bf(fm), data = d)
  r <- tryCatch(format(fitted(fit, newdata = nd)[, "Estimate"], digits = 6),
                error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(deparse(fm), ":", r, "\n")
  r2 <- tryCatch(format(fitted(fit, newdata = nd[1:2, ])[, "Estimate"],
                        digits = 6),
                 error = function(e) paste("ERROR:", conditionMessage(e)))
  cat("  seen levels only:", r2, "\n")
}
sink()

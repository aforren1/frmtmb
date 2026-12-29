# The quadrature of ibeta_tail() against ibeta_values(), and those against
# stats::pbeta(log.p = TRUE). Rscript dev/ibeta-acc.R <lib>
.libPaths(c(commandArgs(TRUE)[1], "C:/Users/adf44/source/r/rellib-r32", "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("frmtmb"); set.seed(3); n <- 20000
a <- 10^runif(n, -3, 7); b <- 10^runif(n, -3, 7)
x <- pmin(.5, a/(a+b)*exp(rnorm(n)*3/sqrt(pmax(1, pmin(a, b)))))
v <- ns$ibeta_values(x, 1 - x, a, b)$lF
s <- suppressWarnings(pbeta(x, a, b, log.p = TRUE))
e <- (abs(v - s)/pmax(1, abs(s)))[s > -600]
cat("value against stats:", signif(quantile(e, c(.5, .99, 1), na.rm = TRUE), 2), "\n")
i <- which(v < log(.5) & v > -590)
q <- mapply(ns$ibeta_tail, x[i], 1 - x[i], a[i], b[i], 0L)
e <- abs(q - v[i])/pmax(1, abs(q)); o <- order(-e)[1:5]
cat("quadrature against value:", signif(quantile(e, c(.5, .99, 1)), 2), "\n")
print(data.frame(a = a[i][o], b = b[i][o], x = x[i][o], log = v[i][o], err = e[o]), digits = 4)

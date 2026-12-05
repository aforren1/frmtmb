# Item 2 (brms #1939): gr(cov = A) with correlated coefficients where
# chol(A) has negative entries. frmtmb's logLik against a dense direct
# gaussian computation at the fit's estimates; random slopes and a
# bivariate |q| model. Usage: Rscript misc-grcov-probe.R <out> [lib]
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
set.seed(1939)
k <- 12
lv <- sprintf("L%02d", seq_len(k))
W <- matrix(rnorm(2 * k * k), 2 * k, k)
A <- stats::cov2cor(crossprod(W) / (2 * k) + diag(0.3, k))
dimnames(A) <- list(lv, lv)
L <- t(chol(A))
cat("chol(A): negative entries", sum(L < -1e-10), "of", sum(abs(L) > 1e-10),
    "nonzero; most negative", format(min(L), digits = 4), "\n")
n <- 240
d <- data.frame(g = factor(sample(lv, n, TRUE), levels = lv), x = rnorm(n))
Lc <- t(chol(matrix(c(0.8^2, 0.5 * 0.8 * 0.5, 0.5 * 0.8 * 0.5, 0.5^2), 2)))
u <- L %*% matrix(rnorm(2 * k), k, 2) %*% t(Lc)
gi <- as.integer(d$g)
d$y <- 1 + 0.4 * d$x + u[gi, 1] + u[gi, 2] * d$x + rnorm(n, 0, 0.6)
fit <- frm(bf(y ~ x + (1 + x | gr(g, cov = A))), data = d,
           data2 = list(A = A))
print(fit$opt$convergence)
vc <- VarCorr(fit)
str(vc)
cat("fixef:\n"); print(fixef(fit))
sink()

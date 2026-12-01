# Lane cumse: summary()$fixed of the cor design of dev/cumse-vcovfull.R
# (REML, (1 + x1 | g), correlation lost at its boundary, seed 2) against
# vcov() and two references: lm()'s SEs (no group effects) and GLS with
# the fitted covariance, (X' S^-1 X)^-1, S = Z G Z' + s^2 I.
#   Rscript dev/cumse-corfixed.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib", dirname(find.package("frmtmb")), "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(2)
ng <- 30L
n <- 300L
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)),
                h = factor(sample(rep(seq_len(12), length.out = n))),
                f = factor(rep(c("a", "b"), each = 1, length.out = n)))
for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
ug <- stats::rnorm(ng, 0, 0.5)
sg <- stats::rnorm(ng, 0, 0.4)
uh <- stats::rnorm(12, 0, 0.3)
eta <- sin(3 * d$x) + ug[d$g] + 0.3 * (d$f == "b")
d$y <- eta + sg[d$g] * d$x + stats::rnorm(n, 0, 0.3)
fit <- q(frm(y ~ x1 + x2 + x3 + x4 + x5 + (1 + x1 | g), data = d,
             REML = TRUE))
cat("summary()$fixed Est.Error:\n")
print(q(summary(fit))$fixed[, "Est.Error"])
cat("sqrt(diag(vcov())):\n")
print(sqrt(diag(q(vcov(fit)))))
X <- model.matrix(~ x1 + x2 + x3 + x4 + x5, d)
cat("lm SEs:\n")
print(summary(lm(y ~ x1 + x2 + x3 + x4 + x5, d))$coefficients[, 2])
vc <- q(VarCorr(fit))
print(vc)
s0 <- q(summary(fit))$spec_pars
print(s0)
sdg <- q(summary(fit))$random$g[, "Estimate"]
sig <- s0[1, "Estimate"]
G <- matrix(c(sdg[1]^2, sdg[3] * sdg[1] * sdg[2],
              sdg[3] * sdg[1] * sdg[2], sdg[2]^2), 2)
S <- diag(sig^2, n)
for (j in levels(d$g)) {
  i <- which(d$g == j)
  Zi <- cbind(1, d$x1[i])
  S[i, i] <- S[i, i] + Zi %*% G %*% t(Zi)
}
Si <- solve(S)
cat("GLS (X' S^-1 X)^-1 SEs at the estimates:\n")
print(sqrt(diag(solve(t(X) %*% Si %*% X))))

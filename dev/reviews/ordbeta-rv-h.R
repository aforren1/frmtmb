# Review of lane ordbeta, probe H: the taped objective where mu
# saturates, plain family against a mixture component (which is not
# handed the linear predictor), and the mixture's fitted() mean.
# Output: dev/reviews/ordbeta-rv-out/h.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(5)
n <- 300
x <- rnorm(n)
mu <- plogis(0.2 + 0.6 * x)
m <- qlogis(mu)
v <- runif(n)
y <- ifelse(v < plogis(-1.5 - m), 0, ifelse(v >= plogis(1.5 - m), 1,
            rbeta(n, mu * 6, (1 - mu) * 6)))
d <- data.frame(y = y, x = x)
q <- function(e) suppressMessages(suppressWarnings(e))
f1 <- q(frm(bf(y ~ x), family = ordbeta(), data = d))
f2 <- q(frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = d))
p1 <- f1$obj$env$last.par.best
p2 <- f2$obj$env$last.par.best
cat("plain par names:", names(p1), "\n")
cat("mixture par names:", names(p2), "\n")
for (sh in c(0, 20, 37, 45)) {
  a <- p1; a[which(names(a) == "beta")[1]] <- a[which(names(a) == "beta")[1]] + sh
  b <- p2; b[which(names(b) == "beta")[1]] <- b[which(names(b) == "beta")[1]] + sh
  fa <- f1$obj$fn(a); fb <- f2$obj$fn(b)
  ga <- f1$obj$gr(a); gb <- f2$obj$gr(b)
  cat(sprintf("intercept + %2d: plain fn %.6g (grad finite %s); mixture fn %.6g (grad finite %s)\n",
              sh, fa, all(is.finite(ga)), fb, all(is.finite(gb))))
}
fm <- fitted(f2)[, "Estimate"]
dp <- eval_dpars(f2)[[1L]]
w1 <- plogis(dp$theta1)
mean_ob <- function(mu, xi, ka) {
  m <- qlogis(mu)
  (plogis(xi + ka - m) - plogis(xi - m)) * mu + 1 - plogis(xi + ka - m)
}
ref <- w1 * mean_ob(dp$mu1, dp$xi1, dp$kappa1) + (1 - w1) * mean_ob(dp$mu2, dp$xi2, dp$kappa2)
cat("mixture fitted() vs weighted component means, max rel:", max(abs(fm - ref) / ref), "\n")
cat("DONE\n")

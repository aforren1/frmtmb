# Displays and predictions on the lane build: which warnings escape, and
# whether a prediction keeps its standard error
args <- commandArgs(TRUE)
arm <- if (length(args)) args[[1]] else "after"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
options(width = 150)
ob_data <- function(seed, n = 600, ngrp = 0, xi = -2, kappa = 3.5) {
  set.seed(seed)
  x <- rnorm(n)
  g <- factor(if (ngrp > 0) rep(seq_len(ngrp), length.out = n) else 1)
  u <- if (ngrp > 0) rnorm(ngrp, 0, 0.5)[g] else 0
  mu <- stats::plogis(0.2 + 0.7 * x + u)
  phi <- exp(1.8 + 0.4 * x)
  m <- stats::qlogis(mu)
  p0 <- stats::plogis(xi - m)
  p1 <- 1 - stats::plogis(xi + kappa - m)
  v <- runif(n)
  y <- ifelse(v < p0, 0, ifelse(v >= 1 - p1, 1,
              stats::rbeta(n, mu * phi, (1 - mu) * phi)))
  data.frame(y = y, x = x, g = g)
}
for (s in 1:40) {
  d <- ob_data(s, n = 300, xi = -7, kappa = 9)
  if (!any(d$y == 0) && sum(d$y == 1) >= 20) break
}
cat("ordbeta seed", s, "n1", sum(d$y == 1), "\n")
d$g <- factor(rep(c("a", "b", "c"), length.out = 300))
step <- function(label, expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, paste(class(c)[1], conditionMessage(c)))
    invokeRestart("muffleWarning")
  })
  cat("--", label, ": warnings", length(w), "\n")
  if (length(w)) cat(substr(w, 1, 200), sep = "\n")
  v
}
fit <- step("frm", frm(bf(y ~ x, xi ~ g), family = ordbeta(), data = d))
print(fit$cert$level); print(fit$cert$reasons$ordbeta_no_max$pars)
print(step("vcov", sqrt(diag(vcov(fit, full = TRUE)))))
print(step("summary", summary(fit)))
print(step("confint", confint(fit)))
f <- step("fitted", fitted(fit))
print(summary(f[, "Est.Error"]))
print(step("diagnose", diagnose(fit)))
print(step("summary tables", rbind(summary(fit)$fixed[, 1:4], summary(fit)$spec_pars)))
set.seed(3)
x <- rnorm(200)
dt <- data.frame(y = cut(x + rnorm(200), c(-Inf, -0.5, 0.5, Inf),
                         labels = FALSE), x = x)
fit <- step("frm thres", frm(y | thres(4) ~ x, data = dt,
                             family = cumulative("probit")))
print(step("vcov", sqrt(diag(vcov(fit, full = TRUE)))))
f <- step("fitted", fitted(fit))
print(apply(f[, "Est.Error", ], 2, summary))
print(step("diagnose", diagnose(fit)))
print(step("summary tables", rbind(summary(fit)$fixed[, 1:4], summary(fit)$spec_pars)))
# the mean coefficient at its end
set.seed(2)
dz <- data.frame(x = stats::rnorm(50), y = 0L)
fit <- step("poisson zeros", frm(y ~ x, family = poisson(), data = dz))
print(fit$cert$level); print(names(fit$cert$reasons))

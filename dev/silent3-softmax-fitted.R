# fitted(dpar = "theta1") at a new level, against the weight over the new
# level's draws on BOTH thetas and on theta1 alone (seed 1 of
# silent3-softmax.R).
#   Rscript dev/silent3-softmax-fitted.R <before|after> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
for (seed in seeds) {
  set.seed(seed)
  J <- 40
  n <- 1200
  g <- factor(sample(J, n, TRUE))
  S0 <- matrix(c(1, 0.8, 0.8, 1), 2) * 0.8^2
  u <- matrix(stats::rnorm(2 * J), J) %*% chol(S0)
  eta <- cbind(0.4 + u[g, 1], 0.2 + u[g, 2], 0)
  P <- exp(eta) / rowSums(exp(eta))
  k <- apply(P, 1, function(p) sample.int(3, 1L, prob = p))
  d <- data.frame(g = g, y = stats::rnorm(n, c(-3, 0, 3)[k], 0.8))
  fit <- suppressWarnings(frm(
    bf(y ~ 1, theta1 ~ 1 + (1 | p | g), theta2 ~ 1 + (1 | p | g)),
    family = mixture(gaussian(), gaussian(), gaussian()), data = d))
  vc <- VarCorr(fit)$g
  sds <- vc$sd[, "Estimate"]
  rho <- vc$cor[1, "Estimate", 2]
  S <- diag(sds) %*% matrix(c(1, rho, rho, 1), 2) %*% diag(sds)
  fe <- fixef(fit)[, "Estimate"]
  set.seed(99)
  z <- matrix(stats::rnorm(2e6), ncol = 2) %*% chol(S)
  nd <- data.frame(g = "new")
  for (kk in 1:2) {
    dp <- paste0("theta", kk)
    fn <- fitted(fit, newdata = nd, dpar = dp, allow_new_levels = TRUE)
    wt <- function(z1, z2) {
      w <- cbind(exp(fe["theta1_Intercept"] + z1),
                 exp(fe["theta2_Intercept"] + z2), 1)
      w[, kk] / rowSums(w)
    }
    both <- wt(z[, 1], z[, 2])
    own <- if (kk == 1) wt(z[, 1], 0) else wt(0, z[, 2])
    cat(sprintf(paste("RESULT %s seed %d theta%d: fitted() Estimate %.6f",
                      "Est.Error %.6f | 1e6 draws on both thetas: mean %.6f",
                      "sd %.6f | on theta%d alone: mean %.6f sd %.6f\n"),
                arm, seed, kk, fn[1, "Estimate"], fn[1, "Est.Error"],
                mean(both), stats::sd(both), kk, mean(own), stats::sd(own)))
  }
}

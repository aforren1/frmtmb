# The SE of a mixing weight at a new level when two thetas carry
# correlated (1 | p | g) terms. The new level's part of the variance is
# g' S g, with g_j = p_k (delta_kj - p_j) and S the block's covariance;
# the per-predictor rule drops the cross term 2 g_1 g_2 S_12.
#   Rscript dev/silent3-softmax.R <before|after> <seeds>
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
    family = mixture(gaussian(), gaussian(), gaussian()),
    data = d))
  vc <- VarCorr(fit)$g
  sds <- vc$sd[, "Estimate"]
  rho <- vc$cor[1, "Estimate", 2]
  S <- diag(sds) %*% matrix(c(1, rho, rho, 1), 2) %*% diag(sds)
  nd <- data.frame(g = "new")
  for (kk in 1:2) {
    dp <- paste0("theta", kk)
    fn <- fitted(fit, newdata = nd, dpar = dp, allow_new_levels = TRUE)
    f0 <- fitted(fit, newdata = nd, dpar = dp, re_formula = NA)
    ln <- frm_linpred(fit, newdata = nd, dpar = dp, type = "response",
                      se.fit = TRUE, allow_new_levels = TRUE)
    l0 <- frm_linpred(fit, newdata = nd, dpar = dp, type = "response",
                      se.fit = TRUE, re_formula = NA)
    pp <- c(fitted(fit, newdata = nd, dpar = "theta1", re_formula = NA)[1],
            fitted(fit, newdata = nd, dpar = "theta2", re_formula = NA)[1])
    gk <- pp[kk] * (as.numeric(kk == 1:2) - pp)
    full <- as.numeric(t(gk) %*% S %*% gk)
    indep <- sum(gk^2 * diag(S))
    got <- as.numeric(ln$se.fit)^2 - as.numeric(l0$se.fit)^2
    # the weight over the new level's draws, at the estimates
    z <- matrix(stats::rnorm(4e5), ncol = 2) %*% chol(S)
    fe <- fixef(fit)[, "Estimate"]
    e1 <- fe["theta1_Intercept"] + z[, 1]
    e2 <- fe["theta2_Intercept"] + z[, 2]
    w <- cbind(exp(e1), exp(e2), 1)
    w <- w[, kk] / rowSums(w)
    cat(sprintf(paste("RESULT %s seed %d theta%d: sd %.4f %.4f cor %.4f |",
                      "frm_linpred(se.fit) new-level var: read %.6g,",
                      "g'Sg %.6g (ratio %.9f), independent %.6g (ratio",
                      "%.6f) | fitted() Est.Error new %.5f NA %.5f,",
                      "Estimate new %.5f | over 2e5 draws: sd %.5f mean",
                      "%.5f\n"),
                arm, seed, kk, sds[1], sds[2], rho, got, full, got / full,
                indep, indep / full, fn[1, "Est.Error"], f0[1, "Est.Error"],
                fn[1, "Estimate"], stats::sd(w), mean(w)))
  }
}

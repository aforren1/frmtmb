# The standard error of a predicted mixing weight of mixture_mvn(),
# fitted(dpar = "theta<k>"), against the delta method written out here
# from vcov(): the weight is a softmax over every theta predictor, with
# the last class held at 0. frmtmb's frm_linpred() took it through
# theta<k>'s own predictor alone through the round of 2026-12-03, which
# is wrong from three classes on.

test_that("a K = 3 mixture_mvn weight's SE is the full delta method", {
  set.seed(303)
  n <- 450
  x <- stats::rnorm(n)
  eta <- cbind(0.4 + 0.7 * x, -0.2 - 0.5 * x, 0)
  P <- exp(eta) / rowSums(exp(eta))
  cl <- apply(P, 1, function(p) sample.int(3, 1L, prob = p))
  M <- rbind(c(0, 0), c(4, 0), c(0, 4))
  Y <- M[cl, ] + matrix(stats::rnorm(2 * n), n, 2)
  dd <- data.frame(x = x)
  dd$Y <- Y
  fit <- frm(bf(Y ~ 1, theta1 ~ x, theta2 ~ x) + mixture_mvn(K = 3, D = 2),
             data = dd)
  nd <- data.frame(x = c(-1, 0, 1))
  fe <- fixef(fit)[, "Estimate"]
  V <- vcov(fit)
  pos <- function(nm) {
    i <- match(c(nm, sub("_Intercept$", "_(Intercept)", nm)), rownames(V))
    i[!is.na(i)][1L]
  }
  X <- cbind(1, nd$x)
  E <- cbind(X %*% fe[c("theta1_Intercept", "theta1_x")],
             X %*% fe[c("theta2_Intercept", "theta2_x")], 0)
  Pn <- exp(E) / rowSums(exp(E))
  idx <- c(pos("theta1_Intercept"), pos("theta1_x"),
           pos("theta2_Intercept"), pos("theta2_x"))
  for (k in 1:2) {
    G <- cbind((Pn[, k] * (as.numeric(k == 1) - Pn[, 1])) * X,
               (Pn[, k] * (as.numeric(k == 2) - Pn[, 2])) * X)
    se <- sqrt(rowSums((G %*% V[idx, idx]) * G))
    got <- fitted(fit, dpar = paste0("theta", k), newdata = nd)
    expect_lt(max(abs(got[, "Estimate"] / Pn[, k] - 1)), 1e-8)
    expect_lt(max(abs(got[, "Est.Error"] / se - 1)), 1e-6)
  }
})

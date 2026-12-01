# Lane slopecenter, fix round 2, R1: which probe loads in the centered
# coordinates show the loss of a fitted() SE read through the whole
# inverse of the mapped joint precision (joint_root_max = 10).
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
qf <- function(cj, U) {
  A <- as.matrix(Matrix::crossprod(cj$Ki, U))
  qe <- colSums(U * as.matrix(Matrix::solve(Matrix::forceSymmetric(cj$Qc), U)))
  qu <- colSums(A * as.matrix(Matrix::solve(Matrix::forceSymmetric(cj$Q), A)))
  abs(qu - qe) / qe
}
for (s in c(3, 0.1, 0.03, 0.01)) {
  d <- year_data(12, s)
  f <- suppressMessages(frm(y ~ x + (1 + x | g), data = d))
  h <- ns$fit_outer_hessian(f)
  cj <- ns$centered_joint(f, h$H)
  np <- nrow(cj$Qc)
  rn <- names(f$obj$env$par)
  fb <- which(rn == "beta" | rn == "b_fixed" | rn == "fixef")
  cat("s", s, "outer names:", paste(unique(rn[cj$f]), collapse = ","), "\n")
  lev1 <- cj$lev[[1]]
  mk <- function(fpart, lpart) {
    u <- numeric(np); u[cj$f] <- fpart; u[lev1] <- lpart; u
  }
  nb <- sum(rn[cj$f] == unique(rn[cj$f])[1])
  pr <- list(
    dense = sin(seq_len(np)),
    f_sin_lev1 = mk(sin(seq_along(cj$f)), 1),
    first_outer_lev1 = mk(c(rep(1, nb), rep(0, length(cj$f) - nb)), c(1, 0.5)),
    first_outer_only = mk(c(rep(1, nb), rep(0, length(cj$f) - nb)), 0),
    lev1_only = mk(0, c(1, 0.5)))
  e <- vapply(pr, function(u) qf(cj, matrix(u)), numeric(1))
  print(signif(e, 2))
}
# the representation's loss: a' V a formed from a dense V cancels, by
# up to eps (sum_i |a_i| sqrt(V_ii))^2 / a' V a
cat("cancellation bound eps * kappa for a = K^-T u:\n")
for (s in c(3, 0.1, 0.03, 0.01)) {
  d <- year_data(12, s)
  f <- suppressMessages(frm(y ~ x + (1 + x | g), data = d))
  h <- ns$fit_outer_hessian(f)
  cj <- ns$centered_joint(f, h$H)
  np <- nrow(cj$Qc)
  L <- Matrix::Cholesky(Matrix::forceSymmetric(cj$Qc))
  Vc <- as.matrix(Matrix::solve(L, Matrix::Diagonal(np)))
  V <- as.matrix(cj$K %*% Vc %*% Matrix::t(cj$K))
  dV <- diag(V)
  rn <- names(f$obj$env$par)
  nb <- sum(rn[cj$f] == "beta")
  out <- sapply(seq_along(cj$lev), function(k) {
    u <- numeric(np); u[cj$f[seq_len(nb)]] <- 1; u[cj$lev[[k]]] <- c(1, 0.5)
    a <- as.numeric(Matrix::crossprod(cj$Ki, u))
    q <- sum(u * (Vc %*% u))
    c(bound = .Machine$double.eps * sum(abs(a) * sqrt(dV))^2 / q,
      actual = abs(sum(a * (V %*% a)) - q) / q)
  })
  print(signif(out, 2))
}

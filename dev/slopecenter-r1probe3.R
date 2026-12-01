# Lane slopecenter, fix round 2, R1: above the dense limit
# (joint_root_max = 10), what get_joint_cov() returns for a route-(b)
# fit and how far its V is from the exact K Vc K'.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
options(frmtmb.joint_root_max = 10L)
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
d <- year_data(12, 0.03)
f <- suppressMessages(frm(y ~ x + (1 + x | g), data = d))
s <- ns$sdr_of(f)
jc <- suppressWarnings(ns$get_joint_cov(f))
cat("root:", !is.null(jc$root), "Vrest:", !is.null(jc$Vrest),
    "sparse:", ns$jc_is_sparse(jc), "prop:", !is.null(s$cov_fixed_prop),
    "cov_fixed_root:", !is.null(s$cov_fixed_root), "\n")
h <- ns$fit_outer_hessian(f)
cj <- ns$centered_joint(f, h$H)
np <- nrow(cj$Qc)
Vc <- as.matrix(solve(as.matrix(cj$Qc)))
V <- as.matrix(cj$K %*% Vc %*% Matrix::t(cj$K))
Vj <- if (!is.null(jc$root)) tcrossprod(jc$root) + (jc$Vrest %||% 0) else as.matrix(jc$V)
cat("diag rel err: f", signif(max(abs(diag(Vj)[cj$f] / diag(V)[cj$f] - 1)), 2),
    "r", signif(max(abs(diag(Vj)[cj$r] / diag(V)[cj$r] - 1)), 2), "\n")
cat("cov.fixed vs exact f block:",
    signif(max(abs(diag(s$cov.fixed) / diag(V)[cj$f] - 1)), 2), "\n")
# an in-sample row's load in the user's coordinates
rn <- names(f$obj$env$par)
a <- numeric(np)
a[which(rn == "beta")] <- c(1, d$x[1])
lv <- cj$lev[[1]]
a[lv] <- c(1, d$x[1])
q <- sum(a * (V %*% a))
cat("row load: dense solve(Q)", signif(abs(sum(a * (Vj %*% a)) - q) / q, 2),
    "| solve(Q, a)", signif(abs(sum(a * as.numeric(Matrix::solve(
      Matrix::forceSymmetric(cj$Q), a))) - q) / q, 2),
    "| u = K'a:", paste(signif(as.numeric(Matrix::crossprod(cj$K, a))[c(which(rn == "beta"), lv)], 3), collapse = " "), "\n")

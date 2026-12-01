# Lane cumse, fix round 1, F2: which route joint_cov_marginal() takes on one
# draw of the test's degree-7 cumulative design (cum7_data(seed, k) of
# test-se-reparam-reml.R): the fit-time Hessian, its eigenvalues, the
# curvature measured along the lost direction, and whether the Hessian with
# that curvature put in factors.
#   Rscript dev/cumse-f2path.R <seed> <k>
a <- commandArgs(trailingOnly = TRUE)
seed <- as.integer(a[1])
k <- as.integer(a[2])
.libPaths(c("C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("La_library:", La_library(), "\n")
src <- readLines("tests/testthat/test-se-reparam-reml.R")
i <- grep("^cum7_data <- function", src)
j <- i - 1L + which(src[i:length(src)] == "}")[1]
eval(parse(text = src[i:j]))
d <- cum7_data(seed, k)
fit <- suppressWarnings(suppressMessages(
  frm(yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g), data = d,
      family = cumulative(), REML = TRUE)))
s <- frmtmb:::sdr_of(fit)
cat("lost:", paste(names(s$se_lost), s$se_lost), "\n")
cat("se_null:", format(s$se_null, digits = 5), "\n")
H <- fit$cache$hessian_fixed$H
cat("H:", if (is.null(H)) "NULL" else format(H, digits = 6), "\n")
if (!is.null(H)) cat("eigen(H):", format(eigen(H)$values, digits = 4), "\n")
U <- s$se_null
cu <- vapply(seq_len(NCOL(U)), function(i) {
  as.numeric(frmtmb:::se_obj_curv(fit, fit$opt$par, U[, i]))
}, 0)
cat("curvature along U:", format(cu, digits = 6), "\n")
if (!is.null(H) && NCOL(U) == 1L && is.finite(cu) && cu > 0) {
  Uc <- U / sum(U^2)
  H2 <- H + Uc %*% (cu - crossprod(U, H %*% U)) %*% t(Uc)
  cat("H2 factors:", !is.null(tryCatch(chol((H2 + t(H2)) / 2),
                                      error = function(e) NULL)), "\n")
  cat("eigen(H2):", format(eigen((H2 + t(H2)) / 2)$values, digits = 4), "\n")
}
mg <- frmtmb:::joint_cov_marginal(fit, s, s$cov_fixed_prop)
cat("Vf:", format(mg$Vf, digits = 6), "\n")
# the reference's marginal outer covariance, in the package's order
suppressMessages(library(RTMB))
X <- as.matrix(d[, paste0("x", 1:7)])
Qx <- qr.Q(qr(X))
y <- as.integer(d$yc)
gi <- as.integer(d$g)
I1 <- as.numeric(y == 1); I2 <- as.numeric(y == 2); I3 <- as.numeric(y == 3)
nll <- function(p) {
  getAll(p)
  eta <- drop(Qx %*% gamma) + b[gi]
  F1 <- 1 / (1 + exp(-(a1 - eta)))
  F2 <- 1 / (1 + exp(-(a1 + exp(a2) - eta)))
  -sum(I1 * log(F1) + I2 * log(F2 - F1) + I3 * log(1 - F2)) -
    sum(dnorm(b, 0, exp(theta), log = TRUE))
}
obj <- MakeADFun(nll, list(a1 = 0, a2 = 0, theta = log(0.4),
                           gamma = rep(0, 7), b = rep(0, 30)),
                 random = c("gamma", "b"), silent = TRUE)
opt <- suppressWarnings(nlminb(obj$par, obj$fn, obj$gr))
rp <- sdreport(obj, getJointPrecision = TRUE)
Vr <- as.matrix(solve(rp$jointPrecision))
nm <- names(obj$env$last.par.best)
f <- match(c("theta", "a1", "a2"), nm)
cat("ref Vf:", format(Vr[f, f], digits = 6), "\n")
cat("ref outer par:", format(opt$par[c(3, 1, 2)], digits = 10),
    " pkg:", format(fit$opt$par, digits = 10), "\n")

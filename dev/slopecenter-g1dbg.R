# Lane slopecenter, fix round 4 (G1): why interop_centered() keeps the
# user's coordinates on one fit (base design, s = 0.01, seed 12).
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(12)
g <- factor(rep(1:20, each = 15)); n <- length(g); z <- rnorm(n)
eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
d <- data.frame(g = g, x = 2000 + 0.01 * z, y = eta + rnorm(n))
f <- frm(y ~ x + (1 + x | g), data = d)
sdr <- ns$sdr_joint_of(f)
jc <- sdr$joint_center
cat("joint_center", !is.null(jc), "\n")
rp <- ns$interop_re_part(f, list())
nm <- c(ns$interop_coef_names(f), rp$names)
r <- tryCatch(ns$interop_centered0(f, rp, nm), error = function(e) conditionMessage(e))
str(r, max.level = 1)
rn <- names(f$obj$env$par)
pos <- c(which(rn == "beta"), which(rn == "betad"))
K <- jc$K
L <- Matrix::Cholesky(Matrix::forceSymmetric(jc$Qc))
E <- Matrix::sparseMatrix(i = pos, j = seq_along(pos), x = 1, dims = c(nrow(K), length(pos)))
Vc <- as.matrix(Matrix::solve(L, E))[pos, , drop = FALSE]
M <- as.matrix(K[pos, pos])
print(rowSums((M %*% Vc) * M)); print(diag(as.matrix(ns$interop_vcov(f))))
print(sdr$cov_fixed_root[1:2, ])
print(max(abs(M %*% as.matrix(jc$Ki[pos, pos]) - diag(length(pos)))))

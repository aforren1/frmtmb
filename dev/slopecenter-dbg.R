# Lane slopecenter: step through se_reparam_cov() on item 5074's fit.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(2)
g <- factor(rep(1:20, each = 15))
z <- stats::rnorm(300)
eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] + stats::rnorm(20, 0, 0.5)[g] * z +
  0.3 * z
d <- data.frame(g = g, x = 2000 + 3 * z, y = eta + stats::rnorm(300))
f <- suppressWarnings(frm(y ~ 1 + (1 + x | g), data = d))
p <- f$opt$par
print(p)
rb <- ns$autoscale_re_basis(f$frame, names(p), f$estimates$theta)
str(rb)
M <- ns$reparam_basis(f$frame, names(p), est = f$estimates)
print(M)
h <- ns$fit_outer_hessian(f)
H <- h$H
print(H)
D <- sqrt(abs(diag(H)))
e <- eigen(H / outer(D, D), symmetric = TRUE)
print(e$values)
cat("hess_needs_reparam:", ns$hess_needs_reparam(H), "\n")
cat("se_reparam_kappa", ns$se_reparam_kappa, "np", ns$se_reparam_np, "\n")
cat("defer:", ns$se_reparam_defer(f, H, attr(M, "pos")), "\n")
hr <- ns$reparam_hessian_refined(f$obj, p, M)
print(hr$H)
print(hr$E)
Dt <- sqrt(diag(hr$H))
print(eigen(hr$H / outer(Dt, Dt), symmetric = TRUE)$values)
r <- ns$se_reparam_cov(f, H, p)
str(r)

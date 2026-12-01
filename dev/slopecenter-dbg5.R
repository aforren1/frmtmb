# Lane slopecenter: se_reparam_cov() step by step on one design and seed.
# Usage: Rscript dev/slopecenter-dbg5.R <design> <seed>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
source("dev/slopecenter-designs.R")
ds <- designs[[a[1]]]
d <- ds$data(as.integer(a[2]))
f <- suppressWarnings(suppressMessages(frm(ds$form, data = d,
                                           family = ds$family)))
p <- f$opt$par
np <- length(p)
H <- ns$fit_outer_hessian(f)$H
free <- seq_len(np)
D <- sqrt(abs(diag(H)))
e <- eigen(H / outer(D, D), symmetric = TRUE)
big <- max(abs(e$values))
weak <- which(e$values <= big * ns$se_ridge_screen)
cat("weak:", weak, "values", signif(e$values[weak], 3), "\n")
M <- ns$reparam_basis(f$frame, names(p), est = f$estimates)
pos <- attr(M, "pos")
cat("pos:", pos, "\n")
load <- colSums(e$vectors[which(free %in% pos), weak, drop = FALSE]^2)
cat("load:", signif(load, 4), "need", ns$se_reparam_load, "\n")
cat("defer:", ns$se_reparam_defer(f, H, pos), "\n")
h <- ns$outer_re_hessian(f, p, free)
cat("outer_re_hessian:", !is.null(h), "\n")
cat("asym max E / max H:", max(h$E) / max(abs(h$H)), "need <=",
    ns$se_reparam_asym, "\n")
Dt <- sqrt(diag(h$H))
et <- eigen(h$H / outer(Dt, Dt), symmetric = TRUE)
nk <- sqrt(colSums(((h$E / outer(Dt, Dt)) %*% et$vectors)^2))
cat("et:", signif(et$values, 3), "\nnk:", signif(nk, 3), "\n")
cat("floor", ns$se_reparam_floor, "noise mult", ns$se_noise_mult, "\n")
R <- chol(h$H)
root <- h$M %*% backsolve(R, diag(np))
g <- as.numeric(f$obj$gr(p))
cat("gain:", sum(crossprod(root, g)^2) / 2, "need <=", ns$se_ill_gain, "\n")

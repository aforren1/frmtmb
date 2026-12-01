# Lane slopecenter: an out-of-sample design and seed at the maximum that
# still warns; which verdict and why.
# Usage: Rscript dev/slopecenter-dbg4.R <design> <seed>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
source("dev/slopecenter-designs.R")
ds <- designs[[a[1]]]
d <- ds$data(as.integer(a[2]))
w <- character(0)
f <- withCallingHandlers(frm(ds$form, data = d, family = ds$family),
  warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
for (x in w) cat("WARN:", substr(gsub("\n", " ", x), 1, 300), "\n")
p <- f$opt$par
np <- length(p)
cat("conv", f$opt$convergence, f$opt$message, "\n")
print(signif(p, 5))
U <- ns$outer_re_basis(f)
cat("U present:", !is.null(U), "\n")
rb <- ns$autoscale_re_basis(f$frame, names(p), f$estimates$theta)
cat("recov blocks:", length(rb), "pos:",
    paste(vapply(rb, function(b) paste(b$pos, collapse = ","), ""),
          collapse = " | "), "\n")
h <- ns$fit_outer_hessian(f)
Dq <- sqrt(abs(diag(h$Hq)))
cat("eig Hq unit diag:", signif(eigen(h$Hq / outer(Dq, Dq))$values, 3), "\n")
H <- h$H
D <- sqrt(abs(diag(H)))
cat("eig H unit diag:", signif(eigen(H / outer(D, D))$values, 3), "\n")
ec <- ns$se_edge_cor(f, np)
held <- ns$se_bound_held(f, p, H)
edge <- ns$se_edge_sd(f, H)
cat("edge cor", which(ec), "held", which(held), "edge sd", which(edge), "\n")
g <- drop(f$obj$gr(p))
cat("gradient:", signif(g, 3), "\n")
cat("gq = U'g:", signif(drop(crossprod(U, g)), 3), "\n")
rp <- ns$se_reparam_cov(f, H, p)
cat("reparam route:", if (is.null(rp)) "NULL" else "taken", "\n")
cf <- ns$cov_from_hessian(f, H, h$E)
cat("tier", cf$tier, "lost", names(cf$lost), cf$lost, "\n")

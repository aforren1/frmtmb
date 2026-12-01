# Lane slopecenter: a year with sd 1 (seed 3), y ~ 1 + (1 + x | g): what
# cov_from_hessian() does with the Hessian taken along the centered
# coordinates.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
a <- commandArgs(TRUE)
seed <- if (length(a)) as.integer(a[1]) else 3L
s <- if (length(a) > 1) as.numeric(a[2]) else 1
set.seed(seed)
g <- factor(rep(1:20, each = 15))
z <- stats::rnorm(300)
eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] + stats::rnorm(20, 0, 0.5)[g] * z +
  0.3 * z
d <- data.frame(g = g, x = 2000 + s * z, y = eta + stats::rnorm(300))
f <- suppressWarnings(frm(y ~ 1 + (1 + x | g), data = d))
p <- f$opt$par
np <- length(p)
print(p)
h <- ns$fit_outer_hessian(f)
cat("Hq:\n"); print(signif(h$Hq, 4))
cat("Eq diag-ish:\n"); print(signif(attr(h$U, "inv"), 4))
H <- h$H
D <- sqrt(abs(diag(H)))
cat("unit-diag eigen natural:", signif(eigen(H / outer(D, D))$values, 3), "\n")
Dq <- sqrt(abs(diag(h$Hq)))
cat("unit-diag eigen q:", signif(eigen(h$Hq / outer(Dq, Dq))$values, 3), "\n")
ec <- ns$se_edge_cor(f, np)
held <- ns$se_bound_held(f, p, H)
edge <- ns$se_edge_sd(f, H)
cat("edge cor", ec, "held", held, "edge sd", edge, "\n")
cat("could act:", ns$se_tier3_could_act(f, H, h$E, FALSE, held, edge | ec), "\n")
rp <- ns$se_reparam_cov(f, H, p)
cat("reparam route:", if (is.null(rp)) "NULL" else "taken", "\n")
cf <- ns$cov_from_hessian(f, H, h$E)
cat("tier", cf$tier, "lost", names(cf$lost), cf$lost, "\n")
cat("SE", sqrt(diag(cf$shown)), "\n")
cat("SE from U Vq U'", sqrt(diag(h$U %*% solve(h$Hq) %*% t(h$U))), "\n")

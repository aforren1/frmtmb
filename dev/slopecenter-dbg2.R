# Lane slopecenter: item 5074's fit, the natural Hessian against the one
# taken along the centered coordinates (autoscale_re_basis()) and mapped
# back; what the SE tiers make of each.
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
dz <- d
dz$x <- (d$x - mean(d$x)) / sd(d$x)
f <- suppressWarnings(frm(y ~ 1 + (1 + x | g), data = d))
fz <- frm(y ~ 1 + (1 + x | g), data = dz)
p <- f$opt$par
np <- length(p)
h <- ns$fit_outer_hessian(f)
cat("natural E:\n"); print(signif(h$E, 3))
ec <- ns$se_edge_cor(f, np)
cat("edge cor:", ec, "\n")
cat("tier3 could act:", ns$se_tier3_could_act(f, h$H, h$E, FALSE,
                                               logical(np), ec), "\n")
rb <- ns$autoscale_re_basis(f$frame, names(p), f$estimates$theta)[[1]]
U <- diag(np)
U[rb$pos, rb$pos] <- rb$M
Ui <- diag(np)
Ui[rb$pos, rb$pos] <- rb$Mi
gq <- function(q) drop(crossprod(U, f$obj$gr(p + drop(U %*% q))))
hq <- ns$fd_hessian(numeric(np), gq, eps = 1e-3)
H2 <- t(Ui) %*% hq$H %*% Ui
E2 <- t(abs(Ui)) %*% hq$E %*% abs(Ui)
dimnames(H2) <- dimnames(h$H)
cat("H natural vs mapped, rel diff per entry:\n")
print(signif((h$H - H2) / pmax(abs(H2), 1e-12), 3))
cat("mapped E:\n"); print(signif(E2, 3))
cat("tier3 could act (mapped):", ns$se_tier3_could_act(f, H2, E2, FALSE,
                                                        logical(np), ec), "\n")
V1 <- solve(h$H)
V2 <- U %*% solve(hq$H) %*% t(U)
cat("SE natural solve:", sqrt(diag(V1)), "\n")
cat("SE mapped:       ", sqrt(diag(V2)), "\n")
c1 <- ns$cov_from_hessian(f, h$H, h$E)
c2 <- ns$cov_from_hessian(f, H2, E2)
cat("cov_from_hessian natural: tier", c1$tier, "lost", names(c1$lost), c1$lost, "\n")
cat("  SE", sqrt(diag(c1$shown)), "\n")
cat("cov_from_hessian mapped: tier", c2$tier, "lost", names(c2$lost), c2$lost, "\n")
cat("  SE", sqrt(diag(c2$shown)), "\n")
cat("Z fixef SE", fixef(fz)["Intercept", "Est.Error"], "\n")

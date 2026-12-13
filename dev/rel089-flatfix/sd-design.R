# rel089 flat fix: the second difference along the design reading's
# smallest direction, on test-se-reparam.R's nonlinear body, whose design
# reading (reparam_hessian() along reparam_basis()) is refused for its
# asymmetry. In the design's coordinates: the symmetrized Hessian's
# smallest eigenvector at unit diagonal, mapped to natural units, and the
# objective's second difference along it (steps 1e-3 to 1 in those
# coordinates), as a ratio to the largest eigenvalue there.
#   Rscript dev/rel089-flatfix/sd-design.R > dev/rel089-flatfix/sd-design.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(2)
n <- 2000
d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
d$y <- sin(3 * d$x) + 0.05 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
f <- bf(y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b4 * x4 + b5 * x5 +
          b6 * x6 + A * exp(-k * z),
        b0 + b1 + b2 + b3 + b4 + b5 + b6 + A + k ~ 1, nl = TRUE)
l0 <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6, data = d)
fit <- suppressWarnings(frm(f, data = d, start = list(beta = c(unname(stats::coef(l0)), 0.05, 0.5))))
np <- length(fit$opt$par)
dz <- ns$cert_flat_design(fit, seq_len(np))
rd <- ns$cert_flat_read(dz$H, dz$E)
cat("design reading: run", rd$run, " asym", signif(rd$asym, 3), "\n")
Hs <- (dz$H + t(dz$H)) / 2
D <- sqrt(abs(diag(Hs)))
e <- eigen(Hs / outer(D, D), symmetric = TRUE)
big <- max(abs(e$values))
cat("scaled eigenvalues / largest:", signif(e$values / big, 3), "\n")
p <- as.numeric(fit$opt$par)
st <- ns$obj_state_save(fit$obj)
fn <- function(x) { ns$obj_state_restore(fit$obj, st); as.numeric(fit$obj$fn(x)) }
f0 <- fn(p)
for (j in c(np, np - 1L)) {
  u <- e$vectors[, j] / D
  w <- drop(dz$M %*% u)
  for (t in c(1e-3, 1e-2, 1e-1, 1)) {
    fp <- fn(p + t * w); fm <- fn(p - t * w)
    cat(sprintf("eigvec %d (Hessian ratio %.3g): t %g rises %.4g %.4g ratio %.4g\n", j,
                e$values[j] / big, t, fp - f0, fm - f0, (fp + fm - 2 * f0) / t^2 / big))
  }
}
cat("SD DESIGN DONE\n")

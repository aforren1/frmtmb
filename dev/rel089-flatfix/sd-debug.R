# rel089 flat fix: is the alias's flat direction what the second
# difference reads? v' H v against the rises at small steps, d-alias-ri-reml
# draw 0; and the rises along the exact alias (the split of
# sd_g^2 + sd_g2^2).
#   Rscript dev/rel089-flatfix/sd-debug.R > dev/rel089-flatfix/sd-debug.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
source("dev/fitcorpus/lib.R")
cs <- fc_load_cases("d-alias-ri-reml")[[1]]
fit <- suppressWarnings(cs$fit(fc_draw_data(cs, 0)))
fl <- fit$cert$evidence$flat
v <- attr(fl$pars, "null")[, 1]
H <- attr(fl$pars, "hess")
p <- as.numeric(fit$opt$par)
cat("p", p, "\nv", v, "\nv'Hv", drop(t(v) %*% H %*% v), " diag H", diag(H), "\n")
st <- ns$obj_state_save(fit$obj)
fn <- function(x) { ns$obj_state_restore(fit$obj, st); as.numeric(fit$obj$fn(x)) }
f0 <- fn(p)
for (t in c(1e-4, 1e-3, 1e-2, 1e-1, 1)) {
  fp <- fn(p + t * v); fm <- fn(p - t * v)
  cat(sprintf("t %g: rises %.4g %.4g  curvature %.4g\n", t, fp - f0, fm - f0,
              (fp + fm - 2 * f0) / t^2))
}
gr <- as.numeric(fit$obj$gr(p))
cat("gradient at p", gr, "\n")
cat("v' g", sum(v * gr), "\n")
cat("DEBUG DONE\n")

# Check b, the one flagged fit: frmtmb.sample's test-flat-prior.R
# `frm(y ~ x + (1 + x + z | g), data = fp_data())` (seed 5, 8 groups of
# 6). The re-measure gives theta_6 a finite SE where 0.87.1 had NaN. The
# reference: the Richardson Hessian of the outer gradient at the optimum
# (numDeriv), its eigenvalues and the SEs of its inverse.
#   Rscript dev/rel088-chkb-ref.R <lib>
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), "\n")
set.seed(5)
G <- 8
n <- 6
d <- data.frame(g = factor(rep(seq_len(G), each = n)),
                t = rep(seq_len(n), G), x = stats::rnorm(G * n),
                z = stats::rnorm(G * n))
d$y <- 1 + 0.5 * d$x + stats::rnorm(G, 0, 0.5)[d$g] + stats::rnorm(G * n)
f <- suppressWarnings(frm(y ~ x + (1 + x + z | g), data = d))
s <- frmtmb:::sdr_of(f)
cat("logLik", sprintf("%.10f", as.numeric(logLik(f))), " code",
    f$opt$convergence, "\n")
cat("par", sprintf("%.6g", f$opt$par), "\n")
cat("lost [", paste(names(s$se_lost), s$se_lost), "]\n")
cat("axis rows [", s$se_axis$rows, "]\n")
se <- sqrt(pmax(diag(s$cov.fixed), 0))
cat("SE cov.fixed", sprintf("%.6g", se), "\n")
H <- numDeriv::jacobian(function(p) as.numeric(f$obj$gr(p)), f$opt$par,
                        method = "Richardson")
H <- (H + t(H)) / 2
ev <- eigen(H, symmetric = TRUE)$values
cat("Richardson eigenvalues", sprintf("%.4e", ev), "\n")
Vr <- tryCatch(solve(H), error = function(e) NULL)
if (!is.null(Vr)) {
  cat("SE Richardson", sprintf("%.6g", sqrt(pmax(diag(Vr), 0))), "\n")
  cat("ratio cov.fixed/Richardson", sprintf("%.6f", se / sqrt(pmax(diag(Vr), 0))), "\n")
}
cat("REF DONE\n")
# the parameters the check holds (lost at a limit or short) held fixed:
# the Hessian of the others, the reference for the SEs it keeps
keep <- setdiff(seq_along(f$opt$par),
                match(names(s$se_lost)[s$se_lost != "flat"],
                      frmtmb:::outer_par_names(f)))
Hk <- H[keep, keep]
cat("held fixed:", setdiff(seq_along(f$opt$par), keep), "\n")
cat("reduced eigenvalues", sprintf("%.4e", eigen(Hk, symmetric = TRUE)$values), "\n")
Vk <- tryCatch(solve(Hk), error = function(e) NULL)
if (!is.null(Vk)) {
  cat("reduced SE Richardson", sprintf("%.6g", sqrt(pmax(diag(Vk), 0))), "\n")
  cat("ratio cov.fixed/reduced", sprintf("%.6f", se[keep] / sqrt(pmax(diag(Vk), 0))), "\n")
}
cat("REF2 DONE\n")

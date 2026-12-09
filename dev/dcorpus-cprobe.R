# Probe of the centered-tape SE route on one case: the Hessians at the
# reference point, the Jacobian of the map, and the eigenvalues.
#   Rscript dev/dcorpus-cprobe.R <id>
id <- commandArgs(TRUE)[1]
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases(id)[[1]]
d <- cs$data(cs$seed)
fit <- suppressWarnings(suppressMessages(cs$fit(d)))
cen <- fc_centered(fit)
tab <- fc_read_tsv(file.path("dev/fitcorpus/data/refs", paste0(id, ".tsv")))
tab <- tab[tab$outer, ]
pt <- as.numeric(tab$p_ref_t)
print(data.frame(key = tab$key, p_ref = tab$p_ref, p_ref_t = pt, pc = cen$pc))
cat("gr at ref:", signif(cen$obj$gr(pt), 3), "\n")
HA <- fc_hess_ad(cen$obj, pt)
HB <- fc_hess_fn(cen$obj, pt)
cat("diag HA:", signif(diag(HA), 4), "\n")
cat("diag HB:", signif(diag(HB), 4), "\n")
print(signif(eigen(HA, symmetric = TRUE)$values, 4))
J <- numDeriv::jacobian(cen$to_u, pt)
cat("J finite:", all(is.finite(J)), "\n")
print(signif(J, 3))
cat("to_u(pt) vs p_ref:", signif(cen$to_u(pt) - as.numeric(tab$p_ref), 3), "\n")

# Scratch (lane dcorpus, helper a): at a case's reference point, the SEs
# of fc_se_from_H() (inverse restricted to the identified parameters)
# against the Moore-Penrose inverse of the whole Hessian, and the
# package's own SEs.
#   bash dev/fitcorpus/rscript.sh dev/dcorpus-a-pinv.R <id>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases(a[1])[[1]]
d <- cs$data(cs$seed)
fit <- suppressWarnings(suppressMessages(cs$fit(d)))
keys <- fc_outer_keys(fit)
tab <- fc_read_tsv(file.path("dev/fitcorpus/data/refs", paste0(a[1], ".tsv")))
p <- as.numeric(tab$p_ref[tab$outer])
H <- fc_hess_ad(fit$obj, p)
s1 <- fc_se_from_H(H, keys)$se
ev <- eigen(H, symmetric = TRUE)
keep <- ev$values > 1e-9 * max(ev$values)
V <- ev$vectors[, keep] %*% diag(1 / ev$values[keep], sum(keep)) %*%
  t(ev$vectors[, keep])
s2 <- sqrt(pmax(diag(V), 0))
sp <- suppressWarnings(fc_pkg_se(fit))[keys]
print(data.frame(key = keys, restricted = s1, pinv = s2, package = sp),
      digits = 6)

# Scratch (lane dcorpus, helper a): both reference Hessians of a case at
# its reference point, their eigenvalues and the largest entry gap.
#   bash dev/fitcorpus/rscript.sh dev/dcorpus-a-hess.R <id>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases(a[1])[[1]]
d <- cs$data(cs$seed)
fit <- suppressWarnings(suppressMessages(cs$fit(d)))
tab <- fc_read_tsv(file.path("dev/fitcorpus/data/refs", paste0(a[1], ".tsv")))
p <- as.numeric(tab$p_ref[tab$outer])
cat("fn at ref", format(fit$obj$fn(p), digits = 12), "\n")
HA <- fc_hess_ad(fit$obj, p)
HB <- fc_hess_fn(fit$obj, p)
cat("eigen A:", format(eigen(HA, TRUE)$values, digits = 4), "\n")
cat("eigen B:", format(eigen(HB, TRUE)$values, digits = 4), "\n")
cat("max |HA - HB| / max |HA|:", max(abs(HA - HB)) / max(abs(HA)), "\n")
print(signif(HA, 4)); print(signif(HB, 4))
# the objective along each coordinate: central first differences against
# the AD gradient, at several steps
g <- as.numeric(fit$obj$gr(p))
for (j in seq_along(p)) for (h in c(1e-2, 1e-3, 1e-4, 1e-5, 1e-6)) {
  u <- p; l <- p
  u[j] <- u[j] + h; l[j] <- l[j] - h
  cat(sprintf("coord %d h %g: fd %.6g ad %.6g  f+ %.12g f- %.12g\n", j, h,
              (fit$obj$fn(u) - fit$obj$fn(l)) / (2 * h), g[j],
              fit$obj$fn(u), fit$obj$fn(l)))
}

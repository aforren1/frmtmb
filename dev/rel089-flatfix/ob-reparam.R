# rel089 flat fix, tier findings item 2a: why test-se-reparam.R's
# degree-8 fit with (1 | g) reads flat on OpenBLAS: whether the
# standard-error check ran at the fit (se_check_at_fit(): 11 parameters,
# so at least 4 * 11 / 0.25 = 176 evaluations), and the design re-read
# with the sd at its boundary held out.
#   Rscript dev/rel089-flatfix/ob-reparam.R > log
source("dev/rel089-flatfix/probe-lib.R")
defs(file.path(tt, "test-se-reparam.R"))
r <- reparam_edge_fit(8, 1)
f <- r$value
cat("evals", f$opt$evals, " at fit:", ns$se_check_at_fit(f),
    " se_fit_an at cert:", !is.null(f$cache$se_fit_an), " level", f$cert$level, "\n")
on <- ns$outer_par_names(f)
for (hold in list(integer(0), which(grepl("^theta", on)))) {
  free <- setdiff(seq_along(on), hold)
  dz <- ns$cert_flat_design(f, free)
  r2 <- ns$cert_flat_read(dz$H, dz$E)
  cat("held out:", paste(on[hold], collapse = ","), " design re-read run", r2$run,
      " ratio", signif(r2$ratio, 3), " asym", signif(r2$asym, 3), "\n")
  # where the asymmetry sits
  E <- dz$E; A <- abs(dz$H)
  i <- which(E == max(E), arr.ind = TRUE)[1, ]
  cat("   largest |H - t(H)| / 2 at", paste(i, collapse = ","), signif(max(E), 3),
      " of entries", signif(A[i[1], i[2]], 3), signif(A[i[2], i[1]], 3), "\n")
}
cat("REPARAM DONE\n")

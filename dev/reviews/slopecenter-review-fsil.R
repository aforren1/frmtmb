# Review of lane slopecenter: autoscale = FALSE fits that stop short,
# warned or silent, before and after, from the lane's own logs (grids
# and out-of-sample). The outer Hessian, se_edge_cor() and the headroom
# change for every fit with a centered slope whatever autoscale is, so
# a short F fit can gain or lose its warning.
lg <- "dev/slopecenter-log"
rd <- function(f) read.delim(file.path(lg, f), stringsAsFactors = FALSE)
cmp <- function(b, a, key, label) {
  k <- do.call(paste, b[key]); ka <- do.call(paste, a[key])
  a <- a[match(k, ka), ]
  ref <- pmax(b$ll_ref, a$ll_ref, b$ll_T, a$ll_T, b$ll_D, a$ll_D,
              b$ll_F, a$ll_F, na.rm = TRUE)
  shb <- ref - b$ll_F > 1e-3
  sha <- ref - a$ll_F > 1e-3
  cat(sprintf("%-14s n %4d | F short before %3d (silent %3d) after %3d (silent %3d) | lost warning %d, gained %d | F at max warned before %d after %d\n",
              label, nrow(b), sum(shb, na.rm = TRUE),
              sum(shb & b$w_F == 0, na.rm = TRUE), sum(sha, na.rm = TRUE),
              sum(sha & a$w_F == 0, na.rm = TRUE),
              sum(shb & sha & b$w_F > 0 & a$w_F == 0, na.rm = TRUE),
              sum(shb & sha & b$w_F == 0 & a$w_F > 0, na.rm = TRUE),
              sum(!shb & b$w_F > 0, na.rm = TRUE),
              sum(!sha & a$w_F > 0, na.rm = TRUE)))
  i <- which(shb & sha & b$w_F > 0 & a$w_F == 0)
  if (length(i)) print(head(cbind(b[i, key], short = signif(ref[i] - a$ll_F[i], 3)), 20))
}
for (g in c("calib-gau", "calib-pois", "calib2-gau", "calib2-pois")) {
  b <- rd(paste0(g, "-before.tsv")); a <- rd(paste0(g, "-after2.tsv"))
  cmp(b, a, c("design", "c0", "r", "fam", "form", "seed"), g)
}
b <- rd("oos-before.tsv"); a <- rd("oos-final.tsv")
cmp(b, a, c("design", "seed"), "oos")

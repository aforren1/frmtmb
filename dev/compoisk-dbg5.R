# Lane compoisk: the mean form at a small mean and a tiny nu, where the
# final accuracy table shows a wrong rate.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
ns <- asNamespace("frmtmb")
R <- readRDS(file.path(compoisk_wt, "dev/compoisk-out/ref.rds"))
for (p in list(c(0.1, 1e-4), c(0.5, 1e-3), c(1, 1e-4), c(0.001, 1e-4))) {
  i <- which(vapply(R$out, function(o) !is.null(o) && o$mu == p[1] && o$nu == p[2], TRUE))[1]
  ll <- ns$cmp_solve(log(p[1]), p[2])
  s <- ns$cmp_sums(ll, p[2], 0, -1, 1, 2L)
  s2 <- ns$cmp_sums(ll, p[2], 0, -1, 1, 2L, count_only = TRUE)
  cat(sprintf("mean %g nu %g: llam %.15g ref %.15g | E %.15g E(count_only) %.15g V %.4g\n",
              p[1], p[2], ll, R$out[[i]]$mean$llam, s$der[[1]][1, 1], s2$der[[1]][1, 1],
              s$der[[2]][1, 1]))
}

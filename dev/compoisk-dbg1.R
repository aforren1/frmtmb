# Lane compoisk: the mean-form points where the accuracy table flags
# an error or a non-finite derivative (dev/compoisk-out/acc-after.rds).
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(RTMB))
ns <- asNamespace("frmtmb")
A <- readRDS(file.path(compoisk_wt, "dev/compoisk-out/acc-after.rds"))
R <- readRDS(file.path(compoisk_wt, "dev/compoisk-out/ref.rds"))
bad <- A[which((A$m_lpmf > 1e-10 | A$m_lS > 1e-10 | A$m_gfd > 1e-6 |
            !(A$m_fin %in% TRUE)) & !is.na(A$m_lpmf)), ]
print(bad[, c("i", "mu", "nu", "m_lpmf", "m_lF", "m_lS", "m_gfd", "m_fin")])
for (k in seq_len(nrow(bad))) {
  o <- R$out[[bad$i[k]]]
  mu <- o$mu; nu <- o$nu
  ll <- ns$cmp_solve(log(mu), nu)
  s <- ns$cmp_sums(ll, nu, 0, -1, 1, 2L)
  cat(sprintf("\nmu %g nu %g: llam new %.15g ref %.15g | mean at new %.15g | var %.3e\n",
              mu, nu, ll, o$mean$llam, s$der[[1]][1, 1], s$der[[2]][1, 1]))
  cat("ys", o$ys, "\n lp new ", format(ns$cmp_lpmf(o$ys, ll, nu), digits = 15),
      "\n lp ref ", format(o$mean$lpmf, digits = 15), "\n")
  cm <- ns$fam_compois()
  G2 <- function(p) sum(cm$lpdf(o$ys, list(mu = exp(p[1]), nu = p[2]), NULL))
  q0 <- c(log(mu), nu)
  F <- MakeTape(G2, q0)
  J <- F$jacfun(); H <- J$jacfun(); T3 <- H$jacfun()
  cat(" grad", J(q0), "\n hess", H(q0), "\n t3", T3(q0), "\n")
  for (h in c(1e-4, 1e-6, 1e-8)) {
    hh <- h * pmax(1, abs(q0))
    fd <- vapply(1:2, function(j) {
      e <- c(0, 0); e[j] <- hh[j]
      (G2(q0 + e) - G2(q0 - e)) / (2 * hh[j])
    }, 0)
    cat(" fd h", h, ":", fd, "\n")
  }
}

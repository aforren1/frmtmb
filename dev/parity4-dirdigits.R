# dirichlet()'s log density (written-out lgamma() form) on the tape and
# on doubles, against 256 bits, K = 3, at phi 1e2 to 1e8. 20 draws a
# cell from the Dirichlet itself, rows renormalized so they sum to 1 to
# the doubles; the reference reads the same doubles. Seed 20261205.
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(20261205)
fam <- dirichlet()
prec <- 256
fam3 <- frmtmb:::fam_dirichlet_impl(c("a", "b", "c"), 1L)
rows <- list()
for (phi in 10^seq(2, 8, by = 1)) {
  p <- c(0.2, 0.3, 0.5)
  g <- matrix(stats::rgamma(60, rep(p * phi, each = 20)), 20)
  y <- g / rowSums(g)
  eta <- log(p[2:3] / p[1])
  dp <- list(mub = eta[1], muc = eta[2], phi = phi)
  names(dp)[1:2] <- fam3$dpars[1:2]
  dbl <- fam3$lpdf(y, dp, list())
  F <- RTMB::MakeTape(function(th) {
    d <- dp
    d[[1]] <- th[1] + 0 * y[, 1]
    d[[2]] <- th[2] + 0 * y[, 1]
    d$phi <- th[3]
    fam3$lpdf(y, d, list())
  }, c(eta, phi))
  tp <- F(c(eta, phi))
  PHI <- mpfr(phi, prec)
  E <- mpfr(c(0, eta), prec)
  P <- exp(E) / sum(exp(E))
  ref <- vapply(seq_len(nrow(y)), function(i) {
    Y <- mpfr(y[i, ], prec)
    as.numeric(lgamma(PHI) - sum(lgamma(PHI * P)) + sum((PHI * P - 1) * log(Y)))
  }, 0)
  sc <- pmax(1, abs(ref))
  rows[[length(rows) + 1L]] <- data.frame(phi = phi,
    tape = max(abs(tp - ref) / sc), dbl = max(abs(dbl - ref) / sc))
}
print(format(do.call(rbind, rows), digits = 2), row.names = FALSE)
cat("DONE\n")

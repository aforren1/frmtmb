# Which z puts the bd0 deviance form 1.4e-14 off at phi 316, p 0.7?
# Sources the prototype's functions without running its table.
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
src <- readLines("dev/parity4-bd0proto.R")
stop_at <- grep("^prec <- 256", src)
eval(parse(text = src[seq_len(stop_at)]))
pair <- function(p) {
  if (p >= 0.5) c(p, 1 - p) else { q <- 1 - p; c(1 - q, q) }
}
ref_ld <- function(z, zc, p, q, phi) {
  Z <- mpfr(z, prec); ZC <- mpfr(zc, prec)
  PHI <- mpfr(phi, prec); A <- mpfr(p, prec) * PHI; B <- mpfr(q, prec) * PHI
  as.numeric(lgamma(A + B) - lgamma(A) - lgamma(B) + (A - 1) * log(Z) +
               (B - 1) * log(ZC))
}
bd0_ref <- function(x, m) {
  X <- mpfr(x, prec); M <- mpfr(m, prec)
  as.numeric(X * log(X / M) + M - X)
}
phi <- 10^2.5
pq <- pair(0.7)
z0 <- c(1e-300, 1e-100, 1e-20, 1e-8, 1e-3, 0.1, 0.5, 0.9, 1 - 1e-3, 1 - 1e-9)
zz <- t(vapply(z0, pair, numeric(2)))
ref <- ref_ld(zz[, 1], zz[, 2], pq[1], pq[2], phi)
got <- dev2(zz[, 1], zz[, 2], pq[1], pq[2], phi)
print(data.frame(z = zz[, 1], ref = ref, err = (got - ref) / pmax(1, abs(ref))))
x <- c(1e-300, 1e-100, 1e-20, 1e-8, 1e-3, 0.1)
cat("bd0(p, z) rel err at small z:\n")
print((bd0_ad(pq[1], x) - bd0_ref(pq[1], x)) / bd0_ref(pq[1], x))
for (nm in c("p", "q")) {
  pp <- if (nm == "p") pq[1] else pq[2]
  lb <- lgamma_binet_any(pp * phi)
  lr <- { X <- mpfr(pp * phi, prec)
    as.numeric(lgamma(X) - (X - 0.5) * log(X) + X - log(2 * Rmpfr::Const("pi", prec)) / 2) }
  cat(nm, "binet", lb, "ref", lr, "err", lb - lr, "\n")
}

# Reviewer of lane smallsilent, fix round 1 (6084, switch at 600): the
# GEV and Frechet tape log survivor on [590, 710], value, gradient and
# Hessian against a 512-bit Rmpfr reference of the exact
# log(1 - exp(-exp(-w))) (central differences), at xi near 0 of both
# signs. The base run saves its tape values; the lane run compares.
#   Rscript smallsilent-rv-ls600.R <lane|base>
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(Rmpfr)})
D <- "C:/Users/adf44/source/r/frmtmb-wt-smallsilent/dev/reviews"
cat("arm", arm, "lib", dirname(find.package("frmtmb")), "\n")
P <- 512
fam <- gen_extreme_value()
fr <- frechet()
mkg <- function(p) list(mu = p[1], sigma = exp(p[2]), xi = expm1(p[3]),
                        .eta_mu = p[1], .eta_sigma = p[2], .eta_xi = p[3])
lsurv <- function(w) log(-expm1(-exp(-w)))
ref_gev <- function(y, p) {
  xi <- expm1(p[[3]])
  x <- (y - p[[1]]) / exp(p[[2]])
  h <- if (asNumeric(abs(p[[3]])) == 0) x else log1p(xi * x) / xi
  lsurv(h)
}
ref_fre <- function(q, p) {
  nu <- 1 + exp(p[[2]])
  lsurv(nu * (log(q) - p[[1]] + lgamma(1 - 1 / nu)))
}
ref_all <- function(f, y, p0) {
  pm <- lapply(p0, mpfr, precBits = P)
  ym <- mpfr(y, P)
  k <- length(p0)
  e1 <- mpfr(1e-40, P)
  g <- vapply(seq_len(k), function(i) {
    pp <- pm; pq <- pm
    pp[[i]] <- pp[[i]] + e1; pq[[i]] <- pq[[i]] - e1
    asNumeric((f(ym, pp) - f(ym, pq)) / (2 * e1))
  }, 1)
  e2 <- mpfr(1e-30, P)
  H <- matrix(0, k, k)
  for (i in seq_len(k)) for (j in seq_len(k)) {
    sh <- function(si, sj) {
      pp <- pm
      pp[[i]] <- pp[[i]] + si * e2
      pp[[j]] <- pp[[j]] + sj * e2
      f(ym, pp)
    }
    H[i, j] <- asNumeric((sh(1, 1) - sh(1, -1) - sh(-1, 1) + sh(-1, -1)) /
                           (4 * e2 * e2))
  }
  list(v = asNumeric(f(ym, pm)), g = g, h = H)
}
rel <- function(a, b) max(abs(a - b)) / max(abs(b))
xs <- seq(590, 710, by = 1)
out <- list()
for (xi in c(0, 1e-8, -1e-8, 1e-6, -1e-6, 1e-4, -1e-4)) {
  p0 <- c(0, 0, log1p(xi))
  nf <- 0L; ev <- eg <- eh <- 0; vals <- numeric(0)
  for (x in xs) {
    tp <- RTMB::MakeTape(function(p) fam$lccdf(x, mkg(p), list()), p0)
    v <- tp(p0); g <- tp$jacobian(p0); h <- tp$jacfun()$jacobian(p0)
    vals <- c(vals, v)
    if (!all(is.finite(c(v, g, h)))) { nf <- nf + 1L; next }
    r <- ref_all(ref_gev, x, p0)
    ev <- max(ev, rel(v, r$v)); eg <- max(eg, rel(g, r$g))
    eh <- max(eh, rel(h, r$h))
  }
  out[[paste0("gev", xi)]] <- vals
  cat(sprintf("GEV xi %-6g x 590..710 (121): nonfinite %d | max rel value %.2e gradient %.2e Hessian %.2e\n",
              xi, nf, ev, eg, eh))
}
p0 <- c(0, log(2 - 1))
nf <- 0L; ev <- eg <- eh <- 0; vals <- numeric(0)
for (w in xs) {
  q <- exp(w / 2) / gamma(1 - 1 / 2)
  f <- function(p) fr$lccdf(q, list(mu = exp(p[1]), nu = 1 + exp(p[2]),
                                    .eta_mu = p[1], .eta_nu = p[2]), list())
  tp <- RTMB::MakeTape(f, p0)
  v <- tp(p0); g <- tp$jacobian(p0); h <- tp$jacfun()$jacobian(p0)
  vals <- c(vals, v)
  if (!all(is.finite(c(v, g, h)))) { nf <- nf + 1L; next }
  r <- ref_all(ref_fre, q, p0)
  ev <- max(ev, rel(v, r$v)); eg <- max(eg, rel(g, r$g))
  eh <- max(eh, rel(h, r$h))
}
out[["frechet"]] <- vals
cat(sprintf("FRECHET w 590..710 (121): nonfinite %d | max rel value %.2e gradient %.2e Hessian %.2e\n",
            nf, ev, eg, eh))
saveRDS(out, file.path(D, paste0("smallsilent-rv-ls600-", arm, ".rds")))
ob <- file.path(D, "smallsilent-rv-ls600-base.rds")
if (arm == "lane" && file.exists(ob)) {
  b <- readRDS(ob)
  for (nm in names(out)) {
    fin <- is.finite(b[[nm]])
    cat(sprintf("VALUE %-9s base finite %d of 121, lane identical to base there %d\n",
                nm, sum(fin), sum(out[[nm]][fin] == b[[nm]][fin])))
  }
}
cat("done\n")

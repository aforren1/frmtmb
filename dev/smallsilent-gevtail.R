# Lane smallsilent, items 6062 and 6084: the GEV's tape log density far
# into its tails, and its tape log survivor far above the location at xi
# near 0, against exact references.
#   Rscript dev/smallsilent-gevtail.R <base|lane>
a <- commandArgs(trailingOnly = TRUE)
lanelib <- "C:/Users/adf44/source/r/wt-smallsilent-lib"
base <- "C:/Users/adf44/source/r/rellib-r23"
ulib <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(if (a[1] == "lane") lanelib, base, ulib))
suppressPackageStartupMessages({library(RTMB); library(frmtmb)})
cat("lib", dirname(find.package("frmtmb")), "\n")
fam <- gen_extreme_value()
tapev <- function(slot, y, mu, ls, xi) {
  p <- c(mu, ls, log1p(xi))
  tp <- RTMB::MakeTape(function(p) {
    fam[[slot]](y, list(mu = p[1], sigma = exp(p[2]), xi = expm1(p[3]),
                        .eta_sigma = p[2], .eta_xi = p[3]), list())
  }, p)
  list(v = tp(p), g = as.vector(tp$jacobian(p)),
       h = tp$jacfun()$jacobian(p))
}
# exact log survivor from h = log1p(xi x) / xi on doubles, which is
# accurate to a few ulps at every x inside the support
exact_lccdf <- function(x, xi) {
  h <- if (xi == 0) x else log1p(xi * x) / xi
  e <- exp(-h)
  if (e < 1e-8) -h - e / 2 else log(-expm1(-e))
}

cat("\n## 6062: lpdf at mu 0, sigma 1 against evd::dgev\n")
n_off <- 0
n_all <- 0
for (xi in c(-0.9, -0.5, -0.2, 0.2, 0.5, 1)) {
  xs <- if (xi < 0) -10^seq(0, 20, by = 0.5) else 10^seq(0, 40, by = 1)
  for (x in xs) {
    v <- tapev("lpdf", x, 0, 0, xi)
    e <- evd::dgev(x, 0, 1, xi, log = TRUE)
    off <- is.finite(e) && abs(v$v - e) > 1e-6 * max(1, abs(e))
    n_all <- n_all + 1
    n_off <- n_off + off
    if (off || x %in% c(-1e19, 1e17, -1e10, 1e10)) {
      cat(sprintf("xi %5.2f x %10.3g tape %13.6g evd %13.6g grad %s%s\n",
                  xi, x, v$v, e, paste(signif(v$g, 3), collapse = " "),
                  if (off) " <== off" else ""))
    }
  }
}
cat(sprintf("LPDF_OFF %d of %d\n", n_off, n_all))

cat("\n## 6084: lccdf at mu 0.3, sigma exp(-0.2), xi near 0\n")
tab <- list()
n_rows <- 0
worst <- 0
for (xi in c(-1e-4, -1e-8, -1e-12, 0, 1e-12, 1e-8, 1e-4)) {
  hi <- min(if (xi < 0) -1 / xi else 1e12, 1e12)
  xs <- c(seq(1, 60, length.out = 60), 10^seq(2, 12, by = 0.05), 694.5,
          744.8)
  if (xi < 0) xs <- c(xs, hi - c(1e-6, 1e-3, 1) / abs(xi))
  xs <- xs[xi * xs > -1 & xs <= hi]
  for (x in xs) {
    r <- tapev("lccdf", 0.3 + exp(-0.2) * x, 0.3, -0.2, xi)
    n_rows <- n_rows + 1
    bad <- !all(is.finite(c(r$v, r$g, r$h)))
    ex <- exact_lccdf(x, xi)
    rel <- abs(r$v - ex) / max(1, abs(ex))
    if (is.finite(rel)) worst <- max(worst, rel)
    key <- sprintf("v %s g %s h %s",
                   paste(unique(r$v[!is.finite(r$v)]), collapse = ","),
                   paste(unique(r$g[!is.finite(r$g)]), collapse = ","),
                   paste(unique(r$h[!is.finite(r$h)]), collapse = ","))
    if (bad) tab[[key]] <- c(tab[[key]], x)
  }
}
for (k in names(tab)) {
  cat(sprintf("NONFINITE %-30s rows %3d, x from %.4g to %.4g\n", k,
              length(tab[[k]]), min(tab[[k]]), max(tab[[k]])))
}
cat(sprintf("LCCDF rows %d nonfinite %d worst finite rel err %.3g\n",
            n_rows, sum(lengths(tab)), worst))
for (x in c(694.5, 744.8, 1e4, 1e12)) {
  r <- tapev("lccdf", 0.3 + exp(-0.2) * x, 0.3, -0.2, 1e-8)
  cat(sprintf("xi 1e-8 x %8.4g tape %.10g exact %.10g grad %s\n", x, r$v,
              exact_lccdf(x, 1e-8), paste(signif(r$g, 6), collapse = " ")))
}
cat("\ndone\n")

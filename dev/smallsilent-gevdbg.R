# Lane smallsilent: which (xi, x) rows of dev/smallsilent-gevtail.R's
# lccdf scan are left non-finite or least exact.
#   Rscript dev/smallsilent-gevdbg.R <base|lane>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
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
exact_lccdf <- function(x, xi) {
  h <- if (xi == 0) x else log1p(xi * x) / xi
  e <- exp(-h)
  if (e < 1e-8) -h - e / 2 else log(-expm1(-e))
}
rows <- NULL
for (xi in c(-1e-4, -1e-8, -1e-12, 0, 1e-12, 1e-8, 1e-4)) {
  hi <- min(if (xi < 0) -1 / xi else 1e12, 1e12)
  xs <- c(seq(1, 60, length.out = 60), 10^seq(2, 12, by = 0.05), 694.5,
          744.8)
  if (xi < 0) xs <- c(xs, hi - c(1e-6, 1e-3, 1) / abs(xi))
  xs <- xs[xi * xs > -1 & xs <= hi]
  for (x in xs) {
    r <- tapev("lccdf", 0.3 + exp(-0.2) * x, 0.3, -0.2, xi)
    ex <- exact_lccdf(x, xi)
    rows <- rbind(rows, data.frame(xi = xi, x = x, v = r$v, ex = ex,
      rel = abs(r$v - ex) / max(1, abs(ex)),
      fin = all(is.finite(c(r$v, r$g, r$h)))))
  }
}
print(rows[!rows$fin, ])
o <- order(-rows$rel)
print(head(rows[o, ], 12), digits = 12)

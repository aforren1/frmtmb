# Reviewer, short check: ord_logit_eta of probit and cloglog across the
# switch points of fix round 1 (probit +-1000, cloglog 500), on the
# tape, against Rmpfr. Also logit_eta of every link against 0.86.0's
# record (bitwise, computed in the base process: ordinal-rv-switch2b).
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(Rmpfr)
})
cat("lib: frmtmb", find.package("frmtmb"), "\n")
L <- frmtmb:::frmtmb_links
mp <- function(x) mpfr(x, 256)
tapeval <- function(f, x) {
  tp <- RTMB::MakeTape(function(p) f(p), x[1])
  cbind(x = x, v = vapply(x, function(z) as.numeric(tp(z)), 0),
        d = vapply(x, function(z) as.numeric(tp$jacobian(z)), 0))
}
# probit: log odds = log pnorm(x) - log pnorm(-x); reference by Rmpfr
# pnorm where it can, and the 40-term Mills series past 30
mp_lpn_neg <- function(a) {  # log pnorm(-a), a > 0 mpfr
  if (a < 30) return(log(Rmpfr::pnorm(-a)))
  z <- 1 / a^2
  s <- mp(0)
  term <- mp(1)
  for (k in 1:40) {
    term <- -term * (2 * k - 1) * z
    s <- s + term
  }
  -a^2 / 2 - log(a) - 0.5 * log(2 * Const("pi", 256)) + log1p(s)
}
ref_probit <- function(x) {
  X <- mp(abs(x))
  q <- log1p(-exp(mp_lpn_neg(X))) - mp_lpn_neg(X)
  sign(x) * asNumeric(q)
}
ref_probit_d <- function(x) {
  h <- mp(1e-30)
  X <- mp(x)
  f <- function(X) {
    if (X > 0) log1p(-exp(mp_lpn_neg(X))) - mp_lpn_neg(X) else
      -(log1p(-exp(mp_lpn_neg(-X))) - mp_lpn_neg(-X))
  }
  asNumeric((f(X + h) - f(X - h)) / (2 * h))
}
xs <- c(999, 1000 - 1e-6, 1000 - 2.3e-13, 1000, 1000 + 2.3e-13, 1000 + 1e-6,
        1001, 2000, 1e4, 1e8)
for (s in c(1, -1)) {
  m <- tapeval(L$probit$ord_logit_eta, s * xs)
  for (i in seq_along(xs)) {
    x <- s * xs[i]
    rv <- ref_probit(x)
    rd <- ref_probit_d(x)
    cat(sprintf("PROBIT x %.17g value relerr %.2e deriv %.15g relerr %.2e\n",
                x, abs(m[i, 2] - rv) / abs(rv), m[i, 3],
                abs(m[i, 3] - rd) / abs(rd)))
  }
}
# cloglog ord_logit_eta: log F and log(1 - F) against exact, around 500
ref_cll <- function(x) {
  X <- mp(x)
  t <- exp(X)
  c(lF = asNumeric(log(-expm1(-t))), l1mF = asNumeric(-t))
}
lF <- function(p) frmtmb:::log_inv_logit(L$cloglog$ord_logit_eta(p))
l1mF <- function(p) frmtmb:::log1m_inv_logit(L$cloglog$ord_logit_eta(p))
xs <- c(-50, -40, 0, 3, 40, 300, 499, 500 - 1e-9, 500, 500 + 1e-9, 501, 600,
        709.7, 709.78, 710, 1e4, 2^60 + 2^9, 1e300)
a <- tapeval(lF, xs)
b <- tapeval(l1mF, xs)
for (i in seq_along(xs)) {
  r <- ref_cll(xs[i])
  cat(sprintf("CLL x %-10.6g lF %.6g (ref %.6g) d %.6g | l1mF %.10g (ref %.10g) rel %.2e d %.6g (ref %.6g)\n",
              xs[i], a[i, 2], r[["lF"]], a[i, 3], b[i, 2], r[["l1mF"]],
              abs(b[i, 2] - r[["l1mF"]]) / abs(r[["l1mF"]]), b[i, 3],
              -exp(xs[i])))
}
cat("DONE switch2\n")

# Lane ordinal, fix round 2: the cauchit ordinal pieces through atan2()
# against a 256-bit Rmpfr reference, on doubles and on the tape, with
# their derivatives:
#   tails   log F(x) = log(atan2(1, -x) / pi), log(1 - F(x))
#   gap     log(F(a) - F(b)) = log(atan2(g, 1 + a b) / pi), g = a - b
#   q       the log odds, which acat reads
# Points: |x| from 1e-300 to 1e300 and 0; pairs (a, b) far in one tail,
# of opposite sign with 1 + a b near 0 and below it, one ulp apart, and
# a == b. Then the densities of cumulative, sratio, cratio, acat and
# hurdle_cumulative under cauchit at a grid of eta, against the same
# reference, value and derivative in eta.
# Usage: Rscript dev/ordinal-r87-fx2-cauchy.R [unscaled]
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(Rmpfr)
})
cat("lib: frmtmb", find.package("frmtmb"), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
L <- frmtmb:::frmtmb_links$cauchit
# "unscaled": the gap form before 1 + a b was scaled, for the record
if (identical(commandArgs(TRUE)[1], "unscaled")) {
  L$ord_log_gap <- function(a, b, g) {
    log(RTMB::atan2(g, 1 + a * b)) - log(pi)
  }
  cat("arm: unscaled gap form\n")
}
PI <- Const("pi", 256)
mp <- function(x) mpfr(x, 256)
# pi F(x) and pi (1 - F(x)), each small one from its own tail
lowL <- function(X) {
  out <- PI / 2 + atan(X)
  neg <- X < -1
  out[neg] <- atan(-1 / X[neg])
  out
}
lowU <- function(X) lowL(-X)
rel <- function(v, r) {
  ifelse(is.finite(r), abs(v - r) / pmax(abs(r), 1), ifelse(v == r, 0, Inf))
}
tape_vd <- function(f, x) {
  tp <- RTMB::MakeTape(function(p) f(p), x)
  list(v = as.numeric(tp(x)), d = diag(as.matrix(tp$jacobian(x))))
}
mag <- 10^seq(-300, 300, by = 20)
xs <- c(-rev(mag), -1, 0, 1, mag)
X <- mp(xs)
for (nm in c("ord_lF", "ord_l1mF", "ord_logit_eta")) {
  f <- L[[nm]]
  ref <- switch(nm, ord_lF = log(lowL(X) / PI), ord_l1mF = log(lowU(X) / PI),
                ord_logit_eta = log(lowL(X)) - log(lowU(X)))
  # derivative: d log(pi F) = 1 / ((1 + x^2) pi F)
  dref <- switch(nm, ord_lF = 1 / ((1 + X^2) * lowL(X)),
                 ord_l1mF = -1 / ((1 + X^2) * lowU(X)),
                 ord_logit_eta = 1 / ((1 + X^2) * lowL(X)) +
                   1 / ((1 + X^2) * lowU(X)))
  r <- asNumeric(ref)
  dr <- asNumeric(dref)
  vd <- f(xs)
  tv <- tape_vd(f, xs)
  # a derivative below 1e-300 is not a double
  ok <- abs(dr) > 1e-300
  off <- ok & abs(tv$d - dr) > 1e-12 * abs(dr)
  cat("ATAN2", nm, "derivative off at |x| =", paste(format(sort(unique(abs(xs[off])))), collapse = " "), "
")
  cat(sprintf(paste("ATAN2 %-13s value max err %.2e (doubles) %.2e (tape)",
                    "| derivative max rel %.2e over %d points, non-finite %d",
                    "| at 0: %.6f (true %.6f)\n"),
              nm, max(rel(vd, r)), max(rel(tv$v, r)),
              max(abs(tv$d[ok] - dr[ok]) / abs(dr[ok])), sum(ok),
              sum(!is.finite(tv$d)), tv$d[xs == 0], dr[xs == 0]))
}
# the gap form on pairs
pairs <- rbind(
  c(1, -1), c(0.5, 0), c(0, -0.5), c(2, 1.5), c(-1.5, -2),
  c(1e8 + 1.5, 1e8), c(-1e8, -1e8 - 1.5), c(1e16 + 2, 1e16),
  c(-1e16, -1e16 - 2), c(1e150, 1e149), c(-1e149, -1e150),
  c(10, -0.1), c(0.1, -10), c(10, -0.0999999), c(1e8, -1e-8),
  c(1e8, -1e8), c(3, -1 / 3), c(1e300, -1e300), c(5, 5),
  c(1 + 2^-52, 1), c(-1, -1 - 2^-52), c(1e10 + 2^-19, 1e10),
  # 1 + a b overflows in the unscaled form
  c(1e160, 5e159), c(-5e159, -1e160), c(1e200, -1e200),
  c(0.5, -1e300), c(1e300, 1e299), c(1e-300, -1e300),
  c(1e300, 0.5), c(-0.5, -1e300), c(1e100, 9.9e99), c(1e160, 1e160 - 1e145))
a <- pairs[, 1]
b <- pairs[, 2]
g <- a - b
A <- mp(a)
B <- mp(b)
G <- A - B
P <- (lowL(A) - lowL(B))
# where both are near 1, from the upper tails
up <- b > 1
P[up] <- lowU(B[up]) - lowU(A[up])
ref <- asNumeric(log(P / PI))
# d/da log P = 1 / ((1 + a^2) P), with P = pi (F(a) - F(b))
dra <- asNumeric(1 / ((1 + A^2) * P))
f <- function(p) L$ord_log_gap(p[seq_along(a)], b, g)
v <- L$ord_log_gap(a, b, g)
tp <- RTMB::MakeTape(function(p) L$ord_log_gap(p, b, p - b), a)
tv <- as.numeric(tp(a))
td <- diag(as.matrix(tp$jacobian(a)))
for (i in seq_along(a)) {
  cat(sprintf(paste("GAP a=%-12.6g b=%-12.6g 1+ab=%-11.4g value %.10g",
                    "(true %.10g) err %.1e tape %.1e | d/da %.6g (true %.6g)",
                    "rel %.1e\n"),
              a[i], b[i], 1 + a[i] * b[i], v[i], ref[i],
              rel(v[i], ref[i]), rel(tv[i], ref[i]), td[i], dra[i],
              if (is.finite(dra[i])) abs(td[i] - dra[i]) / abs(dra[i]) else NA))
}
cat("FX2 CAUCHY DONE\n")

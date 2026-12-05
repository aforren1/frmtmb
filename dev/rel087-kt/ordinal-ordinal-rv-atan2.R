# Reviewer, short check round 2: cauchit's atan2 forms against Rmpfr.
# 1. ord_log_gap at an ordinary gap (thresholds 1.5 apart) far in one
#    tail, where 1 + a b overflows unless scaled away.
# 2. opposite signs, 1 + a b < 0; a tie; infinite arguments.
# 3. taped derivatives in eta and in the upper threshold, including
#    x = 0 and gaps near 0, against a 256-bit central difference.
# 4. the family densities: cumulative, sratio, cratio, acat cauchit
#    category values far out, doubles and tape.
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(Rmpfr)
})
cat("lib: frmtmb", find.package("frmtmb"), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
C <- frmtmb:::frmtmb_links$cauchit
P <- 256
mp <- function(x) mpfr(x, P)
PI <- Const("pi", P)
# exact log(F(a) - F(b)) for the Cauchy, a > b, read as one angle
ref_gap <- function(a, b) {
  A <- mp(a)
  B <- mp(b)
  # F(a) - F(b) = (atan(a) - atan(b)) / pi, at 256 bits with
  # atan(a) - atan(b) = atan((a - b) / (1 + a b)) (+ pi if 1 + ab < 0)
  den <- 1 + A * B
  ang <- atan((A - B) / den)
  if (den < 0) ang <- ang + PI
  asNumeric(log(ang / PI))
}
cat("== 1. ordinary gap 1.5, far in one tail\n")
for (x in c(1e8, 1e100, 1e150, 1e153, 1e154, 1.5e154, 1e155, 1e160, 1e200,
            1e300)) {
  for (sg in c(1, -1)) {
    a <- sg * x + 1.5
    b <- sg * x
    if (a == b) next
    g <- 1.5
    v <- C$ord_log_gap(a, b, g)
    r <- ref_gap(a, b)
    cat(sprintf("GAP a=%-9.3g g=1.5 lane %.12g ref %.12g relerr %.2e\n",
                b, v, r, abs(v - r) / abs(r)))
  }
}
cat("== 2. opposite signs, tie, infinities\n")
pairs <- list(c(1, -1), c(1e8, -1e8), c(1e154, -1e154), c(1e300, -1e300),
              c(0.5, -1e300), c(1e300, 0.5), c(5, 5), c(1e16 + 2, 1e16))
for (p in pairs) {
  v <- C$ord_log_gap(p[1], p[2], p[1] - p[2])
  r <- if (p[1] == p[2]) -Inf else ref_gap(p[1], p[2])
  cat(sprintf("PAIR a=%.6g b=%.6g lane %.12g ref %.12g\n", p[1], p[2], v, r))
}
for (x in c(Inf, -Inf)) {
  cat(sprintf("INF x=%g lF %g l1mF %g logit %g\n", x, C$ord_lF(x),
              C$ord_l1mF(x), C$ord_logit_eta(x)))
}
cat(sprintf("INF gap(Inf, 0, Inf) %g  gap(0, -Inf, Inf) %g\n",
            C$ord_log_gap(Inf, 0, Inf), C$ord_log_gap(0, -Inf, Inf)))
cat("== 3. taped derivatives\n")
# d/deta and d/dtau_hi of log(F(t2 - eta) - F(t1 - eta)), gap formed
# from the thresholds as ord_cum_cat_lp() does
f_lane <- function(p) {
  # p = (eta, t1, t2)
  C$ord_log_gap(p[3] - p[1], p[2] - p[1], p[3] - p[2])
}
tp <- RTMB::MakeTape(f_lane, c(0, -1, 1))
f_ref <- function(eta, t1, t2) {
  A <- t2 - eta
  B <- t1 - eta
  den <- 1 + A * B
  ang <- atan((A - B) / den)
  if (den < 0) ang <- ang + PI
  log(ang / PI)
}
h <- mp(1e-40)
cases <- list(c(0, -1, 1), c(-1, -1, 1), c(1, -1, 1), c(0, 0, 1e-10),
              c(0, -1e-10, 1e-10), c(1e8, -1, 1), c(-1e8, -1, 1),
              c(1e150, -1, 1), c(0.3, 0.3, 0.3 + 2^-40))
for (cc in cases) {
  E <- mp(cc[1]); T1 <- mp(cc[2]); T2 <- mp(cc[3])
  de <- asNumeric((f_ref(E + h, T1, T2) - f_ref(E - h, T1, T2)) / (2 * h))
  dt <- asNumeric((f_ref(E, T1, T2 + h) - f_ref(E, T1, T2 - h)) / (2 * h))
  j <- as.numeric(tp$jacobian(cc))
  cat(sprintf("DER eta=%-8.3g t1=%-8.3g t2=%-10.4g d/deta %.10g (ref %.10g, rel %.1e) d/dt2 %.10g (ref %.10g, rel %.1e)\n",
              cc[1], cc[2], cc[3], j[1], de, abs(j[1] - de) / abs(de),
              j[3], dt, abs(j[3] - dt) / abs(dt)))
}
# the tails at 0 and around it
for (nm in c("ord_lF", "ord_l1mF", "ord_logit_eta")) {
  tt <- RTMB::MakeTape(function(x) C[[nm]](x), 0)
  xs <- c(-1e-300, 0, 1e-300, 1e-8, 1)
  ds <- vapply(xs, function(x) as.numeric(tt$jacobian(x)), 0)
  cat(sprintf("TAIL %-13s d at %s: %s\n", nm, paste(xs, collapse = ","),
              paste(format(ds, digits = 8), collapse = " ")))
}
cat("true: lF' = 1/(pi F (1+x^2)) = 0.636619772 at 0; l1mF' = -0.636619772;",
    "logit' = 1.273239545\n")
cat("== 4. family densities, cauchit, every category\n")
tau <- c(-1, 0.5, 2)
for (fn in c("cumulative", "sratio", "cratio", "acat")) {
  fam <- get(fn)("cauchit")
  raw <- if (fn == "cumulative") c(-1, log(1.5), log(1.5)) else tau
  worst <- 0
  nf <- 0
  for (eta in c(-1e300, -1e200, -1e160, -1e154, -1e100, -1e16, -1e8, 0,
                1e8, 1e16, 1e100, 1e154, 1e160, 1e200, 1e300)) {
    v <- fam$lpdf(1:4, list(mu = rep(eta, 4), disc = rep(1, 4)), list(),
                  list(tau_raw = raw))
    nf <- nf + sum(!is.finite(v))
    cat(sprintf("FAM %-10s eta %-7.3g %s\n", fn, eta,
                paste(format(v, digits = 10), collapse = " ")))
  }
  cat(sprintf("FAMSUM %-10s non-finite %d of 60\n", fn, nf))
}
cat("DONE atan2\n")

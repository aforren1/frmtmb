# Lane smallsilent, item 6084, fix round 1: the tape log survivor's
# switch moved from w = 700 to w = 600.
# (a) In w alone, on the tape: the new form against the uncorrected
#     log(-expm1(-exp(-w))) and against -w, over w from 590 to 710.
# (b) The GEV lccdf at mu 0, sigma 1, xi 0 and +-1e-8, x from 590 to
#     710 by 1: value, gradient and Hessian in (mu, log sigma, log1p
#     xi) against an independent tape of -h, h the series of
#     log1p(xi z) / xi to xi^4 (exact here: |xi z| <= 7.1e-6), and
#     the first x with a non-finite Hessian entry.
# (c) The Frechet lccdf at nu 2, mu 1, w from 590 to 710 by 1, against
#     a tape of -w.
#   Rscript dev/smallsilent-ls600.R <lane|base>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(RTMB); library(frmtmb)})
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
if (a[1] == "lane") {
  ls_ad <- get("log_surv_exp_neg_ad", ns)
  ws <- c(seq(590, 710, by = 0.25), 600 + c(-1, 1) * 2^-40)
  same <- 0L
  exact_new <- 0L
  exact_old <- 0L
  worst <- 0
  for (w in ws) {
    tn <- RTMB::MakeTape(function(p) ls_ad(p[1]), w)
    to <- RTMB::MakeTape(function(p) log(-expm1(-exp(-p[1]))), w)
    vn <- tn(w)
    vo <- to(w)
    same <- same + identical(vn, vo)
    exact_new <- exact_new + identical(vn, -w)
    exact_old <- exact_old + identical(vo, -w)
    if (w <= 709) worst <- max(worst, abs(vn - vo) / (w * .Machine$double.eps))
  }
  cat(sprintf(paste("W %d points in [590, 710]: new == old %d; new == -w %d;",
                    "old == -w %d; max |new - old| (w <= 709) %.2f eps of w\n"),
              length(ws), same, exact_new, exact_old, worst))
  below <- ws[ws <= 600]
  cat(sprintf("W at w <= 600: %d points, new == old %d\n", length(below),
              sum(vapply(below, function(w) {
                identical(RTMB::MakeTape(function(p) ls_ad(p[1]), w)(w),
                          RTMB::MakeTape(function(p) log(-expm1(-exp(-p[1]))),
                                         w)(w))
              }, NA))))
}
fam <- gen_extreme_value()
mk <- function(p) list(mu = p[1], sigma = exp(p[2]), xi = expm1(p[3]),
                       .eta_sigma = p[2], .eta_xi = p[3])
ref_h <- function(q, p) {
  z <- (q - p[1]) / exp(p[2])
  xi <- expm1(p[3])
  u <- xi * z
  z * (1 - u / 2 + u * u / 3 - u * u * u / 4 + u * u * u * u / 5)
}
rel <- function(a, b) max(abs(a - b)) / max(abs(b), 1e-300)
for (xi in c(0, 1e-8, -1e-8)) {
  p0 <- c(0, 0, log1p(xi))
  bad <- 0L
  first <- NA
  wv <- wg <- wh <- 0
  for (x in 590:710) {
    tp <- RTMB::MakeTape(function(p) fam$lccdf(x, mk(p), list()), p0)
    tr <- RTMB::MakeTape(function(p) -ref_h(x, p), p0)
    h <- tp$jacfun()$jacobian(p0)
    if (!all(is.finite(h))) {
      bad <- bad + 1L
      if (is.na(first)) first <- x
      next
    }
    wv <- max(wv, rel(tp(p0), tr(p0)))
    wg <- max(wg, rel(tp$jacobian(p0), tr$jacobian(p0)))
    wh <- max(wh, rel(h, tr$jacfun()$jacobian(p0)))
  }
  cat(sprintf(paste("GEV xi %-6g x 590..710: Hessian non-finite at %d of",
                    "121 (first x %s); finite rows: value rel %.2g, gradient",
                    "rel %.2g, Hessian rel %.2g\n"),
              xi, bad, format(first), wv, wg, wh))
}
fr <- frechet()
fp <- function(q) function(p) {
  fr$lccdf(q, list(mu = exp(p[1]), nu = 1 + exp(p[2]), .eta_mu = p[1],
                   .eta_nu = p[2]), list())
}
ref_w <- function(q) function(p) {
  nu <- 1 + exp(p[2])
  -(nu * (log(q) - p[1] + lgamma(1 - 1 / nu)))
}
p0 <- c(0, log(2 - 1))
bad <- 0L
first <- NA
wv <- wg <- wh <- 0
for (w in 590:710) {
  q <- exp(w / 2) / gamma(1 - 1 / 2)
  tp <- RTMB::MakeTape(fp(q), p0)
  tr <- RTMB::MakeTape(ref_w(q), p0)
  h <- tp$jacfun()$jacobian(p0)
  if (!all(is.finite(h)) || !all(is.finite(tp$jacobian(p0)))) {
    bad <- bad + 1L
    if (is.na(first)) first <- w
    next
  }
  wv <- max(wv, rel(tp(p0), tr(p0)))
  wg <- max(wg, rel(tp$jacobian(p0), tr$jacobian(p0)))
  wh <- max(wh, rel(h, tr$jacfun()$jacobian(p0)))
}
cat(sprintf(paste("FRECHET w 590..710: non-finite at %d of 121 (first w %s);",
                  "finite rows: value rel %.2g, gradient rel %.2g, Hessian",
                  "rel %.2g\n"), bad, format(first), wv, wg, wh))
cat("done\n")

# Review of lane quadanchor: pnorm_log_tape() at its seams, its tails and
# its non-finite arguments, on the lane library.
#   Rscript quadanchor-review-pnorm.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
plt <- frmtmb:::pnorm_log_tape
F <- RTMB::MakeTape(function(w) plt(w), 0)
G <- F$jacfun()
H <- G$jacfun()
P <- RTMB::MakeTape(function(w) RTMB::pnorm(w, log.p = TRUE), 0)
PG <- P$jacfun()
PH <- PG$jacfun()
# exact first derivative in the lower tail by the Mills ratio continued
# fraction, accurate to rounding for w below -30
mills <- function(w) {
  # phi(w) / Phi(w) for w < 0: -w / (1 - 1/w^2 + 3/w^4 - 15/w^6 + 105/w^8)
  x <- 1 / w^2
  -w / (1 - x + 3 * x^2 - 15 * x^3 + 105 * x^4 - 945 * x^5)
}
cat("\n-- the seam at -1000: left and right limits\n")
for (eps in c(1e-3, 1e-6, 1e-9, 0)) {
  for (s in c(-1, 1)) {
    w <- -1000 + s * eps
    cat(sprintf("w %+.12f value %.17g d1 %.17g d2 %.17g\n", w, F(w),
                G(w), H(w)))
  }
}
cat(sprintf("analytic jump in d1 at -1000 (continuation minus true): %.3e\n",
            (1000 + 1 / 1000) - mills(-1000)))
cat("\n-- value error of the continuation below -1000 (lane minus R)\n")
for (w in -c(1001, 1100, 2000, 1e4, 1e5, 1e6)) {
  cat(sprintf("w %-8g lane %.17g R %.17g diff %.3e d1 lane %.17g mills %.17g rel %.2e\n",
              w, F(w), stats::pnorm(w, log.p = TRUE),
              F(w) - stats::pnorm(w, log.p = TRUE), G(w), mills(w),
              G(w) / mills(w) - 1))
}
cat("\n-- the seam at +1000\n")
for (w in c(999, 1000 - 1e-9, 1000, 1000 + 1e-9, 1001, 1e9)) {
  cat(sprintf("w %.10g value %.17g d1 %.17g d2 %.17g\n", w, F(w), G(w),
              H(w)))
}
cat("\n-- inside: equal to RTMB's pnorm on the tape\n")
set.seed(7)
ws <- c(stats::runif(5000, -1000, 1000), stats::rnorm(5000, 0, 5),
        -1000, 1000, 0, -1e-300, 1e-300)
eqv <- vapply(ws, function(w) identical(F(w), P(w)), TRUE)
eqd <- vapply(ws, function(w) identical(G(w), PG(w)), TRUE)
eqh <- vapply(ws[1:2000], function(w) identical(H(w), PH(w)), TRUE)
cat("value identical", sum(eqv), "of", length(ws), "; d1 identical",
    sum(eqd), "of", length(ws), "; d2 identical", sum(eqh), "of 2000\n")
cat("\n-- non-finite arguments, on doubles (not taped)\n")
for (w in c(-Inf, Inf, NaN, -1e200, 1e200, -1e160)) {
  cat(sprintf("w %g lane %s R %s\n", w, format(plt(w)),
              format(stats::pnorm(w, log.p = TRUE))))
}
cat("\n-- the family's density on doubles at sigma -> 0 and y = +-Inf\n")
fam <- skew_normal()
for (cs in list(c(y = 0, s = 1e-320, a = 3), c(y = Inf, s = 1, a = 3),
                c(y = -Inf, s = 1, a = 3), c(y = 5, s = 1, a = 0))) {
  l <- tryCatch(fam$lpdf(cs[["y"]], list(mu = 0, sigma = cs[["s"]],
                                          alpha = cs[["a"]]), NULL),
                error = function(e) conditionMessage(e))
  r <- tryCatch(RTMBdist::dskewnorm2(cs[["y"]], 0, cs[["s"]], cs[["a"]],
                                     log = TRUE),
                error = function(e) conditionMessage(e))
  cat("y", cs[["y"]], "sigma", cs[["s"]], "alpha", cs[["a"]], "lane",
      format(l), "dskewnorm2", format(r), "\n")
}
cat("END\n")

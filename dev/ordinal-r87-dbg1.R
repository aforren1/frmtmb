# Lane ordinal, round of 2026-12-03: where the NaN gradient of
# cumulative("logit") at y = 1, eta = -1e16 comes from on 0.86.0.
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
ns <- asNamespace("frmtmb")
tg <- function(lab, f, x) {
  tp <- MakeTape(f, x)
  cat(sprintf("%-34s value %-12s grad %s\n", lab, format(tp(x)),
              format(as.vector(tp$jacobian(x)))))
}
e <- -1e16
tg("log_inv_logit(1.5 - eta)", function(x) ns$log_inv_logit(-1 - x), e)
tg("log1m_inv_logit(2 - eta) * 0", function(x) {
  0 * ns$log1m_inv_logit(2 - x)
}, e)
tg("logspace_sub(-b, -a), a == b", function(x) {
  a <- 0.5 - x + 1
  b <- -1 - x
  RTMB::logspace_sub(-b, -a)
}, e)
tg("0 * logspace_sub(-b, -a)", function(x) {
  a <- 0.5 - x + 1
  b <- -1 - x
  0 * RTMB::logspace_sub(-b, -a)
}, e)
tg("0 * log_inv_logit(a)", function(x) 0 * ns$log_inv_logit(0.5 - x + 1), e)
tg("whole interior * 0", function(x) {
  0 * ns$ord_log_interior(0.5 - x + 1, -1 - x)
}, e)
tg("log_inv_logit(1e16)", function(x) ns$log_inv_logit(x), 1e16)
tg("log_inv_logit(-1e16)", function(x) ns$log_inv_logit(x), -1e16)
tg("log1m_inv_logit(1e16)", function(x) ns$log1m_inv_logit(x), 1e16)
f <- ns$cumulative()
tg("cumulative lpdf y = 1", function(x) {
  f$lpdf(1, list(mu = x), list(), list(tau_raw = c(-1, log(1.5), log(1.5))))
}, e)
tg("cumulative lpdf y = 1 eta 0", function(x) {
  f$lpdf(1, list(mu = x), list(), list(tau_raw = c(-1, log(1.5), log(1.5))))
}, 0)

# Lane trunc: which part of a mixture's censored row at the support edge
# has a non-finite gradient on the tape (test-trunc-tails.R)
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
lfam <- frmtmb:::as_frmtmb_family(mixture(lognormal(), lognormal()))
ldp <- list(mu1 = 0, sigma1 = 1, mu2 = 1, sigma2 = 1, theta1 = 0)
jac <- function(f) {
  tp <- RTMB::MakeTape(function(p) {
    d <- ldp
    d$mu1 <- p[1]
    sum(f(d))
  }, 0)
  c(value = tp(0), grad = as.numeric(tp$jacobian(0)))
}
cat("lpdf at 0       :", jac(function(d) lfam$lpdf(0, d, list())), "\n")
cat("pair lF at 0    :", jac(function(d) lfam$cdf_log(0, d, list())$lF), "\n")
cat("pair lS at 0    :", jac(function(d) lfam$cdf_log(0, d, list())$lS), "\n")
cat("pair lF at 2    :", jac(function(d) lfam$cdf_log(2, d, list())$lF), "\n")
cat("row (0, 2]      :", jac(function(d) {
  frmtmb:::row_lpdf(lfam, 0, 0, d, list(cens = 2, cens_y2 = 2), NULL)
}), "\n")
cat("row (0.1, 2]    :", jac(function(d) {
  frmtmb:::row_lpdf(lfam, 0.1, 0.1, d, list(cens = 2, cens_y2 = 2), NULL)
}), "\n")
g1 <- frmtmb:::as_frmtmb_family(lognormal())
cat("lognormal (0, 2]:", jac(function(d) {
  frmtmb:::row_lpdf(g1, 0, 0, list(mu = d$mu1, sigma = 1),
                    list(cens = 2, cens_y2 = 2), NULL)
}), "\n")

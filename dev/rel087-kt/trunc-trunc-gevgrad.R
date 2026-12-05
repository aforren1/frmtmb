# Lane trunc: the gen_extreme_value `up 2 trunc` row of dev/trunc-tails2.R
# has a gradient 2.3e-5 off; is it the density's or the window's? Tape
# gradient of each part at y = 7.5e64 (mu 0, sigma 1, xi 0.2) against
# 2000-bit central differences.
#   TRUNC_ARM=<lane|base> Rscript dev/trunc-gevgrad.R
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
suppressPackageStartupMessages(library(Rmpfr))
m <- function(v) mpfr(v, 2000)
fam <- frmtmb:::as_frmtmb_family(gen_extreme_value())
p0 <- c(mu = 0, sigma = 1, xi = 0.2)
y <- 7.5e64
parts <- list(
  lpdf = list(tape = function(d) fam$lpdf(y, d, list()),
              ref = function(p) {
                t <- (1 + p$xi * (m(y) - p$mu) / p$sigma)^(-1 / p$xi)
                -log(p$sigma) + (p$xi + 1) * log(t) - t
              }),
  window = list(tape = function(d) {
    frmtmb:::row_lpdf(fam, 5e64, 5e64, d, list(cens = 2, cens_y2 = 1e65),
                      NULL)
  }, ref = function(p) {
    S <- function(q) -expm1(-(1 + p$xi * (m(q) - p$mu) / p$sigma)^(-1 / p$xi))
    log(S(5e64) - S(1e65))
  }))
for (nm in names(parts)) {
  pt <- parts[[nm]]
  tp <- RTMB::MakeTape(function(th) {
    pt$tape(list(mu = th[1], sigma = th[2], xi = th[3]))
  }, unname(p0))
  g <- as.numeric(tp$jacobian(unname(p0)))
  cd <- vapply(1:3, function(j) {
    at <- function(s) {
      pp <- lapply(as.list(p0), m)
      pp[[j]] <- pp[[j]] + s * m(1e-30)
      pt$ref(pp)
    }
    as.numeric((at(1) - at(-1)) / m(2e-30))
  }, 0)
  cat(nm, "\n  tape:", format(g, digits = 12), "\n  ref :",
      format(cd, digits = 12), "\n  rel :",
      format(abs(g - cd) / pmax(abs(cd), 1e-8), digits = 3), "\n")
}
# the trunc row itself, and the reference as density minus window
tp <- RTMB::MakeTape(function(th) {
  frmtmb:::row_lpdf(fam, y, y, list(mu = th[1], sigma = th[2], xi = th[3]),
                    list(trunc_lb = 5e64, trunc_ub = 1e65), NULL)
}, unname(p0))
g <- as.numeric(tp$jacobian(unname(p0)))
cd <- vapply(1:3, function(j) {
  at <- function(s) {
    pp <- lapply(as.list(p0), m)
    pp[[j]] <- pp[[j]] + s * m(1e-30)
    parts$lpdf$ref(pp) - parts$window$ref(pp)
  }
  as.numeric((at(1) - at(-1)) / m(2e-30))
}, 0)
cat("trunc row\n  tape:", format(g, digits = 15), "\n  ref :",
    format(cd, digits = 15), "\n  rel :",
    format(abs(g - cd) / pmax(abs(cd), 1e-8), digits = 3), "\n")

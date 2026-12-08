# Lane compoisk, fix round: can RTMB::DataEval() carry a per-row Taylor
# polynomial without coupling the rows? A model with 50 random effects
# whose objective has sum(exp(u)) written three ways: directly, as one
# ADjoint over all rows, and as a degree-4 Taylor polynomial about a
# DataEval() copy of u. Hessian nonzeros of the random effects and the
# values, gradients and Hessians of the three.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
library(RTMB)
q <- 50
set.seed(1)
yy <- rnorm(q)
ex <- ADjoint(function(x) exp(x), function(x, y, dy) dy * y, name = "ex")
taylor_exp <- function(u) {
  n <- length(u)
  cf <- DataEval(function(v) rep(exp(v), 5), u)
  u0 <- DataEval(function(v) v, u)
  d <- u - u0
  out <- cf[1:n]
  fac <- 1
  dk <- d^0
  for (k in 1:4) {
    fac <- fac * k
    dk <- dk * d
    out <- out + cf[k * n + 1:n] * dk / fac
  }
  out
}
for (way in c("direct", "adjoint", "taylor")) {
  f <- function(p) {
    u <- p$u
    e <- switch(way, direct = exp(u), adjoint = ex(u), taylor = taylor_exp(u))
    -sum(dnorm(u, 0, 1, log = TRUE)) - sum(yy * u - e) + 0 * p$b
  }
  obj <- MakeADFun(f, list(u = rep(0.1, q), b = 0), random = "u", silent = TRUE)
  H <- obj$env$spHess(obj$env$last.par.best, random = TRUE)
  cat(sprintf("%-8s nnz(spHess) %d | fn %.12f | gr %.12f\n", way,
              length(H@x), obj$fn(0.3), obj$gr(0.3)))
  F <- MakeTape(function(u) sum(switch(way, direct = exp(u), adjoint = ex(u),
                                       taylor = taylor_exp(u))), rep(0.2, 3))
  J <- F$jacfun(); Hh <- J$jacfun(); T3 <- Hh$jacfun(); T4 <- T3$jacfun()
  x <- c(0.2, -0.4, 1.1)
  cat("  value", F(x), "grad", J(x), "\n  hess diag", diag(Hh(x)),
      "\n  t3 nonzero", sum(T3(x) != 0), "t3 sum", sum(T3(x)),
      "\n  t4 sum", sum(T4(x)), " (exact", sum(exp(x)), ")\n")
}

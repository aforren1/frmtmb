# Reviewer of lane trunc: a tape recorded on one side of the tail switch
# (S(lo) = 1/2) and evaluated on the other, as the optimizer does. The
# tape's value and gradient at each point against row_lpdf() on doubles
# and a central difference of it (step 1e-6, relative to 1e-6 scale).
#   TRUNC_ARM=<lane|base> Rscript dev/reviews/trunc-rv-replay.R
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
fam_of <- function(f) frmtmb:::as_frmtmb_family(f)
run <- function(lbl, fam, p0, y, av, at) {
  fam <- fam_of(fam)
  nm <- names(p0)
  f <- function(th) {
    dd <- as.list(p0)
    for (j in seq_along(nm)) dd[[nm[j]]] <- th[j]
    sum(frmtmb:::row_lpdf(fam, y, y, dd, av, NULL))
  }
  tp <- RTMB::MakeTape(f, unname(p0))
  for (a in at) {
    th <- unname(p0)
    th[1] <- a
    v <- f(th)
    tv <- as.numeric(tp(th))
    g <- as.numeric(tp$jacobian(th))[1]
    h <- 1e-6 * max(1, abs(a))
    th1 <- th
    th1[1] <- a + h
    th0 <- th
    th0[1] <- a - h
    fd <- (f(th1) - f(th0)) / (2 * h)
    cat(sprintf("%-28s %s = %-8g dbl %16.10g | tape-dbl %9.2e | dgrad %9.2e\n",
                lbl, nm[1], a, v, abs(tv - v) / max(1, abs(v)),
                abs(g - fd) / max(1e-6, abs(fd))))
  }
}
run("gauss int (0.5, 40]", gaussian(), c(mu = 0, sigma = 1), 0.5,
    list(cens = 2, cens_y2 = 40), c(0, 0.5, 1, 5, 39.5, -10, -30))
run("gauss trunc (0.5, 40]", gaussian(), c(mu = 0, sigma = 1), 1,
    list(trunc_lb = 0.5, trunc_ub = 40), c(0, 0.5, 1, 5, -10, -30))
run("weibull int (1, 1.5]", weibull(), c(mu = 3, shape = 2), 1,
    list(cens = 2, cens_y2 = 1.5), c(3, 1.2, 0.5, 0.05, 10, 30))
run("expo trunc (2, 3]", exponential(), c(mu = 1), 2.5,
    list(trunc_lb = 2, trunc_ub = 3), c(1, 5, 0.05, 0.01, 100))
run("gev int (1, 2]", gen_extreme_value(), c(mu = 0, sigma = 1, xi = 0.1), 1,
    list(cens = 2, cens_y2 = 2), c(0, 1.5, 3, -20, 1))
run("mix gg int (1, 2]", mixture(gaussian(), gaussian()),
    c(mu1 = 0, sigma1 = 1, mu2 = 3, sigma2 = 1, theta1 = 0), 1,
    list(cens = 2, cens_y2 = 2), c(0, 1.5, 3, -40, 40))
run("pois trunc 5..9", poisson(), c(mu = 3), 6,
    list(trunc_lb = 5, trunc_ub = 9), c(3, 7, 20, 0.01, 200))
run("dweib trunc 2..4", discrete_weibull(), c(mu = 0.5, shape = 1.3), 3,
    list(trunc_lb = 2, trunc_ub = 4), c(0.5, 0.9, 0.99, 0.01))
cat("DONE trunc-rv-replay\n")

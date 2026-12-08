# Lane aldglobal2, item 4: which is off where the quadrature fit's logLik
# and integrate() differ by 1.1e-3 (design g4, quantile 0.5, seed
# 20261120, smoothing 0.1)? The marginal at the fit's parameters three
# ways: integrate() over one range (as dev/aldglobal2-elfquad.R), the
# same split at each row's kink (the effect value where its residual is
# 0) into pieces of at most the kernel width, and a 200001-point
# trapezoid on [mode - 12 sd, mode + 12 sd].
#   Rscript dev/aldglobal2-elfexact.R lane
lib_arg <- commandArgs(TRUE)[1]
src <- readLines("dev/aldglobal2-elfquad.R")
cut <- grep("^combos <- ", src)
from <- grep("^source[(]", src)
eval(parse(text = src[from:(cut - 1L)]))
for (cs in list(list(s = 7, des = "g4", q = 0.5, h = 0.1),
                list(s = 9, des = "g4", q = 0.9, h = 0.1),
                list(s = 1, des = "g10", q = 0.5, h = 0.1),
                list(s = 7, des = "g4", q = 0.9, h = 1))) {
  d <- mk_data(20261113 + cs$s, cs$des)
  f <- suppressWarnings(frm(bf(y ~ x + (1 | g), quantile = cs$q),
                            family = quantile_elf(smoothing = cs$h), data = d))
  par <- f$opt$par
  sd <- exp(par[[which(names(par) == "theta")[1L]]])
  dp <- ns$eval_dpars(f, b = NULL)[[1]]
  mu0 <- dp$mu
  sig <- rep_len(dp$sigma, nrow(d))
  grp <- as.integer(d$g)
  t1 <- t2 <- t3 <- 0
  for (g in unique(grp)) {
    rows <- which(grp == g)
    lg <- function(u) vapply(u, function(v) {
      sum(ns$elf_lpdf(d$y[rows], mu0[rows] + v, sig[rows], cs$q, 1 - cs$q,
                      cs$h)) + dnorm(v, 0, sd, log = TRUE)
    }, 0)
    o <- optimize(function(v) -lg(v), c(-20, 20), tol = 1e-12)
    m <- o$minimum; lm <- -o$objective
    lo <- m - 15 * sd - 10; hi <- m + 15 * sd + 10
    fe <- function(v) exp(lg(v) - lm)
    I1 <- integrate(fe, lo, hi, subdivisions = 5000L, rel.tol = 1e-11)$value
    kinks <- sort(unique(c(lo, hi, d$y[rows] - mu0[rows])))
    kinks <- kinks[kinks >= lo & kinks <= hi]
    w <- cs$h * min(sig[rows])
    br <- sort(unique(c(kinks, unlist(lapply(kinks, function(k) {
      k + w * c(-4, -2, -1, 1, 2, 4)
    })))))
    br <- br[br >= lo & br <= hi]
    I2 <- sum(vapply(seq_len(length(br) - 1L), function(j) {
      integrate(fe, br[j], br[j + 1L], rel.tol = 1e-12)$value
    }, 0))
    xs <- seq(m - 12 * sd - 5, m + 12 * sd + 5, length.out = 200001)
    ys <- fe(xs)
    I3 <- sum((ys[-1] + ys[-length(ys)]) / 2) * diff(xs[1:2])
    t1 <- t1 + lm + log(I1); t2 <- t2 + lm + log(I2); t3 <- t3 + lm + log(I3)
  }
  cat(sprintf(paste0("%s q %.1f seed %d h %.2f: fit %.8f | integrate %.8f | ",
                     "split at kinks %.8f | trapezoid %.8f\n"),
              cs$des, cs$q, cs$s, cs$h, as.numeric(logLik(f)), t1, t2, t3))
}
cat("DONE\n")

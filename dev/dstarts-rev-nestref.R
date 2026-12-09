# Reviewer re-check 1: is the lane's stats::integrate reference for the
# nested skew-normal fit sound at alpha ~ 1e7?
# (1) density identity of frmtmb's skew_normal and brms's at large alpha,
#     through a no-RE tape's objective;
# (2) the nested marginal by a second method: the inner integral split at
#     the density's edge (where pnorm(alpha z) steps), the outer by
#     composite Simpson on a fixed grid and by adaptive integrate();
#     compared with the lane's true_nll() (rel.tol 1e-9 and 1e-6) at the
#     forced (alpha0) and default points, seeds 20261209 and 20261211.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-dstarts/dev/dstarts-nest.R")
# the lane's sim(), dsn(), true_nll(), fo, start0() verbatim
eval(parse(text = src[grep("^sim <- ", src):(grep("^run <- ", src) - 1)]))
lane_nll <- true_nll
dsn_log <- function(y, mu, sigma, alpha) {
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - 2 * delta^2 / pi)
  z <- (y - (mu - omega * delta * sqrt(2 / pi))) / omega
  log(2) - log(omega) + dnorm(z, log = TRUE) + pnorm(alpha * z, log.p = TRUE)
}

cat("\n(1) identity at large alpha, no-RE tape (data of seed 20261209)\n")
d <- sim(20261209)
f0 <- suppressWarnings(suppressMessages(frm(bf(y ~ x), data = d, family = skew_normal())))
cat("no-RE par names:", names(f0$opt$par), "\n")
for (al in c(15, 1e3, 1e5, 1.5e7)) {
  for (shift in c(-3, -1)) {
    # shift -3: every row above the edge; -1: some rows below it
    p <- c(min(d$y - 0.5 * d$x) + shift, 0.5, log(1.1), al)
    mine <- -sum(dsn_log(d$y, p[1] + p[2] * d$x, exp(p[3]), p[4]))
    tmb <- as.numeric(f0$obj$fn(p))
    nbelow <- {
      delta <- al / sqrt(1 + al^2); om <- 1.1 / sqrt(1 - 2 * delta^2 / pi)
      sum(d$y - (p[1] + p[2] * d$x - om * delta * sqrt(2 / pi)) < 0)
    }
    cat(sprintf("  alpha %-8g shift %2d rows below edge %2d: frmtmb %.10g  brms %.10g  diff %.3g\n",
                al, shift, nbelow, tmb, mine, tmb - mine))
  }
}

# (2) second integral: inner split at the edge, outer Simpson and adaptive
ref_nll <- function(p, d, outer = c("simpson", "adaptive"), L = 10, m = 1000L) {
  outer <- match.arg(outer)
  eta <- p[[1]] + p[[2]] * d$x
  sg <- exp(p[[3]]); al <- p[[4]]; s1 <- exp(p[[5]]); s2 <- exp(p[[6]])
  delta <- al / sqrt(1 + al^2); om <- sg / sqrt(1 - 2 * delta^2 / pi)
  off <- om * delta * sqrt(2 / pi)
  tot <- 0
  for (g in levels(d$ga)) {
    rows <- which(d$ga == g)
    cells <- split(rows, droplevels(d$gb[rows]))
    inner1 <- function(uu, r) {
      f <- function(t) vapply(t, function(tt)
        exp(sum(dsn_log(d$y[r], eta[r] + s1 * uu + s2 * tt, sg, al))), 0) * dnorm(t)
      e <- min((d$y[r] - eta[r] - s1 * uu + off) / s2)
      a <- -L; b <- L
      if (e <= a) return(stats::integrate(f, a, b, rel.tol = 1e-11, abs.tol = 0, stop.on.error = FALSE, subdivisions = 2000L)$value)
      lo <- stats::integrate(f, a, min(e, b), rel.tol = 1e-11, abs.tol = 0, stop.on.error = FALSE,
                             subdivisions = 2000L)$value
      hi <- if (e < b) stats::integrate(f, e, b, rel.tol = 1e-8, abs.tol = 1e-13 * lo, stop.on.error = FALSE,
                                        subdivisions = 2000L)$value else 0
      lo + hi
    }
    h <- function(u) vapply(u, function(uu) {
      v <- dnorm(uu); for (r in cells) v <- v * inner1(uu, r); v
    }, 0)
    val <- if (outer == "simpson") {
      u <- seq(-L, L, length.out = 2L * m + 1L)
      w <- c(1, rep(c(4, 2), m - 1L), 4, 1) * (u[2] - u[1]) / 3
      sum(w * h(u))
    } else {
      stats::integrate(h, -L, L, rel.tol = 1e-11, abs.tol = 0, stop.on.error = FALSE, subdivisions = 2000L)$value
    }
    tot <- tot - log(val)
  }
  tot
}
cat("\n(2) nested marginal at the fit points\n")
for (seed in c(20261209, 20261211)) {
  d <- sim(seed)
  fa <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal(),
                                              quadrature = TRUE, start = start0(d))))
  fd <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal(),
                                              quadrature = TRUE)))
  for (arm in list(list("alpha0", fa), list("default", fd))) {
    p <- arm[[2]]$opt$par
    t0 <- proc.time()[[3]]
    v_s <- ref_nll(p, d, "simpson")
    v_a <- ref_nll(p, d, "adaptive")
    v_l9 <- lane_nll(p, d)
    cat(sprintf("seed %d %-7s alpha %.4g reported %.6f | split+Simpson %.7f  split+adaptive %.7f  lane(1e-9) %.7f | %.0fs\n",
                seed, arm[[1]], p[[4]], arm[[2]]$opt$objective, v_s, v_a, v_l9,
                proc.time()[[3]] - t0))
  }
}
cat("done\n")

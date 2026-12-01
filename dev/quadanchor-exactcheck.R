# Lane quadanchor: the exact instrument of dev/quadanchor-probe.R checked
# and timed. At the estimates of a few fits: exact_ll() at rel.tol 1e-11
# (the probe's), 1e-8 and a trapezoid rule of 2e6 points between the
# walls' extremes (no wall handling), with the seconds each took.
#   Rscript dev/quadanchor-exactcheck.R <lib|base> <case> <k...>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
case <- a[2]
ks <- eval(parse(text = a[3]))
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
exact_tol <- eval(parse(text = sub("rel.tol = 1e-11", "rel.tol = TOL",
                                   paste(deparse(exact_ll), collapse = "\n"))))
formals(exact_tol)$TOL <- 1e-8
trap <- function(par, d, ax, n = 2000001L) {
  b <- par[names(par) == "beta"]
  bd <- par[names(par) == "betad"]
  sdg <- exp(par[names(par) == "theta"][1])
  mu <- b[1] + b[2] * d$x
  sig <- exp(bd[1])
  al <- if (ax) bd[2] + bd[3] * d$x else rep(bd[2], nrow(d))
  u <- seq(-14 * sdg, 14 * sdg, length.out = n)
  tot <- 0
  for (g in levels(d$g)) {
    l <- stats::dnorm(u, 0, sdg, log = TRUE)
    for (i in which(d$g == g)) {
      l <- l + RTMBdist::dskewnorm2(d$y[i], mu[i] + u, sig, al[i], log = TRUE)
    }
    w <- exp(l - max(l))
    tot <- tot + max(l) + log((u[2] - u[1]) * (sum(w) - 0.5 * (w[1] + w[n])))
  }
  tot
}
m <- make(case)
ax <- case == "alphax"
for (k in ks) {
  d <- m$d
  d$y <- d$y * (1 + 2e-15 * k)
  f <- suppressWarnings(suppressMessages(
    frm(m$fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = m$start))))
  p <- f$opt$par
  t1 <- system.time(e1 <- exact_ll(p, d, ax))[["elapsed"]]
  t2 <- system.time(e2 <- exact_tol(p, d, ax))[["elapsed"]]
  t3 <- system.time(e3 <- trap(p, d, ax))[["elapsed"]]
  al <- p[names(p) == "betad"][-1]
  cat(sprintf(paste0("%s k %d alpha %s | 1e-11 %.8f (%.1f s) | 1e-8 %.8f",
                     " (%.1f s) | trap2e6 %.8f (%.1f s)\n"),
              case, k, paste(format(al, digits = 4), collapse = ","),
              e1, t1, e2, t2, e3, t3))
}

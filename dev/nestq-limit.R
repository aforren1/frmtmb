# Lane nestq: the alpha -> +infinity (half-normal) limit of each data seed
# of dev/nestq-dstarts-nest.R in closed form, maximized to convergence, and
# the references rebuilt from it. Ported from the reviewer's lim_nll()
# (dev/nestq-rev-common.R): in the limit the skew normal is a shifted
# half normal, so the inner (ga:gb) effect integrates to a truncated
# Gaussian in closed form; stats::integrate() does the outer (ga) effect.
# Maximized by BFGS, Nelder-Mead, BFGS from the Laplace fit (default
# start). Each end is checked against the lane's general integral true_v()
# at alpha 1e6. Reference = the lower -logL of route I's interior end
# (dev/nestq-ref-a.log, dev/nestq-ref-b.log) and this limit.
# Run: Rscript dev/nestq-limit.R   (base build)
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^sim <- ", src):(grep("^cat\\(\"\\\\n== 5 data", src) - 1)]))
source("dev/nestq-truev.R")
f10 <- function(x) formatC(as.numeric(x), digits = 10, format = "f")
# -log L at alpha = +Inf; p5: intercept, slope, log sigma, log sd(ga),
# log sd(ga:gb)
lim_nll <- function(p5, d) {
  eta <- p5[[1]] + p5[[2]] * d$x
  sg <- exp(p5[[3]]); s1 <- exp(p5[[4]]); s2 <- exp(p5[[5]])
  om <- sg / sqrt(1 - 2 / pi)
  cc <- sqrt(2 / pi)
  tot <- 0
  for (g in levels(d$ga)) {
    rows <- which(d$ga == g)
    cells <- split(rows, droplevels(d$gb[rows]))
    lf <- function(u) {
      s <- dnorm(u, log = TRUE)
      for (r in cells) {
        a <- d$y[r] - eta[r] + om * cc
        n <- length(r)
        b <- outer(a, s1 * u, `-`)
        A <- n * s2^2 / om^2 + 1
        B <- s2 * colSums(b) / om^2
        m <- B / A
        tt <- apply(b, 2, min) / s2
        s <- s + n * log(2 / om) - (n + 1) / 2 * log(2 * pi) +
          0.5 * B^2 / A - 0.5 * colSums(b^2) / om^2 + 0.5 * log(2 * pi / A) +
          pnorm(sqrt(A) * (tt - m), log.p = TRUE)
      }
      s
    }
    v <- stats::integrate(function(u) exp(lf(u)), -12, 12,
                          subdivisions = 2000L, rel.tol = 1e-12)$value
    tot <- tot - log(v)
  }
  tot
}
iv <- function(f) {
  x <- grep("route I", readLines(f), value = TRUE)
  s <- sub("seed ", "", grep("^seed ", readLines(f), value = TRUE))
  setNames(as.numeric(sub(".*value +([0-9.]+).*", "\\1", x)), s)
}
interior <- c(iv("dev/nestq-ref-a.log"), iv("dev/nestq-ref-b.log"))
for (seed in 20261209:20261213) {
  d <- sim(seed)
  lf <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal())))
  p0 <- lf$opt$par[-4]
  t0 <- proc.time()[[3]]
  fn <- function(q) tryCatch(lim_nll(q, d), error = function(e) 1e10)
  o1 <- optim(p0, fn, method = "BFGS",
              control = list(reltol = 1e-14, maxit = 500, ndeps = rep(1e-5, 5)))
  o2 <- optim(o1$par, fn, method = "Nelder-Mead",
              control = list(reltol = 1e-14, maxit = 2000))
  o3 <- optim(o2$par, fn, method = "BFGS",
              control = list(reltol = 1e-14, maxit = 500, ndeps = rep(1e-6, 5)))
  best <- if (o3$value < o2$value) o3 else o2
  p6 <- c(best$par[1:3], 1e6, best$par[4:5])
  chk <- tryCatch(true_v(p6, d), error = function(e) NA_real_)
  iref <- interior[[as.character(seed)]]
  ref <- min(iref, best$value)
  cat(sprintf("seed %d: limit %s (codes %d %d %d, %.1fs); true_v at alpha 1e6 there %s (diff %+.2e)\n",
              seed, f10(best$value), o1$convergence, o2$convergence,
              o3$convergence, proc.time()[[3]] - t0, f10(chk), chk - best$value))
  cat(sprintf("  interior (route I) %s; limit - interior %+.5f\n", f10(iref),
              best$value - iref))
  cat("  point:", paste(format(best$par, digits = 8), collapse = " "), "\n")
  cat("  REFERENCE", seed, f10(ref), if (best$value < iref) "limit" else "interior", "\n")
}
cat("done\n")

# Reviewer of lane aldglobal2: an independent check of the quantile
# model's global maximum. The profile in (a, b), quantile = plogis(a + b z),
# with sigma and the location exact, is read on a dense grid and polished
# by Nelder-Mead from the 15 best grid points; the location LP is solved
# by quantreg (rq.fit.br, a median regression with one augmented row),
# not by the package's ald_vertex(). Far rays check the limits.
#   Rscript dev/reviews/aldglobal2-rv-grid.R <lane|base> <cases>
a <- commandArgs(TRUE)
lib_arg <- a[1]
cases <- strsplit(a[2], ",")[[1]]
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")

gen <- function(nm) {
  n <- 200
  if (grepl("^E", nm)) return(make_E(as.integer(sub("^E", "", nm))))
  set.seed(switch(nm, ties = 33, cauchy = 35, bin3 = 40, lever = 39, exp = 31))
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  if (nm == "ties") d$y <- round(1 + 0.5 * d$x + rnorm(n))
  if (nm == "cauchy") d$y <- 1 + 0.5 * d$x + rcauchy(n)
  if (nm == "exp") d$y <- 0.5 * d$x + rexp(n)
  if (nm == "lever") { d$z <- c(rnorm(n - 1), 50); d$y <- 1 + 0.5 * d$x + rnorm(n) }
  if (nm == "bin3") { d$z <- c(rep(1, 3), rep(0, n - 3)); d$y <- 1 + 0.5 * d$x + rnorm(n) }
  d
}

# least sum_i p_i r_i^+ + (1 - p_i) r_i^- over b, by median regression
# with an augmented row: rho_p(r) = |r| / 2 + (p - 1/2) r
Smin <- function(y, X, p) {
  cc <- colSums((2 * p - 1) * X)
  M <- 1e6 * (1 + sum(abs(y)))
  b <- suppressWarnings(quantreg::rq.fit.br(rbind(X, cc), c(y, M),
                                            tau = 0.5)$coefficients)
  r <- y - drop(X %*% b)
  sum(p * pmax(r, 0) + (1 - p) * pmax(-r, 0))
}
prof <- function(y, X, z, ab) {
  p <- plogis(ab[1] + ab[2] * z)
  n <- length(y)
  S <- Smin(y, X, p)
  sum(log(p) + log1p(-p)) - n * log(S / n) - n
}

for (nm in cases) {
  d <- gen(nm)
  X <- cbind(1, d$x)
  t0 <- proc.time()
  r <- cap(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d))
  tf <- (proc.time() - t0)[["elapsed"]]
  f <- r$v
  ll <- as.numeric(logLik(f))
  fe <- fixef(f, flatten = TRUE)
  qn <- grep("quantile", names(fe), value = TRUE)
  ab_fit <- unname(fe[qn])
  # own evaluation of the fit's own (a, b)
  pf <- prof(d$y, X, d$z, ab_fit)
  # dense grid in (a, b)
  zs <- max(abs(d$z))
  ga <- seq(-6, 6, by = 0.1)
  gb <- seq(-6, 6, by = 0.1) / max(1, zs / 3)
  G <- expand.grid(a = ga, b = gb)
  t1 <- proc.time()
  v <- apply(G, 1, function(ab) prof(d$y, X, d$z, ab))
  top <- order(-v)[1:15]
  best <- -Inf; bpar <- NULL
  for (k in top) {
    o <- optim(unlist(G[k, ]), function(ab) prof(d$y, X, d$z, ab),
               method = "Nelder-Mead",
               control = list(fnscale = -1, reltol = 1e-14, maxit = 2000))
    if (o$value > best) { best <- o$value; bpar <- o$par }
  }
  # far rays: radius 10, 30, 100 in 72 directions
  far <- -Inf
  for (rad in c(10, 30, 100)) for (th in seq(0, 2 * pi, length.out = 73)[-73]) {
    far <- max(far, prof(d$y, X, d$z, rad * c(cos(th), sin(th) / max(1, zs / 3))))
  }
  tg <- (proc.time() - t1)[["elapsed"]]
  cat(sprintf("GRID %s | fit ll %.10f code %d global %s evals %s time %.1f | own prof at fit %.10f | grid+NM max %.10f at (%.4f, %.4f) | fit - gridmax %.3e | far rays max %.6f | grid time %.0f | warn %s\n",
              nm, ll, f$opt$convergence, isTRUE(f$opt$ald_cert$global),
              f$opt$ald_cert$search$evals %||% NA, tf, pf, best, bpar[1], bpar[2],
              ll - best, far, tg,
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  cat("  fit (a, b):", sprintf("%.6f", ab_fit), "\n")
}
cat("DONE\n")

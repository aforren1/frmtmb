# Lane aldglobal2, item 4 (backlog 5929), the risks first: is
# quadrature = TRUE accurate and affordable for quantile_elf() with
# (1 | g) at small smoothing, where the ELF density is nearly kinked?
# The earlier lane's grid (dev/aldglobal-elfcount.R at c5198119): designs
# g4, g10, g2, al4 at quantile 0.5 and g4 at 0.9, seeds 20261114 + .
# Per fit: the quadrature fit's logLik against each group's integral by
# integrate() at the fit's own parameters (the exact marginal), its
# warnings, its time, and the Laplace fit's time and logLik beside it.
#   Rscript dev/aldglobal2-elfquad.R <base|lane> <smoothings> <seeds> [mode]
#   mode "quad" (quadrature = TRUE, the default here) or "auto" (no
#   quadrature argument, the lane's route)
a <- commandArgs(TRUE)
lib_arg <- a[1]
hs <- eval(parse(text = a[2]))
seeds <- eval(parse(text = a[3]))
mode <- if (length(a) >= 4) a[4] else "quad"
source("dev/rel088-kt/cost2/aldglobal2-aldglobal2-common.R")
mk_data <- function(seed, design) {
  set.seed(seed)
  gs <- switch(design, g4 = 4, al4 = 4, g10 = 10, g2 = 2)
  n <- if (design == "g10") 100 else 80
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / gs), each = gs)))
  u <- rnorm(n / gs, 0, 0.7)[as.integer(d$g)]
  e <- if (design == "al4") {
    p <- 0.3; v <- rexp(n); w <- rexp(n)
    0.5 * (v / p - w / (1 - p))
  } else rnorm(n)
  d$y <- 1 + 0.5 * d$x + u + e
  d
}
# the exact marginal log-likelihood at the fit's parameters: each group's
# integral over its effect by integrate()
exact_ll <- function(fit, d, p, h) {
  par <- fit$opt$par
  it <- which(names(par) == "theta")[1L]
  sd <- exp(par[[it]])
  dp <- ns$eval_dpars(fit, b = NULL)[[1]]
  mu0 <- dp$mu
  sig <- rep_len(dp$sigma, nrow(d))
  grp <- as.integer(d$g)
  lg <- function(u, rows) {
    vapply(u, function(v) {
      sum(ns$elf_lpdf(d$y[rows], mu0[rows] + v, sig[rows], p, 1 - p, h)) +
        dnorm(v, 0, sd, log = TRUE)
    }, 0)
  }
  tot <- 0
  for (g in unique(grp)) {
    rows <- which(grp == g)
    o <- optimize(function(v) -lg(v, rows), c(-20, 20), tol = 1e-12)
    m <- o$minimum
    lm <- -o$objective
    I <- integrate(function(v) exp(lg(v, rows) - lm), m - 15 * sd - 10,
                   m + 15 * sd + 10, subdivisions = 5000L,
                   rel.tol = 1e-11)$value
    tot <- tot + lm + log(I)
  }
  tot
}
combos <- list(c("g4", 0.5), c("g10", 0.5), c("g2", 0.5), c("al4", 0.5),
               c("g4", 0.9))
for (h in hs) for (cb in combos) for (s in seeds) {
  d <- mk_data(20261113 + s, cb[1])
  qq <- as.numeric(cb[2])
  fo <- bf(y ~ x + (1 | g), quantile = qq)
  t0 <- proc.time()[["elapsed"]]
  r <- cap(if (mode == "auto") {
    frm(fo, family = quantile_elf(smoothing = h), data = d)
  } else {
    frm(fo, family = quantile_elf(smoothing = h), data = d, quadrature = TRUE)
  })
  tq <- proc.time()[["elapsed"]] - t0
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("h %.2f %-3s q %s seed %2d ERROR %s\n", h, cb[1], cb[2], s,
                substr(conditionMessage(f), 1, 150)))
    next
  }
  ll <- as.numeric(logLik(f))
  ex <- tryCatch(exact_ll(f, d, qq, h), error = function(e) NA_real_)
  cls <- unique(sub("^frmtmb_", "", r$wc))
  cat(sprintf(paste0("h %.2f %-3s q %s seed %2d quad %s code %d ll %.6f ",
                     "exact %.6f err %+.2e time %.2f | %s\n"),
              h, cb[1], cb[2], s, isTRUE(f$quadrature), f$opt$convergence,
              ll, ex, ll - ex, tq, paste(cls, collapse = ",")))
}
cat("DONE\n")

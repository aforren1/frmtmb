# Lane aldglobal, item 5381: the cause of the sawtooth in quantile_elf()'s
# Laplace objective with (1 | g) in mu. On the review's case (design g4
# of dev/squant-re.R, quantile 0.9, seed 20261123), at the fit's other
# parameters, along log sd:
#   tmb   - the fit's own objective (TMB's Laplace approximation)
#   lapl  - the same approximation computed here on doubles: each group's
#           mode by optimize(), its curvature in closed form
#   exact - each group's integral by integrate()
# If tmb equals lapl, the sawtooth is the approximation itself (not the
# inner solve or the tape); exact shows the marginal it approximates.
#   Rscript dev/aldglobal-elfre.R <base|lane> <smoothing values>
a <- commandArgs(TRUE)
lib_arg <- a[1]
hs <- eval(parse(text = a[2]))
source("dev/aldglobal-common.R")
mk_data <- function(seed, gs = 4, n = 80) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / gs), each = gs)))
  u <- rnorm(n / gs, 0, 0.7)[as.integer(d$g)]
  d$y <- 1 + 0.5 * d$x + u + rnorm(n)
  d
}
d <- mk_data(20261113 + 10)
p <- 0.9
fo <- bf(y ~ x + (1 | g), quantile = p)
grp <- as.integer(d$g)
for (h in hs) {
  fit <- suppressWarnings(frm(fo, family = quantile_elf(smoothing = h),
                              data = d))
  par <- fit$opt$par
  it <- which(names(par) == "theta")
  dp <- ns$eval_dpars(fit, b = NULL)[[1]]
  mu0 <- dp$mu
  sig <- rep_len(dp$sigma, nrow(d))
  lg <- function(u, rows, sd) {
    vapply(u, function(v) {
      sum(ns$elf_lpdf(d$y[rows], mu0[rows] + v, sig[rows], p, 1 - p, h)) +
        dnorm(v, 0, sd, log = TRUE)
    }, 0)
  }
  marg <- function(th) {
    sd <- exp(th)
    lap <- 0
    ex <- 0
    for (g in unique(grp)) {
      rows <- which(grp == g)
      o <- optimize(function(v) -lg(v, rows, sd), c(-20, 20), tol = 1e-12)
      m <- o$minimum
      lm <- -o$objective
      s <- plogis((d$y[rows] - mu0[rows] - m) / (h * sig[rows]))
      H <- sum(s * (1 - s) / (h * sig[rows]^2)) + 1 / sd^2
      lap <- lap + lm + 0.5 * log(2 * pi) - 0.5 * log(H)
      w <- 1 / sqrt(H)
      I <- integrate(function(v) exp(lg(v, rows, sd) - lm),
                     m - 40 * w - 10 * sd, m + 40 * w + 10 * sd,
                     subdivisions = 2000L, rel.tol = 1e-10)$value
      ex <- ex + lm + log(I)
    }
    c(lap = lap, exact = ex)
  }
  offs <- seq(-1.5, 1, by = 0.01)
  res <- t(vapply(offs, function(k) {
    q <- par
    q[it] <- par[it] + k
    tmb <- -fit$obj$fn(q)
    c(tmb = tmb, marg(q[it]))
  }, c(tmb = 0, lap = 0, exact = 0)))
  fit$obj$fn(par)
  locmax <- function(v) {
    sum(v[-c(1, length(v))] > v[-c(length(v), length(v) - 1)] &
          v[-c(1, length(v))] > v[-c(1, 2)])
  }
  cat(sprintf(paste0("h %.2f: logLik %.6f log sd %.4f | max |tmb - lapl| ",
                     "%.3e | exact - lapl from %.4f to %.4f | local maxima ",
                     "along log sd (251 points): tmb %d lapl %d exact %d | ",
                     "argmax offset tmb %+.2f exact %+.2f\n"),
              h, as.numeric(logLik(fit)), par[it],
              max(abs(res[, "tmb"] - res[, "lap"])),
              min(res[, "exact"] - res[, "lap"]),
              max(res[, "exact"] - res[, "lap"]),
              locmax(res[, "tmb"]), locmax(res[, "lap"]),
              locmax(res[, "exact"]), offs[which.max(res[, "tmb"])],
              offs[which.max(res[, "exact"])]))
  sel <- seq(1, length(offs), by = 10)
  cat("  offset:", paste(sprintf("%+.2f", offs[sel]), collapse = " "), "\n")
  cat("  tmb   :", paste(sprintf("%.3f", res[sel, "tmb"] - max(res[, "tmb"])),
                         collapse = " "), "\n")
  cat("  exact :", paste(sprintf("%.3f", res[sel, "exact"] -
                                   max(res[, "exact"])), collapse = " "),
      "\n")
}
cat("DONE\n")

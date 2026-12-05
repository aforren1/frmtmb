# Reviewer probe B (lane compois): density, mean, variance, CDF,
# censoring/truncation and draws of both COM-Poisson forms against a long
# series (spot-checked with Rmpfr) and brms 2.24.0.
.libPaths(c("C:/Users/adf44/source/r/wt-compois-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", dirname(find.package("frmtmb")), "brms", format(packageVersion("brms")),
    "RTMB", format(packageVersion("RTMB")), "\n")
lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }
# mode-form reference: support long enough for the mass
mref <- function(mu, s) {
  sd <- sqrt(mu / s + 1)
  K <- ceiling(mu + 60 * sd + 200)
  y <- 0:K
  lw <- s * (y * log(mu) - lgamma(y + 1))
  lz <- lse(lw)
  lp <- lw - lz
  p <- exp(lp)
  m <- sum(y * p)
  # tails summed from the small side, in logs
  cl <- numeric(length(lp)); acc <- -Inf
  for (i in seq_along(lp)) { acc <- if (is.finite(acc)) max(acc, lp[i]) + log1p(exp(-abs(acc - lp[i]))) else lp[i]; cl[i] <- acc }
  cu <- numeric(length(lp)); acc <- -Inf
  for (i in rev(seq_along(lp))) { cu[i] <- acc; acc <- if (is.finite(acc)) max(acc, lp[i]) + log1p(exp(-abs(acc - lp[i]))) else lp[i] }
  list(y = y, lp = lp, logZ = lz, mean = m, var = sum((y - m)^2 * p), lF = cl, lS = cu)
}
# mean-form reference: lambda solved so the mean is mu
cref <- function(mu, nu) {
  sd <- sqrt(mu / nu + 1)
  K <- ceiling(mu + 60 * sd + 200)
  y <- 0:K; lg <- nu * lgamma(y + 1)
  mean_at <- function(ll) { lw <- y * ll - lg; sum(y * exp(lw - lse(lw))) }
  ll <- uniroot(function(l) mean_at(l) - mu, nu * log(mu) + c(-40, 40), tol = 1e-15)$root
  # convert: lambda = mode^nu -> mode-form reference with mode = exp(ll / nu)
  r <- mref(exp(ll / nu), nu)
  r$mean_target <- mu
  r
}
fP <- brmsfamily("com_poisson"); fC <- compois()

cat("\n== Rmpfr spot check of the double reference (log Z, mode form)\n")
if (requireNamespace("Rmpfr", quietly = TRUE)) {
  for (p in list(c(3, 2), c(100.5, 3), c(700, 0.3), c(0.5, 0.05))) {
    r <- mref(p[1], p[2]); y <- r$y
    lw <- Rmpfr::mpfr(p[2], 200) * (y * log(Rmpfr::mpfr(p[1], 200)) - lgamma(Rmpfr::mpfr(y + 1, 200)))
    lz <- as.numeric(log(sum(exp(lw))))
    cat(sprintf("mu %g s %g: logZ double - mpfr %.2e\n", p[1], p[2], r$logZ - lz))
  }
} else cat("Rmpfr missing\n")

mus <- c(0.5, 1, 2, 5, 10, 20, 50, 99.9, 100.1, 150, 200)
shs <- c(0.05, 0.3, 1, 3, 10, 50)
cat("\n== mode form (com_poisson): worst errors over the grid\n")
res <- NULL
for (mu in mus) for (s in shs) {
  r <- mref(mu, s)
  sd <- sqrt(r$var)
  q <- unique(pmax(0, round(r$mean + c(-4, -2, -1, 0, 1, 2, 4, 8) * sd)))
  q <- q[q <= max(r$y) - 1]
  lp <- fP$lpdf(q, list(mu = mu, shape = s), list())
  m <- fP$post$mean_fn(list(mu = mu, shape = s), list())
  cd <- frmtmb:::com_poisson_cdf_log(q, mu, s)
  bl <- brms:::dcom_poisson(q, mu, s, log = TRUE)
  bF <- brms:::pcom_poisson(q, mu, s, log.p = TRUE)
  bS <- brms:::pcom_poisson(q, mu, s, lower.tail = FALSE, log.p = TRUE)
  bm <- brms:::mean_com_poisson(mu, s)
  rel <- function(a, b) max(abs(a - b) / pmax(1, abs(b)))
  res <- rbind(res, data.frame(mu, s, laplace = mu > 100 & mu * s > 200 & s < 2 * mu,
    lpdf = rel(lp, r$lp[q + 1]), lpdf_brms = rel(lp, bl),
    mean = abs(m / r$mean - 1), mean_brms = abs(m / bm - 1),
    lF = rel(cd$lF, r$lF[q + 1]), lS = rel(cd$lS, r$lS[q + 1]),
    bF = rel(bF, r$lF[q + 1]), bS = rel(bS, r$lS[q + 1]),
    cons = max(abs(exp(cd$lF) + exp(cd$lS) - 1))))
}
op <- options(digits = 3)
for (lap in c(FALSE, TRUE)) {
  cat(if (lap) "inside TMB Laplace region:\n" else "outside:\n")
  sub <- res[res$laplace == lap, ]
  print(sapply(sub[, -(1:3)], max))
  w <- which.max(sub$lS); cat("  worst lS at mu", sub$mu[w], "shape", sub$s[w], "\n")
}
cat("worst rows by lS:\n"); print(head(res[order(-res$lS), ], 6))

cat("\n== mean form (compois): worst errors over the grid\n")
res2 <- NULL
for (mu in mus) for (nu in shs) {
  r <- tryCatch(cref(mu, nu), error = function(e) NULL)
  if (is.null(r)) { cat("ref failed", mu, nu, "\n"); next }
  sd <- sqrt(r$var)
  q <- unique(pmax(0, round(mu + c(-4, -2, -1, 0, 1, 2, 4, 8) * sd)))
  q <- q[q <= max(r$y) - 1]
  lp <- fC$lpdf(q, list(mu = mu, nu = nu), list())
  v <- fC$post$var_fn(list(mu = mu, nu = nu), list())
  cd <- frmtmb:::compois_cdf_log(q, mu, nu)
  rel <- function(a, b) max(abs(a - b) / pmax(1, abs(b)))
  # TMB's mean solve region: the mode is about mu + (1 - 1/nu)/2
  res2 <- rbind(res2, data.frame(mu, nu, mode = exp(log(r$y[which.max(r$lp)])),
    lpdf = rel(lp, r$lp[q + 1]), var = abs(v / r$var - 1),
    lF = rel(cd$lF, r$lF[q + 1]), lS = rel(cd$lS, r$lS[q + 1]),
    cons = max(abs(exp(cd$lF) + exp(cd$lS) - 1))))
}
print(sapply(res2[, -(1:3)], max))
cat("worst rows by lpdf:\n"); print(head(res2[order(-res2$lpdf), ], 5))
cat("worst rows by lS:\n"); print(head(res2[order(-res2$lS), ], 5))
options(op)

cat("\n== censoring and truncation through row_lpdf vs brms 2.24.0 log_lik_com_poisson\n")
mk_prep <- function(mu, s, Y, cens, rcens, lb, ub) {
  prep <- structure(list(family = brms::brmsfamily("com_poisson"),
    dpars = list(mu = mu, shape = s),
    data = list(Y = Y, cens = cens, rcens = rcens)), class = "brmsprep")
  if (!is.null(lb)) prep$data$lb <- lb
  if (!is.null(ub)) prep$data$ub <- ub
  prep
}
worst <- 0; rows <- NULL
for (p in list(c(0.8, 2), c(3, 0.3), c(20, 3), c(150, 3), c(5, 50))) for (Y in unique(round(c(0, 1, p[1], 2 * p[1] + 3)))) {
  for (bd in list(NULL, c(0, NA), c(NA, 2 * p[1] + 6), c(1, 2 * p[1] + 6), c(2, NA))) {
    lb <- if (!is.null(bd) && !is.na(bd[1])) bd[1] else NULL
    ub <- if (!is.null(bd) && !is.na(bd[2])) bd[2] else NULL
    if (!is.null(lb) && Y < lb) next
    if (!is.null(ub) && Y > ub) next
    for (cens in c(0, -1, 1, 2)) {
      rc <- Y + 3
      if (cens == 2 && !is.null(ub) && rc > ub) next
      if (cens == 1 && !is.null(ub)) next  # brms composes P(Y > y) / norm, a known difference
      b <- brms:::log_lik_com_poisson(1, mk_prep(p[1], p[2], Y, cens, rc, lb, ub))
      av <- list()
      if (cens != 0) { av$cens <- cens; if (cens == 2) av$cens_y2 <- rc }
      if (!is.null(lb)) av$trunc_lb <- lb
      if (!is.null(ub)) av$trunc_ub <- ub
      f <- as.numeric(frmtmb::row_lpdf(fP, Y, Y, list(mu = p[1], shape = p[2]), av, NULL, exact = TRUE))
      e <- abs(f - b) / max(1, abs(b))
      rows <- rbind(rows, data.frame(mu = p[1], s = p[2], Y, cens, lb = lb %||% NA, ub = ub %||% NA, frm = f, brms = b, err = e))
    }
  }
}
`%||%` <- function(a, b) if (is.null(a)) b else a
cat("rows:", nrow(rows), " max rel err:", format(max(rows$err), digits = 3), "\n")
print(head(rows[order(-rows$err), ], 8), digits = 10)
cat("right-censored under ub (known composition difference), one row:\n")
b <- brms:::log_lik_com_poisson(1, mk_prep(0.8, 2, 1, 1, 3, 0, 5))
f <- as.numeric(frmtmb::row_lpdf(fP, 1, 1, list(mu = 0.8, shape = 2), list(cens = 1, trunc_lb = 0, trunc_ub = 5), NULL, exact = TRUE))
cat(sprintf("brms %.12f frmtmb %.12f\n", b, f))
cat("lb inclusive check: trunc(lb=2) at Y=2 equals lp(2) - log P(Y>=2):\n")
r <- mref(3, 2)
f <- as.numeric(frmtmb::row_lpdf(fP, 2, 2, list(mu = 3, shape = 2), list(trunc_lb = 2), NULL, exact = TRUE))
cat(sprintf("frmtmb %.12f ref %.12f\n", f, r$lp[3] - lse(r$lp[-(1:2)])))
cat("mean form, trunc(lb=1, ub=7) at Y=1 and cens=1 at Y=4, against reference:\n")
r <- cref(3, 2)
f1 <- as.numeric(frmtmb::row_lpdf(fC, 1, 1, list(mu = 3, nu = 2), list(trunc_lb = 1, trunc_ub = 7), NULL, exact = TRUE))
f2 <- as.numeric(frmtmb::row_lpdf(fC, 4, 4, list(mu = 3, nu = 2), list(cens = 1), NULL, exact = TRUE))
f3 <- as.numeric(frmtmb::row_lpdf(fC, 2, 2, list(mu = 3, nu = 2), list(cens = 2, cens_y2 = 5), NULL, exact = TRUE))
cat(sprintf("trunc %.3e  rcens %.3e  icens %.3e\n", f1 - (r$lp[2] - lse(r$lp[2:8])),
            f2 - lse(r$lp[-(1:5)]), f3 - lse(r$lp[4:6])))

cat("\n== draws (2e4 each, seed 7): z of mean and variance ratio\n")
set.seed(7)
for (p in list(c(0.5, 0.05), c(3, 0.3), c(20, 3), c(150, 10), c(10, 50), c(200, 0.05), c(1e4, 1), c(3e5, 1))) {
  r <- if (p[1] < 1e4) mref(p[1], p[2]) else list(mean = brms:::mean_com_poisson(p[1], p[2]), var = p[1] / p[2])
  t0 <- proc.time()[["elapsed"]]
  yP <- fP$sim(list(mu = p[1], shape = p[2]), list(), 20000)
  tP <- proc.time()[["elapsed"]] - t0
  cat(sprintf("mode mu %g s %g: z %.2f var ratio %.3f (%.2fs)\n", p[1], p[2],
              (mean(yP) - r$mean) / sqrt(r$var / 2e4), var(yP) / r$var, tP))
}
for (p in list(c(0.5, 0.05), c(3, 0.3), c(20, 3), c(150, 10), c(10, 50), c(200, 0.05))) {
  r <- cref(p[1], p[2])
  yC <- fC$sim(list(mu = p[1], nu = p[2]), list(), 20000)
  cat(sprintf("mean mu %g nu %g: z %.2f var ratio %.3f\n", p[1], p[2],
              (mean(yC) - p[1]) / sqrt(r$var / 2e4), var(yC) / r$var))
}
cat("\n== draw time, 2000 rows with distinct mu (continuous predictor)\n")
for (m0 in c(10, 1000, 1e5)) {
  mu <- m0 * exp(seq(-0.1, 0.1, length.out = 2000))
  t0 <- proc.time()[["elapsed"]]; y <- fP$sim(list(mu = mu, shape = 1), list(), 2000)
  t1 <- proc.time()[["elapsed"]]; y2 <- fC$sim(list(mu = mu, nu = 1), list(), 2000)
  t2 <- proc.time()[["elapsed"]]
  cat(sprintf("mode %g: com_poisson %.2fs compois %.2fs; mean(y)/mean(mu) %.4f %.4f\n", m0, t1 - t0, t2 - t1, mean(y) / mean(mu), mean(y2) / mean(mu)))
}
cat("\n== support cap: draws at mu 3e5, shape 0.05 (sd 2449)\n")
g <- frmtmb:::com_poisson_probs(3e5, 0.05)
cat(sprintf("ymax %d, top log weight rel mode %.2f, z of top %.2f\n", max(g$y), log(g$p[length(g$p)] / max(g$p)), (max(g$y) - 3e5) / sqrt(3e5 / 0.05)))
cat("DONE\n")

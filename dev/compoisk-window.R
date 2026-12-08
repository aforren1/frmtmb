# Lane compoisk, item 3: the survivor's window.
# (a) log S of broad distributions whose upper mass reaches past the
#     window of 0.87.1 (40 sqrt(max q), at most 4000 terms), against a
#     double-precision sum over the whole support and brms 2.24.0.
# (b) the cost of a right-censored com_poisson model with 399 rows near
#     20 and one near 3000: 0.87.1's window length comes from the largest
#     count of the call. Tape build, 20 objective and 20 gradient calls,
#     each the minimum of 3 rounds, at a new point per call.
#   COMPOISK_ARM=before|after Rscript dev/compoisk-window.R > dev/compoisk-out/window-<arm>.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
lse <- function(v) max(v) + log(sum(exp(v - max(v))))
cat("## (a) broad survivors\n")
for (p in list(c(1e5, 0.002), c(2e4, 0.02), c(3000, 0.05))) {
  mu <- p[1]; s <- p[2]
  sd <- sqrt(mu / s)
  N <- ceiling(mu + 20 * sd)
  y <- 0:N
  lw <- s * (y * log(mu) - lgamma(y + 1))
  lz <- lse(lw)
  q <- round(mu + c(1, 2, 3, 5) * sd)
  ref <- vapply(q, function(k) lse(lw[(k + 2):(N + 1)]) - lz, 0)
  got <- ns$com_poisson_cdf_log(q, mu, s)$lS
  br <- brms:::pcom_poisson(q, mu, s, lower.tail = FALSE, log.p = TRUE)
  for (i in seq_along(q)) {
    cat(sprintf(paste0("mu %g shape %g q %d (mode + %.0f sd): log S ref %.12f",
                       " | frmtmb err %.3e | brms err %.3e\n"),
                mu, s, q[i], (q[i] - mu) / sd, ref[i], got[i] - ref[i],
                br[i] - ref[i]))
  }
}
cat("\n## (b) cost: right-censored rows, 399 near 20 and one near 3000\n")
el <- function(f) {
  t0 <- proc.time()[["elapsed"]]
  f()
  proc.time()[["elapsed"]] - t0
}
best <- function(f, k = 3) min(vapply(seq_len(k), function(i) el(f), 0))
set.seed(5)
n <- 400
grp <- factor(c(rep("a", n - 1), "b"))
mu <- ifelse(grp == "a", 20, 3000)
y <- vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / 0.5)) + 60)
  lw <- 0.5 * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
d <- data.frame(y, grp, cc = 1)
for (fam in list("com_poisson", compois())) {
  nm <- if (is.character(fam)) fam else fam$family
  f <- bf(y | cens(cc) ~ grp)
  tb <- best(function() frm(f, family = fam, data = d,
                            dry_run = "objective")$obj$fn())
  ob <- frm(f, family = fam, data = d, dry_run = "objective")$obj
  p <- ob$par
  tf <- best(function() for (i in 1:20) ob$fn(p * (1 + 1e-7 * i)))
  tg <- best(function() for (i in 1:20) ob$gr(p * (1 - 1e-7 * i)))
  cat(sprintf("%-11s: tape and one fn %.2f s, 20 fn %.2f s, 20 gr %.2f s, fn %.8f\n",
              nm, tb, tf, tg, ob$fn(p)))
}
cat("DONE window\n")

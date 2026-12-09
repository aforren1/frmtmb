# Is route A's lower value on c-ext-learn-rev-re real? Evaluates the
# fit's Laplace objective on the segment from the fit's point to the
# reference point, the inner (random-effect) gradient there, and an
# exact marginal likelihood by 40-node Gauss-Hermite per subject written
# in plain R (theta_1 read as log sd, checked at the fit's point).
#   Rscript dev/dcorpus-c-revre.R <library>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
suppressPackageStartupMessages(library(frmtmb.learn))
cs <- fc_load_cases("c-ext-learn-rev-re")[[1]]
d <- cs$data(cs$seed)
fit <- suppressMessages(cs$fit(d))
ref <- fc_read_tsv("dev/fitcorpus/data/refs/c-ext-learn-rev-re.tsv")
p_fit <- as.numeric(fit$opt$par)
p_ref <- as.numeric(ref$p_ref)
cat("fn at fit", format(fit$obj$fn(p_fit), digits = 12),
    " at ref", format(fit$obj$fn(p_ref), digits = 12), "\n")
cat("segment fit -> ref (s, fn, max|inner grad|):\n")
inner_g <- function() {
  e <- fit$obj$env
  g <- tryCatch(e$f(e$last.par, order = 1)[e$random], error = function(x) NA)
  max(abs(g))
}
for (s in seq(0, 1, by = 0.05)) {
  p <- p_fit + s * (p_ref - p_fit)
  v <- fit$obj$fn(p)
  cat(sprintf("  %.2f %.8f %.3g\n", s, v, inner_g()))
}
cat("near ref (+- 1e-4 in each coordinate):\n")
for (j in seq_along(p_ref)) for (h in c(-1e-4, 1e-4)) {
  p <- p_ref; p[j] <- p[j] + h
  cat(sprintf("  par %d %+.0e  %.8f\n", j, h, fit$obj$fn(p)))
}
# exact marginal: per subject, integrate the delta-rule likelihood over
# u ~ N(0, sd) by Gauss-Hermite
gh <- function(n) {
  # Golub-Welsch for the weight exp(-x^2)
  i <- seq_len(n - 1)
  m <- matrix(0, n, n)
  m[cbind(i, i + 1)] <- sqrt(i / 2)
  m[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(m, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi) * e$vectors[1, ]^2)
}
g40 <- gh(40)
dd <- d[order(d$id, d$trial), ]
dd$aft <- as.numeric(dd$after_reversal == "after")
subj_ll <- function(r, b0, b1, tau, u) {
  al <- stats::plogis(b0 + b1 * r$aft + u)
  q <- c(0, 0); tot <- 0
  for (i in seq_len(nrow(r))) {
    p1 <- stats::plogis(tau * (q[1] - q[2]))
    ch <- r$choice[i]
    tot <- tot + log(if (ch == 1) p1 else 1 - p1)
    pay <- if (ch == 1) r$pay1[i] else r$pay2[i]
    q[ch] <- q[ch] + al[i] * (pay - q[ch])
  }
  tot
}
exact_nll <- function(p) {
  sd <- exp(p[4]); tau <- exp(p[3]); tot <- 0
  for (s in unique(dd$id)) {
    r <- dd[dd$id == s, ]
    lv <- vapply(g40$x, function(x) subj_ll(r, p[1], p[2], tau,
                                            sqrt(2) * sd * x), 0)
    m <- max(lv)
    tot <- tot + m + log(sum(g40$w * exp(lv - m)) / sqrt(pi))
  }
  -tot
}
cat("exact GH40 nll at fit", format(exact_nll(p_fit), digits = 12),
    " at ref", format(exact_nll(p_ref), digits = 12), "\n")
op <- stats::nlminb(p_fit, exact_nll, control = list(rel.tol = 1e-12))
cat("exact GH40 minimum from the fit", format(op$objective, digits = 12),
    " at", signif(op$par, 6), "\n")

# Review of lane parity3, item 7075: an independent check of the exact
# marginal behind the se() refusal, and the same comparison on the two
# models the refusal leaves fitting (cov = TRUE with se(), and cov = FALSE
# without se()).
#
# Written apart from dev/parity3-skew-grid.R: its own forward recursion
# (one latent per step, trapezoid on [-L, L]) for both the cov = FALSE
# program (err_t = sderr (z_t + ar z_{t-1}), z iid, z_0 = 0) and the
# cov = TRUE one (err_t = sderr s_t, s an AR(1) chain at unit innovation
# variance, stationary start), and a plain Monte Carlo from the prior of
# z (no mode, no proposal) as a second exact value.
# frmtmb's Laplace value at its own optimum is its logLik (lane build).
#   Rscript dev/reviews/parity3-review-skew.R > \
#     dev/reviews/parity3-review-skew.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-skew-data.R"))
d <- ac_data()
G <- split(seq_len(nrow(d)), d$g)

snlp <- function(y, mu, sigma, alpha) {
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - 2 / pi * delta^2)
  z <- (y - mu + omega * delta * sqrt(2 / pi)) / omega
  log(2) - log(omega) + dnorm(z, log = TRUE) + pnorm(alpha * z, log.p = TRUE)
}

# p: list(b0, b1, sigma, alpha, sderr, ar); s: known se per row (0 = none)
exact_grid <- function(p, s, cov, h = 0.02, L = 8, shift = 0) {
  zg <- seq(-L, L, by = h) + shift
  n <- length(zg)
  lw <- rep(log(h), n)
  lw[c(1, n)] <- log(h / 2)
  tot <- 0
  for (r in G) {
    eta <- p$b0 + p$b1 * d$x[r]
    sig <- sqrt(p$sigma^2 + s[r]^2)
    if (!cov) {
      # state z_t; row t reads z_t + ar z_{t-1}
      la <- dnorm(zg, log = TRUE) +
        snlp(d$y[r[1]], eta[1] + p$sderr * zg, sig[1], p$alpha)
      for (t in 2:length(r)) {
        E <- outer(zg, p$ar * zg, "+")       # [i = z_t, j = z_{t-1}]
        lK <- snlp(d$y[r[t]], eta[t] + p$sderr * E, sig[t], p$alpha)
        v <- la + lw
        m <- max(v)
        mk <- max(lK)
        la <- dnorm(zg, log = TRUE) + log(as.vector(exp(lK - mk) %*%
                                                     exp(v - m))) + m + mk
      }
    } else {
      # state s_t, AR(1) at unit innovation sd, stationary start
      la <- dnorm(zg, 0, 1 / sqrt(1 - p$ar^2), log = TRUE) +
        snlp(d$y[r[1]], eta[1] + p$sderr * zg, sig[1], p$alpha)
      lT <- dnorm(outer(zg, p$ar * zg, "-"), log = TRUE)  # s_t | s_{t-1}
      mt <- max(lT)
      Tm <- exp(lT - mt)
      for (t in 2:length(r)) {
        v <- la + lw
        m <- max(v)
        la <- log(as.vector(Tm %*% exp(v - m))) + m + mt +
          snlp(d$y[r[t]], eta[t] + p$sderr * zg, sig[t], p$alpha)
      }
    }
    v <- la + lw
    m <- max(v)
    tot <- tot + m + log(sum(exp(v - m)))
  }
  tot
}

# Monte Carlo from the prior of the latent: unbiased per group
exact_prior_mc <- function(p, s, cov, N = 1e6, seed = 11, chunk = 2e5) {
  set.seed(seed)
  ll <- 0
  v2 <- 0
  for (r in G) {
    k <- length(r)
    eta <- p$b0 + p$b1 * d$x[r]
    sig <- sqrt(p$sigma^2 + s[r]^2)
    lws <- numeric(0)
    for (c0 in seq(1, N, by = chunk)) {
      Z <- matrix(rnorm(chunk * k), chunk, k)
      if (!cov) {
        E <- Z
        E[, -1] <- Z[, -1] + p$ar * Z[, -k]
      } else {
        E <- Z
        E[, 1] <- Z[, 1] / sqrt(1 - p$ar^2)
        for (t in 2:k) E[, t] <- p$ar * E[, t - 1] + Z[, t]
      }
      lp <- numeric(chunk)
      for (t in seq_len(k)) {
        lp <- lp + snlp(d$y[r[t]], eta[t] + p$sderr * E[, t], sig[t],
                        p$alpha)
      }
      lws <- c(lws, lp)
    }
    m <- max(lws)
    w <- exp(lws - m)
    ll <- ll + m + log(mean(w))
    v2 <- v2 + (sd(w) / (mean(w) * sqrt(length(w))))^2
  }
  c(ll = ll, se = sqrt(v2))
}

nat_of <- function(fit) {
  sm <- summary(fit)
  list(b0 = sm$fixed["Intercept", "Estimate"], b1 = sm$fixed["x", "Estimate"],
       sigma = sm$spec_pars["sigma", "Estimate"],
       alpha = sm$spec_pars["alpha", "Estimate"],
       sderr = sm$cor_pars["sderr", "Estimate"],
       ar = sm$cor_pars["ar[1]", "Estimate"])
}

# ---- 1. the refused model at the lane's saved estimates
fr <- readRDS(file.path(here, "parity3-out", "skew-fit.rds"))
p0 <- list(b0 = fr$nat$beta[1], b1 = fr$nat$beta[2], sigma = fr$nat$sigma,
           alpha = fr$nat$alpha, sderr = fr$nat$sderr, ar = fr$nat$ar)
cat("## refused model, se(s, sigma = TRUE) + ar(cov = FALSE), at frmtmb's",
    "0.84.0 estimates; Laplace (frmtmb logLik)", format(fr$ll, digits = 12),
    "\n")
for (h in c(0.08, 0.05, 0.04, 0.03, 0.02)) {
  t0 <- proc.time()[[3]]
  v <- exact_grid(p0, d$s, FALSE, h = h)
  cat(sprintf("  grid h = %.3f L = 8: %.10f (%.0f s)\n", h, v,
              proc.time()[[3]] - t0))
}
cat(sprintf("  grid h = 0.020 L = 10 shifted h/3: %.10f\n",
            exact_grid(p0, d$s, FALSE, h = 0.02, L = 10, shift = 0.02 / 3)))
mc <- exact_prior_mc(p0, d$s, FALSE)
cat(sprintf("  prior MC N = 1e6: %.4f (MC se %.4f)\n", mc[["ll"]],
            mc[["se"]]))

# ---- 2. the models the refusal leaves: fit on the lane build, then exact
fitit <- function(f) {
  ws <- character()
  fit <- withCallingHandlers(frm(f, family = skew_normal(), data = d),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(fit = fit, ws = ws)
}
cases <- list(
  cov_true_se = list(f = bf(y | se(s, sigma = TRUE) ~ x +
                              ar(t, g, cov = TRUE)), s = d$s, cov = TRUE),
  cov_false_nose = list(f = bf(y ~ x + ar(t, g)), s = rep(0, nrow(d)),
                        cov = FALSE),
  cov_true_nose = list(f = bf(y ~ x + ar(t, g, cov = TRUE)),
                       s = rep(0, nrow(d)), cov = TRUE)
)
for (nm in names(cases)) {
  cs <- cases[[nm]]
  ff <- fitit(cs$f)
  p <- nat_of(ff$fit)
  lap <- as.numeric(logLik(ff$fit))
  cat("\n##", nm, " Laplace logLik", format(lap, digits = 12), " code",
      ff$fit$opt$convergence, "\n")
  cat("  estimates:", paste(names(p), format(unlist(p), digits = 6),
                            collapse = "  "), "\n")
  for (w in ff$ws) cat("  warning:", substr(w, 1, 200), "\n")
  for (h in c(0.04, 0.02)) {
    v <- exact_grid(p, cs$s, cs$cov, h = h, L = 10)
    cat(sprintf("  grid h = %.2f L = 10: %.10f   Laplace - exact %.4f\n",
                h, v, lap - v))
  }
  mc <- exact_prior_mc(p, cs$s, cs$cov)
  cat(sprintf("  prior MC N = 1e6: %.4f (MC se %.4f)\n", mc[["ll"]],
              mc[["se"]]))
}
# ---- 3. the refusal itself on the lane build
r <- tryCatch(frm(bf(y | se(s, sigma = TRUE) ~ x + ar(t, g)),
                  family = skew_normal(), data = d), error = function(e) e)
cat("\nrefused:", class(r)[1], conditionMessage(r), "\n")
cat("done\n")

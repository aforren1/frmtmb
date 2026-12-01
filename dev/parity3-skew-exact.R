# Lane parity3, item 7075: is frmtmb's Laplace fit of
#   y | se(s, sigma = TRUE) ~ x + ar(t, g)   (cov = FALSE), skew_normal()
# valid? The latent residual is integrated out exactly (to a stated Monte
# Carlo error) and compared with the Laplace value, at frmtmb's fit and at
# the exact maximum.
#
# The model, as R/autocor-latent.R states it (brms's cov = FALSE program in
# frmtmb's coordinates): per group, z ~ N(0, I_6) and
#   err_t = sderr * (z_t + ar * z_{t-1})   (z_0 = 0),
#   y_t ~ skew_normal(mu = X beta + err_t, sqrt(sigma^2 + s_t^2), alpha)
# in brms's parameterization (mu the mean, sigma the SD). The groups are
# independent, so the marginal is a product of 6-dimensional integrals.
#
# Check of the model: this script's own Laplace value at frmtmb's estimates
# must equal frmtmb's logLik (Laplace is invariant to the coordinates of
# the latent, R/autocor-latent.R), and its own Laplace maximum must be
# frmtmb's estimates.
#
# The exact value: importance sampling per group from a multivariate t (5
# df) at the group's conditional mode with the inverse negative Hessian
# as its scale. N draws per group; the Monte Carlo standard error of the
# log marginal is the delta method's sd(w) / (mean(w) sqrt(N)), summed in
# quadrature over groups. The maximum uses common random numbers
# (N_OPT draws, seed 1) so the objective is smooth; the value at it is then
# re-estimated with N_EVAL fresh draws (seed 2).
#   Rscript dev/parity3-skew-exact.R > dev/parity3-out/skew-exact.txt 2>&1
N_OPT <- as.integer(Sys.getenv("PARITY3_NOPT", "4000"))
N_EVAL <- as.integer(Sys.getenv("PARITY3_NEVAL", "200000"))
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-skew-data.R"))
d <- ac_data()
fr <- readRDS(file.path(here, "parity3-out", "skew-fit.rds"))
cat("N_OPT", N_OPT, " N_EVAL", N_EVAL, "\n")

G <- split(seq_len(nrow(d)), d$g)
X <- cbind(1, d$x)
k <- 6L

sn_parts <- function(y, mu, sigma, alpha) {
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - 2 / pi * delta^2)
  xi <- mu - omega * delta * sqrt(2 / pi)
  z <- (y - xi) / omega
  u <- alpha * z
  lp <- log(2) - log(omega) + dnorm(z, log = TRUE) +
    pnorm(u, log.p = TRUE)
  m <- exp(dnorm(u, log = TRUE) - pnorm(u, log.p = TRUE))
  # d/dmu and d2/dmu2 of the log density; d2 < 0 everywhere, since the
  # inverse Mills ratio m has m (u + m) > 0
  list(lp = lp, g = -(-z + alpha * m) / omega,
       h = (-1 - alpha^2 * m * (u + m)) / omega^2)
}

# the map z -> err of one group, k x k
amat <- function(sderr, ar) {
  A <- diag(k)
  A[cbind(2:k, 1:(k - 1))] <- ar
  sderr * A
}

unpack <- function(th) {
  list(beta = th[1:2], sigma = exp(th[3]), alpha = th[4],
       sderr = exp(th[5]), ar = tanh(th[6]))
}

# conditional mode, the negative Hessian there, and the joint log density
# at it, for group rows r
group_mode <- function(p, r, A, eta0, sig) {
  z <- numeric(k)
  for (it in 1:100) {
    sp <- sn_parts(d$y[r], eta0 + as.vector(A %*% z), sig, p$alpha)
    gr <- -z + as.vector(crossprod(A, sp$g))
    H <- diag(k) - crossprod(A, sp$h * A)
    step <- solve(H, gr)
    z <- z + step
    if (max(abs(step)) < 1e-12) break
  }
  sp <- sn_parts(d$y[r], eta0 + as.vector(A %*% z), sig, p$alpha)
  H <- diag(k) - crossprod(A, sp$h * A)
  list(z = z, H = H,
       lj = sum(dnorm(z, log = TRUE)) + sum(sp$lp))
}

laplace_ll <- function(th) {
  p <- unpack(th)
  A <- amat(p$sderr, p$ar)
  sum(vapply(G, function(r) {
    eta0 <- as.vector(X[r, ] %*% p$beta)
    sig <- sqrt(p$sigma^2 + d$s[r]^2)
    m <- group_mode(p, r, A, eta0, sig)
    m$lj + k / 2 * log(2 * pi) -
      0.5 * as.numeric(determinant(m$H, logarithm = TRUE)$modulus)
  }, 0))
}

draws <- function(N, seed) {
  set.seed(seed)
  list(Z = matrix(rnorm(N * k), N, k), c = rchisq(N, 5))
}

# the exact log marginal and its Monte Carlo standard error
exact_ll <- function(th, dr) {
  p <- unpack(th)
  A <- amat(p$sderr, p$ar)
  nu <- 5
  N <- nrow(dr$Z)
  out <- vapply(G, function(r) {
    eta0 <- as.vector(X[r, ] %*% p$beta)
    sig <- sqrt(p$sigma^2 + d$s[r]^2)
    m <- group_mode(p, r, A, eta0, sig)
    R <- chol(solve(m$H))              # scale = R'R
    tt <- dr$Z / sqrt(dr$c / nu)
    zz <- sweep(tt %*% R, 2, m$z, "+")
    # log q: multivariate t, location z, scale R'R
    lq <- lgamma((nu + k) / 2) - lgamma(nu / 2) - k / 2 * log(nu * pi) -
      sum(log(diag(R))) - (nu + k) / 2 * log1p(rowSums(tt^2) / nu)
    mu <- sweep(zz %*% t(A), 2, eta0, "+")
    yy <- matrix(d$y[r], N, k, byrow = TRUE)
    ss <- matrix(sig, N, k, byrow = TRUE)
    lpy <- rowSums(matrix(sn_parts(yy, mu, ss, p$alpha)$lp, N, k))
    lw <- rowSums(dnorm(zz, log = TRUE)) + lpy - lq
    mx <- max(lw)
    w <- exp(lw - mx)
    c(mx + log(mean(w)), sd(w) / (mean(w) * sqrt(N)))
  }, numeric(2))
  c(ll = sum(out[1, ]), se = sqrt(sum(out[2, ]^2)))
}

# frmtmb's estimates in this script's coordinates
if (is.null(fr$nat)) stop("rerun dev/parity3-skew-fit.R: it saves `nat`")
th_f <- c(fr$nat$beta, log(fr$nat$sigma), fr$nat$alpha, log(fr$nat$sderr),
          atanh(fr$nat$ar))
names(th_f) <- c("b0", "b1", "log_sigma", "alpha", "log_sderr", "atanh_ar")
cat("frmtmb estimates, natural:\n")
print(unlist(fr$nat), digits = 10)

t0 <- proc.time()[[3]]
lap_f <- laplace_ll(th_f)
cat(sprintf("\nThis script's Laplace at frmtmb's fit: %.10f; frmtmb's logLik %.10f; difference %.3g\n",
            lap_f, fr$ll, lap_f - fr$ll))

# the Laplace maximum by this script, from frmtmb's estimates
op_l <- optim(th_f, laplace_ll, method = "BFGS",
              control = list(fnscale = -1, reltol = 1e-14, maxit = 500))
cat(sprintf("This script's Laplace maximum %.10f (code %d) at:\n",
            op_l$value, op_l$convergence))
print(op_l$par, digits = 8)

dr_opt <- draws(N_OPT, 1)
dr_eval <- draws(N_EVAL, 2)
ex_f <- exact_ll(th_f, dr_eval)
cat(sprintf("\nExact at frmtmb's fit: %.6f (MC se %.2g); Laplace minus exact %.6f\n",
            ex_f[["ll"]], ex_f[["se"]], lap_f - ex_f[["ll"]]))

# the exact maximum, common random numbers
f_opt <- function(th) exact_ll(th, dr_opt)[["ll"]]
op_e <- optim(th_f, f_opt, method = "BFGS",
              control = list(fnscale = -1, reltol = 1e-12, maxit = 500))
cat(sprintf("Exact maximum (N = %d, code %d) at:\n", N_OPT,
            op_e$convergence))
print(op_e$par, digits = 8)
# from a second start, to see the maximum is one point and not a ridge
op_e2 <- optim(th_f + c(0, 0, 0.3, -10, -0.2, 0.2), f_opt, method = "BFGS",
               control = list(fnscale = -1, reltol = 1e-12, maxit = 500))
cat(sprintf("Exact maximum from a moved start: value %.6f against %.6f, at:\n",
            op_e2$value, op_e$value))
print(op_e2$par, digits = 8)
ex_e <- exact_ll(op_e$par, dr_eval)
lap_e <- laplace_ll(op_e$par)
cat(sprintf(paste0("\nExact at the exact maximum: %.6f (MC se %.2g); ",
                   "Laplace there %.6f; Laplace minus exact %.6f\n"),
            ex_e[["ll"]], ex_e[["se"]], lap_e, lap_e - ex_e[["ll"]]))
cat(sprintf("Exact gain of the exact maximum over frmtmb's fit: %.6f\n",
            ex_e[["ll"]] - ex_f[["ll"]]))

nat <- function(th) {
  p <- unpack(th)
  c(b0 = p$beta[1], b1 = p$beta[2], sigma = p$sigma, alpha = p$alpha,
    sderr = p$sderr, ar = p$ar)
}
tab <- rbind(laplace_frmtmb = nat(th_f), laplace_here = nat(op_l$par),
             exact = nat(op_e$par), exact_moved_start = nat(op_e2$par))
cat("\nEstimates, natural scale:\n")
print(signif(tab, 6))
cat("\nexact minus Laplace in frmtmb's standard errors:\n")
print(signif((nat(op_e$par) - nat(th_f)) / unlist(fr$se), 3))
cat("log(sderr) and ar: exact minus Laplace",
    signif(op_e$par[5] - th_f[5], 4), signif(nat(op_e$par)[6] - nat(th_f)[6], 4),
    "\n")
# the exact log-likelihood along alpha, the other parameters at their
# exact profile maximum, to show how flat alpha is
prof <- vapply(c(2, 5, 10, 20, 32, 60, 120), function(a) {
  fx <- function(t5) f_opt(append(t5, a, after = 3))
  o <- optim(op_e$par[-4], fx, method = "BFGS",
             control = list(fnscale = -1, reltol = 1e-12, maxit = 300))
  c(alpha = a, exact = o$value, laplace = laplace_ll(append(o$par, a, after = 3)))
}, numeric(3))
cat("\nProfile over alpha (exact, N_OPT draws; Laplace at the same point):\n")
print(round(t(prof), 4))
cat("\nelapsed", round(proc.time()[[3]] - t0), "s\n")

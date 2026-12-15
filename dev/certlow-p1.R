# Lane certlow item 1: readings that might tell test-se-reparam.R's
# identified nonlinear body (seed 2, A = 0.05) from d-nl-ridge-weakprior's
# ridge. Per fit: the certificate's level and flat evidence, and the
# candidate re-readings of the natural flat reading:
#   rich   reparam_hessian(rich_all = TRUE) along the design basis (the
#          one cert_flat_check() reads now; refused above asym 1e-3)
#   mhm    M' H M, H the natural Hessian the test already read
#   rich5  cert_flat_jacobian() (4 steps, 3 extrapolations) of the
#          gradient along M, base step 1e-4 in M's units
# Usage: Rscript dev/certlow-p1.R <before|after> [ndraws]
source("dev/certlow-head.R")
a <- commandArgs(trailingOnly = TRUE)
ndraw <- if (length(a) >= 2) as.integer(a[[2]]) else 20L

read_all <- function(fit, label) {
  p <- fit$opt$par
  np <- length(p)
  fl <- fit$cert$evidence$flat
  h <- ns$cert_flat_hessian(fit$obj, p)
  free <- setdiff(seq_len(np), ns$cert_flat_explained(fit))
  rn <- ns$cert_flat_read(h$H[free, free, drop = FALSE])
  M <- ns$reparam_basis(fit$frame, names(p), est = fit$estimates,
                        drop = setdiff(seq_len(np), free),
                        min_kappa = ns$cert_flat_kappa)
  res <- list(rich = NA, rich_asym = NA, mhm = NA, mhm_asym = NA,
              rich5 = NA, rich5_asym = NA)
  if (!is.null(M) && all(dim(M) == np)) {
    Mf <- ns$reparam_cols(M, free)
    z <- ns$reparam_hessian(fit$obj, as.numeric(p), Mf, rich_all = TRUE)
    if (!is.null(z)) {
      r <- ns$cert_flat_read(z$H, z$E)
      res$rich <- r$ratio; res$rich_asym <- r$asym
    }
    Hm <- crossprod(Mf, h$H %*% Mf)
    r <- ns$cert_flat_read(Hm)
    res$mhm <- r$ratio; res$mhm_asym <- r$asym
    st <- ns$obj_state_save(fit$obj)
    gr <- function(q) {
      ns$obj_state_restore(fit$obj, st)
      g <- tryCatch(as.numeric(fit$obj$gr(as.numeric(p) + drop(Mf %*% q))),
                    error = function(e) NULL)
      if (length(g) == np) drop(crossprod(Mf, g)) else rep(NaN, ncol(Mf))
    }
    J <- ns$cert_flat_jacobian(gr, rep(0, ncol(Mf)))
    ns$obj_state_restore(fit$obj, st)
    if (!is.null(J)) {
      r <- ns$cert_flat_read(J)
      res$rich5 <- r$ratio; res$rich5_asym <- r$asym
    }
  }
  rs <- paste(names(fit$cert$reasons), collapse = ";")
  cat(sprintf(paste("%-12s level %-12s [%s] coords %-7s | natural %9.3g asym %8.2g src %s",
                    "| rich %9.3g (asym %8.2g) | mhm %9.3g (asym %8.2g)",
                    "| rich5 %9.3g (asym %8.2g)\n"),
              label, fit$cert$level, rs, fl$coords %||% NA, rn$ratio, rn$asym,
              h$source, res$rich, res$rich_asym, res$mhm, res$mhm_asym,
              res$rich5, res$rich5_asym))
}

body_fit <- function(seed, A0, k = 0) {
  set.seed(seed)
  n <- 2000
  d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
  for (j in 1:6) d[[paste0("x", j)]] <- d$x^j
  d$y <- sin(3 * d$x) + A0 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
  d$y <- d$y * (1 + 2e-15 * k)
  f <- bf(y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b4 * x4 + b5 * x5 +
            b6 * x6 + A * exp(-k * z),
          b0 + b1 + b2 + b3 + b4 + b5 + b6 + A + k ~ 1, nl = TRUE)
  l0 <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6, data = d)
  st <- list(beta = c(unname(stats::coef(l0)), A0, 0.5))
  list(d = d, fit = suppressWarnings(suppressMessages(
    frm(f, data = d, start = st))))
}

cat("== body seed 2, A = 0.05, ulp draws\n")
for (k in seq_len(ndraw) - 1L) read_all(body_fit(2, 0.05, k)$fit, paste0("body2 k", k))
cat("== body seed 1, A = 1, draw 0\n")
read_all(body_fit(1, 1)$fit, "body1 k0")

env <- new.env()
sys.source("dev/fitcorpus/cases/d-nl-ridge-weakprior.R", envir = env)
cs <- env$case
d0 <- cs$data(cs$seed)
ridge_fit <- function(seed, kt, k) {
  set.seed(seed)
  d <- data.frame(g = factor(rep(seq_len(8), each = 10)))
  d$x <- stats::rnorm(nrow(d))
  u <- stats::rnorm(8, 0, 0.6)[d$g]
  d$y <- 1 + 0.3 * d$x + exp(0.3 + u)^0.8 + stats::rnorm(nrow(d), 0, 0.3)
  d$y <- d$y * (1 + 2e-15 * k)
  form <- bf(y ~ c0 + exp(a)^k, c0 ~ 1 + x, a ~ 1 + (1 | g), k ~ 1,
             nl = TRUE)
  pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
  opt <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000,
                                                   eval.max = 2000))
    p <- o$par
    s <- p[4L] / kt
    p[3L] <- p[3L] * s
    p[4L] <- kt
    p[length(p)] <- p[length(p)] + log(abs(s))
    list(par = p, objective = fn(p), convergence = 0L,
         message = "relative convergence (4)")
  }
  f0 <- suppressWarnings(suppressMessages(frm(
    form, data = d, prior = pr,
    control = frmtmb_control(optimizer = opt, restarts = 0))))
  suppressWarnings(suppressMessages(frm(form, data = d, prior = pr,
    start = f0$estimates[c("beta", "betad", "theta")],
    control = frmtmb_control(restarts = 0))))
}
for (sd in c(77, 81)) {
  cat("== ridge pin seed", sd, "kt 20\n")
  for (k in seq_len(min(ndraw, 5L)) - 1L) {
    read_all(ridge_fit(sd, 20, k), paste0("pin", sd, " k", k))
  }
}
cat("== d-nl-ridge-weakprior\n")
for (k in seq_len(ndraw) - 1L) {
  d <- d0
  if (k > 0) d$y <- d$y * (1 + 2e-15 * k)
  fit <- suppressWarnings(suppressMessages(cs$fit(d)))
  read_all(fit, paste0("ridge k", k))
}
cat("P1 DONE\n")

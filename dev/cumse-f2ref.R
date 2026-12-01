# Lane cumse, fix round 1, F2: on the RTMB REML reference of the review's
# degree-7 cumulative design (dev/reviews/cumse-review-cum7c.R, read only),
# the fitted SEs under three covariances of the joint parameters:
#   marg   solve() of sdreport()'s joint precision;
#   axis   marg conditioned on the first threshold a1 (held at its estimate);
#   pinv   marg less its part along the lifted flat eigen-direction of the
#          outer Hessian, V - lambda d d', d = (J w; w), lambda = 1 / the
#          smallest eigenvalue of sdreport()'s outer Hessian.
# Prints the ranges of axis / marg and pinv / marg over the 900 fitted
# entries, and of lambda (g'd)^2 / marg variance.
#   Rscript dev/cumse-f2ref.R <seeds>
a <- commandArgs(trailingOnly = TRUE)
seeds <- eval(parse(text = a[1]))
deg <- 7L
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(RTMB))
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  us <- stats::rnorm(ng, 0, 0.5)[d$g]
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  X <- as.matrix(d[, xs])
  Qx <- qr.Q(qr(X))
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  I1 <- as.numeric(y == 1); I2 <- as.numeric(y == 2)
  I3 <- as.numeric(y == 3)
  nll <- function(p) {
    getAll(p)
    eta <- drop(Qx %*% gamma) + b[gi]
    F1 <- 1 / (1 + exp(-(a1 - eta)))
    F2 <- 1 / (1 + exp(-(a1 + exp(a2) - eta)))
    -sum(I1 * log(F1) + I2 * log(F2 - F1) + I3 * log(1 - F2)) -
      sum(dnorm(b, 0, exp(theta), log = TRUE))
  }
  obj <- MakeADFun(nll, list(a1 = 0, a2 = 0, theta = log(0.4),
                             gamma = rep(0, deg), b = rep(0, ng)),
                   random = c("gamma", "b"), silent = TRUE)
  opt <- suppressWarnings(nlminb(obj$par, obj$fn, obj$gr))
  rp <- sdreport(obj, getJointPrecision = TRUE)
  Qj <- as.matrix(rp$jointPrecision)
  V <- solve(Qj)
  nm <- names(obj$env$last.par.best)
  pr <- obj$env$last.par.best
  r <- which(nm %in% c("gamma", "b"))
  f <- which(!nm %in% c("gamma", "b"))
  ia <- which(nm == "a1")
  ig <- which(nm == "gamma"); ib <- which(nm == "b")
  J <- -solve(Qj[r, r], Qj[r, f])
  Vf <- V[f, f]
  ev <- eigen(solve(Vf), symmetric = TRUE)
  w <- ev$vectors[, length(f)]
  lam <- 1 / ev$values[length(f)]
  dd <- numeric(length(nm)); dd[f] <- w; dd[r] <- J %*% w
  Vp <- V - lam * tcrossprod(dd)
  Va <- V - V[, ia, drop = FALSE] %*% V[ia, , drop = FALSE] / V[ia, ia]
  a1 <- pr[["a1"]]; a2 <- pr[["a2"]]
  eta <- drop(Qx %*% pr[ig]) + pr[ib][gi]
  t1 <- a1; t2 <- a1 + exp(a2)
  Fz <- function(z) 1 / (1 + exp(-z))
  fz <- function(z) Fz(z) * (1 - Fz(z))
  out <- NULL
  for (k in 1:3) {
    G <- matrix(0, n, length(nm))
    de <- switch(k, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
    dt1 <- switch(k, fz(t1 - eta), -fz(t1 - eta), 0)
    dt2 <- switch(k, 0, fz(t2 - eta), -fz(t2 - eta))
    G[, ig] <- de * Qx
    G[cbind(seq_len(n), ib[gi])] <- de
    G[, nm == "a1"] <- dt1 + dt2
    G[, nm == "a2"] <- dt2 * exp(a2)
    vm <- rowSums((G %*% V) * G)
    va <- rowSums((G %*% Va) * G)
    vp <- rowSums((G %*% Vp) * G)
    out <- rbind(out, cbind(sqrt(va / vm), sqrt(pmax(vp, 0) / vm),
                            lam * (G %*% dd)^2 / vm))
  }
  cat(sprintf(paste("seed %d: outer eigen %s; w %s; fitted axis/marg",
                    "%.6f..%.6f; pinv/marg %.6f..%.6f; lambda (g'd)^2 / var",
                    "%.3g..%.3g\n"), seed,
              paste(format(ev$values, digits = 3), collapse = " "),
              paste(format(w, digits = 3), collapse = " "),
              min(out[, 1]), max(out[, 1]), min(out[, 2]), max(out[, 2]),
              min(out[, 3]), max(out[, 3])))
}

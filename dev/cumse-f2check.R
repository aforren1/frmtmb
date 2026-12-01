# Lane cumse, fix round 1, F2: fitted() Est.Error of the review's degree-7
# cumulative REML fit (first threshold lost) against the RTMB REML
# reference's marginal SE, built as in dev/reviews/cumse-review-cum7.R
# (read only). Per seed: NaN count, and |pkg / ref - 1| over the 900
# entries (max, 99th percentile, median, count above 1e-3); and the
# reference's own held-a1 / marginal ratio, which is what a held
# covariance gives.
#   Rscript dev/cumse-f2check.R <base|lane> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
deg <- 7L
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
nwarn <- 0L
lastw <- ""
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
  fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                "+ (1 | g)"))
  fit <- suppressWarnings(suppressMessages(
    frm(fo, data = d, family = cumulative(), REML = TRUE)))
  sdr <- frmtmb:::sdr_of(fit)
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
  V <- as.matrix(solve(rp$jointPrecision))
  nm <- names(obj$env$last.par.best)
  pr <- obj$env$last.par.best
  ig <- which(nm == "gamma"); ib <- which(nm == "b")
  ia <- which(nm == "a1")
  Va <- V - V[, ia, drop = FALSE] %*% V[ia, , drop = FALSE] / V[ia, ia]
  a1 <- pr[["a1"]]; a2 <- pr[["a2"]]
  eta <- drop(Qx %*% pr[ig]) + pr[ib][gi]
  t1 <- a1; t2 <- a1 + exp(a2)
  Fz <- function(z) 1 / (1 + exp(-z))
  fz <- function(z) Fz(z) * (1 - Fz(z))
  ref <- held <- matrix(NA_real_, n, 3)
  for (k in 1:3) {
    G <- matrix(0, n, length(nm))
    de <- switch(k, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
    dt1 <- switch(k, fz(t1 - eta), -fz(t1 - eta), 0)
    dt2 <- switch(k, 0, fz(t2 - eta), -fz(t2 - eta))
    G[, ig] <- de * Qx
    G[cbind(seq_len(n), ib[gi])] <- de
    G[, nm == "a1"] <- dt1 + dt2
    G[, nm == "a2"] <- dt2 * exp(a2)
    ref[, k] <- sqrt(rowSums((G %*% V) * G))
    held[, k] <- sqrt(rowSums((G %*% Va) * G))
  }
  w <- character()
  fi <- withCallingHandlers(fitted(fit), warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  se <- fi[, "Est.Error", ]
  rel <- abs(se / ref - 1)
  q <- function(x, pr) stats::quantile(x, pr, na.rm = TRUE, names = FALSE)
  cat(sprintf(paste("RESULT %s seed %d lost [%s]: NaN %d of %d;",
                    "rel max %.3e p99 %.3e median %.3e, above 1e-3 %d;",
                    "ref held/marginal %.4f..%.4f; fitted warnings %d\n"),
              arm, seed, paste(names(sdr$se_lost), collapse = ","),
              sum(is.na(se)), length(se),
              suppressWarnings(max(rel, na.rm = TRUE)), q(rel, 0.99),
              q(rel, 0.5), sum(rel > 1e-3, na.rm = TRUE),
              min(held / ref), max(held / ref), length(w)))
}

# Review of lane cumse: gaussian REML fits of a raw polynomial with (1 | g)
# whose group sd is NOT lost, where the standard-error check may still set
# cov_fixed_prop (a re-measured span). The lane now sends vcov(), summary()
# and the draws there to the repaired covariance; the lane did not measure
# such a fit. Reference: RTMB REML (coefficients and group effects inner,
# coefficients on an orthonormal basis of the design, so the REML
# marginal changes by a constant only), joint covariance = solve() of the
# joint precision.
#   Rscript cumse-review-remeasure.R <base|lane> <degree> <seeds> [gsd]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
deg <- as.integer(a[2])
seeds <- eval(parse(text = a[3]))
gsd <- if (length(a) > 3) as.numeric(a[4]) else 0.5
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "deg", deg,
    "gsd", gsd, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 200), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) {
    cat("  ", tag, " M: ", substr(conditionMessage(m), 1, 120), "\n", sep = "")
    invokeRestart("muffleMessage")
  })
}
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 60L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  d$y <- sin(3 * d$x) + stats::rnorm(ng, 0, gsd)[d$g] +
    stats::rnorm(n, 0, 0.3)
  fo <- stats::as.formula(paste("y ~", paste(xs, collapse = " + "),
                                "+ (1 | g)"))
  fit <- quiet(frm(fo, data = d, family = gaussian(), REML = TRUE), "fit")
  sdr <- frmtmb:::sdr_of(fit)
  jc <- frmtmb:::get_joint_cov(fit)
  # reference
  X <- cbind(1, as.matrix(d[, xs]))
  qx <- qr(X)
  Qx <- qr.Q(qx)
  gi <- as.integer(d$g)
  y <- d$y
  nll <- function(p) {
    getAll(p)
    mu <- drop(Qx %*% gamma) + b[gi]
    -sum(dnorm(y, mu, exp(lsig), log = TRUE)) -
      sum(dnorm(b, 0, exp(theta), log = TRUE))
  }
  obj <- MakeADFun(nll, list(theta = log(0.4), lsig = log(0.3),
                             gamma = rep(0, ncol(X)), b = rep(0, ng)),
                   random = c("gamma", "b"), silent = TRUE)
  opt <- nlminb(obj$par, obj$fn, obj$gr)
  rp <- sdreport(obj, getJointPrecision = TRUE)
  V <- as.matrix(solve(rp$jointPrecision))
  nm <- names(obj$env$last.par.best)
  ig <- which(nm == "gamma"); ib <- which(nm == "b")
  G <- matrix(0, n, length(nm))
  G[, ig] <- Qx
  G[cbind(seq_len(n), ib[gi])] <- 1
  ref_se <- sqrt(rowSums((G %*% V) * G))
  Ri <- backsolve(qr.R(qx), diag(ncol(X)))
  Vb <- matrix(0, ncol(X), ncol(X))
  Vb[qx$pivot, qx$pivot] <- Ri %*% V[ig, ig] %*% t(Ri)
  ref_seb <- sqrt(diag(Vb))
  fi <- quiet(fitted(fit), "fitted")
  se <- fi[, "Est.Error"]
  sm <- quiet(summary(fit), "summary")
  seb <- sm$fixed[, "Est.Error"]
  vb <- quiet(vcov(fit), "vcov")
  vse <- sqrt(diag(vb))
  # the outer block: theta and sigma variances against the reference
  vf <- quiet(vcov(fit, full = TRUE), "vcovfull")
  cat(sprintf(paste("seed %d: lost [%s] theta %.4g (ref %.4g) whiten %s",
                    "joint_root %s cov_fixed_prop %s repaired %s",
                    "remeasured-like %s\n"),
              seed, paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              fit$estimates$theta[1], opt$par[["theta"]],
              !is.null(fit$beta_whiten), !is.null(sdr$joint_root),
              !is.null(sdr$cov_fixed_prop), format(jc$repaired),
              !is.null(sdr$cov_fixed_prop) && !length(sdr$se_lost)))
  cat(sprintf(paste("RESULT %s deg %d seed %d fitted rel %.3e | summary rel",
                    "%.3e | vcov rel %.3e | outer var pkg %s ref %s\n"),
              arm, deg, seed, max(abs(se / ref_se - 1)),
              max(abs(seb / ref_seb - 1)), max(abs(vse / ref_seb - 1)),
              paste(format(diag(vf), digits = 6), collapse = " "),
              paste(format(diag(V)[c(which(nm == "theta"), which(nm == "lsig"))],
                           digits = 6), collapse = " ")))
}

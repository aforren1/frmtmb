# Review of lane cumse: the coefficients' standard errors of the cumulative
# REML fit of cumse-review-cum7.R (first threshold lost), against the RTMB
# REML reference: marginal (the joint covariance as is) and conditional on
# the first threshold held at its estimate. And the ML fit of the same
# model, for what "as on ML" means there.
#   Rscript cumse-review-cum7b.R <base|lane> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
deg <- 7L
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 200), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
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
  fit <- quiet(frm(fo, data = d, family = cumulative(), REML = TRUE), "fit")
  sdr <- frmtmb:::sdr_of(fit)
  X <- as.matrix(d[, xs])
  qx <- qr(X)
  Qx <- qr.Q(qx)
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  I1 <- as.numeric(y == 1); I2 <- as.numeric(y == 2); I3 <- as.numeric(y == 3)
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
  ig <- which(nm == "gamma")
  ia <- which(nm == "a1")
  Ri <- backsolve(qr.R(qx), diag(deg))
  to_beta <- function(Vg) {
    Vb <- matrix(0, deg, deg)
    Vb[qx$pivot, qx$pivot] <- Ri %*% Vg %*% t(Ri)
    sqrt(diag(Vb))
  }
  marg <- to_beta(V[ig, ig])
  Vc <- V - V[, ia, drop = FALSE] %*% V[ia, , drop = FALSE] / V[ia, ia]
  cond <- to_beta(Vc[ig, ig])
  sm <- quiet(summary(fit), "summary")
  pkg <- sm$fixed[xs, "Est.Error"]
  cat(sprintf("seed %d lost [%s]\n", seed,
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ",")))
  cat("  REML pkg summary SE :", format(pkg, digits = 5), "\n")
  cat("  ref marginal SE     :", format(marg, digits = 5), "\n")
  cat("  ref a1-held SE      :", format(cond, digits = 5), "\n")
  cat(sprintf("RESULT %s seed %d pkg/marginal %.3g..%.3g pkg/held %.6f..%.6f\n",
              arm, seed, min(pkg / marg), max(pkg / marg),
              min(pkg / cond), max(pkg / cond)))
  fml <- quiet(frm(fo, data = d, family = cumulative()), "ML fit")
  sml <- frmtmb:::sdr_of(fml)
  cat(sprintf("  ML lost [%s]\n",
              paste(names(sml$se_lost), sml$se_lost, collapse = ",")))
  sm2 <- quiet(summary(fml), "ML summary")
  cat("  ML summary SE       :",
      format(sm2$fixed[xs, "Est.Error"], digits = 5), "\n")
  fi2 <- quiet(fitted(fml), "ML fitted")
  se2 <- fi2[, "Est.Error", ]
  cat(sprintf("  ML fitted SE NaN %d of %d, max %.4g\n", sum(is.na(se2)),
              length(se2), max(se2, na.rm = TRUE)))
}

# Review of lane cumse: a cumulative REML fit of x..x^7 with (1 | g) whose
# first threshold is lost ("flat" or "concave"): every fitted probability
# loads it, so the REML NaN branch the lane gave fit_draw_space() is
# reached. Reference: RTMB REML with the coefficients (orthonormal basis)
# and group effects inner, thresholds and log sd outer.
#   Rscript cumse-review-cum7.R <base|lane> <deg> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
deg <- as.integer(a[2])
seeds <- eval(parse(text = a[3]))
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "deg", deg, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 330), "\n", sep = "")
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
  cat(sprintf("seed %d: lost [%s] theta %.5g\n", seed,
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              fit$estimates$theta[1]))
  # reference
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
  he <- optimHess(opt$par, obj$fn, obj$gr)
  rp <- sdreport(obj, getJointPrecision = TRUE)
  V <- as.matrix(solve(rp$jointPrecision))
  nm <- names(obj$env$last.par.best)
  pr <- obj$env$last.par.best
  cat(sprintf(paste("  ref: code %d theta %.5g, outer Hessian eigen %s,",
                    "nll ref %.8g\n"),
              opt$convergence, pr[["theta"]],
              paste(format(eigen(he, only.values = TRUE)$values, digits = 4),
                    collapse = " "), opt$objective))
  ig <- which(nm == "gamma"); ib <- which(nm == "b")
  a1 <- pr[["a1"]]; a2 <- pr[["a2"]]
  eta <- drop(Qx %*% pr[ig]) + pr[ib][gi]
  t1 <- a1; t2 <- a1 + exp(a2)
  Fz <- function(z) 1 / (1 + exp(-z))
  fz <- function(z) Fz(z) * (1 - Fz(z))
  ref_se <- matrix(NA_real_, n, 3)
  P <- cbind(Fz(t1 - eta), Fz(t2 - eta) - Fz(t1 - eta), 1 - Fz(t2 - eta))
  for (k in 1:3) {
    G <- matrix(0, n, length(nm))
    de <- switch(k, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
    dt1 <- switch(k, fz(t1 - eta), -fz(t1 - eta), 0)
    dt2 <- switch(k, 0, fz(t2 - eta), -fz(t2 - eta))
    G[, ig] <- de * Qx
    G[cbind(seq_len(n), ib[gi])] <- de
    G[, nm == "a1"] <- dt1 + dt2
    G[, nm == "a2"] <- dt2 * exp(a2)
    ref_se[, k] <- sqrt(rowSums((G %*% V) * G))
  }
  fi <- quiet(fitted(fit), "fitted")
  se <- fi[, "Est.Error", ]
  est <- fi[, "Estimate", ]
  cat(sprintf(paste("RESULT %s seed %d: |Est - ref| %.3e, fitted SE NaN %d of",
                    "%d, max rel (finite) %s, max pkg %s, max ref %.4g\n"),
              arm, seed, max(abs(est - P)), sum(is.na(se)), length(se),
              if (any(is.finite(se))) format(max(abs(se / ref_se - 1),
                                                 na.rm = TRUE), digits = 4)
              else "none",
              if (any(is.finite(se))) format(max(se, na.rm = TRUE),
                                             digits = 4) else "none",
              max(ref_se)))
  nd <- d[1:3, ]
  fr <- quiet(fitted(fit, newdata = nd, re_formula = NA), "fitted(re=NA)")
  cat("  re_formula = NA SE row 1:", format(fr[1, "Est.Error", ], digits = 4),
      "\n")
  pe <- quiet(predict(fit, newdata = nd, re_formula = NA, ndraws = 200),
              "predict")
  vc <- quiet(vcov(fit), "vcov")
  cat("  vcov diag finite:", sum(is.finite(diag(vc))), "of", nrow(vc), "\n")
  sm <- quiet(summary(fit), "summary")
  print(sm$fixed[, 1:2])
}

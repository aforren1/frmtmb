# Copy of dev/reviews/cumse-review-routes.R (c5198119) for lane seremeas: base = rellib-r27, lane = wt-seremeas-lib.
# Review of lane cumse: REML fits whose group sd is lost, on routes the
# lane did not measure (a design that is not whitened; gaussian), against
# independent references: lm() for gaussian (with the sd at 0 the REML
# fit is lm()'s, and beta is orthogonal to sigma at the mode), and an
# RTMB cumulative logit REML without the group term.
#   Rscript cumse-review-routes.R <base|lane> <case: g1|g5|c1|c5> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
case <- a[2]
seeds <- eval(parse(text = a[3]))
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib" else
  "C:/Users/adf44/source/r/rellib-r27"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "case", case, "\n")

ref_cum <- function(X, y) {
  qx <- qr(X)
  Qx <- qr.Q(qx)
  I1 <- as.numeric(y == 1); I2 <- as.numeric(y == 2); I3 <- as.numeric(y == 3)
  nll <- function(p) {
    getAll(p)
    eta <- drop(Qx %*% gamma)
    F1 <- 1 / (1 + exp(-(a1 - eta)))
    F2 <- 1 / (1 + exp(-(a1 + exp(a2) - eta)))
    -sum(I1 * log(F1) + I2 * log(F2 - F1) + I3 * log(1 - F2))
  }
  obj <- MakeADFun(nll, list(a1 = 0, a2 = 0, gamma = rep(0, ncol(X))),
                   random = "gamma", silent = TRUE)
  opt <- suppressWarnings(nlminb(obj$par, obj$fn, obj$gr))
  rep <- sdreport(obj, getJointPrecision = TRUE)
  V <- as.matrix(solve(rep$jointPrecision))
  pr <- obj$env$last.par.best
  nm <- names(pr)
  ig <- which(nm == "gamma")
  a1 <- pr[nm == "a1"]; a2 <- pr[nm == "a2"]
  eta <- drop(Qx %*% pr[ig])
  t1 <- a1; t2 <- a1 + exp(a2)
  Fz <- function(z) 1 / (1 + exp(-z))
  fz <- function(z) Fz(z) * (1 - Fz(z))
  se <- matrix(NA_real_, length(y), 3)
  for (k in 1:3) {
    G <- matrix(0, length(y), length(nm))
    de <- switch(k, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
    dt1 <- switch(k, fz(t1 - eta), -fz(t1 - eta), 0)
    dt2 <- switch(k, 0, fz(t2 - eta), -fz(t2 - eta))
    G[, ig] <- de * Qx
    G[, nm == "a1"] <- dt1 + dt2
    G[, nm == "a2"] <- dt2 * exp(a2)
    se[, k] <- sqrt(rowSums((G %*% V) * G))
  }
  Ri <- backsolve(qr.R(qx), diag(ncol(X)))
  Vb <- matrix(0, ncol(X), ncol(X))
  Vb[qx$pivot, qx$pivot] <- Ri %*% V[ig, ig] %*% t(Ri)
  list(se = se, seb = sqrt(diag(Vb)), conv = opt$convergence)
}

quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 260), "\n", sep = "")
    invokeRestart("muffleWarning")
  })
}

deg <- if (case %in% c("g1", "c1")) 1L else 5L
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  if (substr(case, 1, 1) == "g") {
    d$y <- sin(3 * d$x) + stats::rnorm(n, 0, 0.3)
    fo <- stats::as.formula(paste("y ~", paste(xs, collapse = " + "),
                                  "+ (1 | g)"))
    fit <- quiet(frm(fo, data = d, family = gaussian(), REML = TRUE), "fit")
    lmf <- stats::lm(stats::as.formula(paste("y ~", paste(xs, collapse = "+"))),
                     data = d)
    ref_se <- predict(lmf, se.fit = TRUE)$se.fit
    ref_seb <- sqrt(diag(vcov(lmf)))[xs]
  } else {
    z <- stats::rlogis(n)
    d$yc <- factor(cut(0.8 * sin(3 * d$x) + z, c(-Inf, 0, 0.8, Inf),
                       labels = c("lo", "mid", "hi")), ordered = TRUE)
    fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                  "+ (1 | g)"))
    fit <- quiet(frm(fo, data = d, family = cumulative(), REML = TRUE), "fit")
    rf <- ref_cum(as.matrix(d[, xs, drop = FALSE]), as.integer(d$yc))
    ref_se <- rf$se
    ref_seb <- rf$seb
  }
  sdr <- frmtmb:::sdr_of(fit)
  jc <- frmtmb:::get_joint_cov(fit)
  cat(sprintf(paste("seed %d: lost [%s] theta %.4g whiten %s joint_root %s",
                    "cov_fixed_prop %s repaired %s\n"),
              seed, paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              fit$estimates$theta[1], !is.null(fit$beta_whiten),
              !is.null(sdr$joint_root), !is.null(sdr$cov_fixed_prop),
              format(jc$repaired)))
  fi <- quiet(fitted(fit), "fitted")
  se <- if (length(dim(fi)) == 3L) fi[, "Est.Error", ] else fi[, "Est.Error"]
  rel <- abs(se / ref_se - 1)
  sm <- quiet(summary(fit), "summary")
  seb <- sm$fixed[xs, "Est.Error"]
  vb <- quiet(vcov(fit), "vcov")
  vse <- sqrt(diag(vb))[xs]
  cat(sprintf(paste("RESULT %s %s seed %d fitted max rel %.3e (NaN %d of %d)",
                    "max pkg %.4g max ref %.4g | summary rel %.3e | vcov rel",
                    "%.3e\n"),
              arm, case, seed, max(rel, na.rm = TRUE), sum(is.na(se)),
              length(se), max(se, na.rm = TRUE), max(ref_se),
              max(abs(seb / ref_seb - 1)), max(abs(vse / ref_seb - 1))))
}

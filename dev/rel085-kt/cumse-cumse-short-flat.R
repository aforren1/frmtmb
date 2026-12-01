# rel085 key-table copy (lane cumse) of dev/reviews/cumse-short-flat.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - lane arm library: rellib-r24 (was wt-cumse-lib); .libPaths drops the second rellib-r23 entry: lane = c(rellib-r24, user lib), base = c(rellib-r23, user lib)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Short check of lane cumse, fix round 1: does joint_cov_marginal() fire on
# a lost direction that is truly flat (an sd at 0, a correlation at its
# bound, the 4915 sd), and are fitted() and the coefficient SEs still
# right there? Per fit: se_obj_curv() along each lost column, the change
# of the outer covariance the predictions read against cov_fixed_prop,
# the lifted loading of the coefficients on a boundary column (not
# lifted, held), and fitted()/summary() against a reference: lm() for
# gaussian with the sd at 0, an RTMB REML without the group term for
# cumulative; for the correlation case the ML fit of the same model.
#   Rscript cumse-short-flat.R <base|lane> <case> <seeds>
#   case: g1 g5 c1 c5 i4915 cor
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
case <- a[2]
seeds <- eval(parse(text = a[3]))
lib <- if (arm == "lane") "C:/Users/adf44/source/r/rellib-r24" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "case", case, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 200), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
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
  V <- as.matrix(solve(sdreport(obj, getJointPrecision = TRUE)$jointPrecision))
  pr <- obj$env$last.par.best
  nm <- names(pr)
  ig <- which(nm == "gamma")
  eta <- drop(Qx %*% pr[ig])
  t1 <- pr[["a1"]]; t2 <- pr[["a1"]] + exp(pr[["a2"]])
  Fz <- function(z) 1 / (1 + exp(-z))
  fz <- function(z) Fz(z) * (1 - Fz(z))
  se <- matrix(NA_real_, length(y), 3)
  for (k in 1:3) {
    G <- matrix(0, length(y), length(nm))
    de <- switch(k, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
    G[, ig] <- de * Qx
    G[, nm == "a1"] <- switch(k, fz(t1 - eta), -fz(t1 - eta), 0) +
      switch(k, 0, fz(t2 - eta), -fz(t2 - eta))
    G[, nm == "a2"] <- switch(k, 0, fz(t2 - eta), -fz(t2 - eta)) * exp(pr[["a2"]])
    se[, k] <- sqrt(rowSums((G %*% V) * G))
  }
  Ri <- backsolve(qr.R(qx), diag(ncol(X)))
  Vb <- matrix(0, ncol(X), ncol(X))
  Vb[qx$pivot, qx$pivot] <- Ri %*% V[ig, ig] %*% t(Ri)
  list(se = se, seb = sqrt(diag(Vb)))
}
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  if (case == "cor") {
    # the lane's NaN/held test design (test-se-reparam-reml.R)
    d <- data.frame(x = stats::runif(300, 1, 2),
                    g = factor(rep(1:30, length.out = 300)),
                    h = factor(sample(rep(1:12, length.out = 300))),
                    f = factor(rep(c("a", "b"), length.out = 300)))
    for (k in 1:5) d[[paste0("x", k)]] <- d$x^k
    ug <- stats::rnorm(30, 0, 0.5)
    sg <- stats::rnorm(30, 0, 0.4)
    invisible(stats::rnorm(12, 0, 0.3))
    d$y <- sin(3 * d$x) + ug[d$g] + 0.3 * (d$f == "b") + sg[d$g] * d$x +
      stats::rnorm(300, 0, 0.3)
    xs <- paste0("x", 1:5)
    fo <- y ~ x1 + x2 + x3 + x4 + x5 + (1 + x1 | g)
    fam <- gaussian()
  } else if (case == "i4915") {
    d <- data.frame(x = stats::runif(n, 1, 2),
                    g = factor(rep(seq_len(ng), length.out = n)),
                    f = factor(rep(c("a", "b"), length.out = n)))
    d$u <- stats::rnorm(ng, 0, 0.5)[d$g]
    d$e <- stats::rnorm(n, 0, 0.3)
    d$z <- stats::rlogis(n)
    eta0 <- sin(3 * d$x) + d$u + 0.3 * (d$f == "b")
    d$yc <- factor(cut(0.8 * eta0 + d$z, c(-Inf, 0, 0.8, Inf),
                       labels = c("lo", "mid", "hi")), ordered = TRUE)
    for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
    xs <- paste0("x", 1:5)
    fo <- yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g)
    fam <- cumulative()
  } else {
    deg <- if (case %in% c("g1", "c1")) 1L else 5L
    d <- data.frame(x = stats::runif(n, 1, 2),
                    g = factor(rep(seq_len(ng), length.out = n)))
    for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
    xs <- paste0("x", 1:deg)
    if (substr(case, 1, 1) == "g") {
      d$y <- sin(3 * d$x) + stats::rnorm(n, 0, 0.3)
      fo <- stats::as.formula(paste("y ~", paste(xs, collapse = " + "),
                                    "+ (1 | g)"))
      fam <- gaussian()
    } else {
      z <- stats::rlogis(n)
      d$yc <- factor(cut(0.8 * sin(3 * d$x) + z, c(-Inf, 0, 0.8, Inf),
                         labels = c("lo", "mid", "hi")), ordered = TRUE)
      fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                    "+ (1 | g)"))
      fam <- cumulative()
    }
  }
  fit <- quiet(frm(fo, data = d, family = fam, REML = TRUE), "fit")
  sdr <- frmtmb:::sdr_of(fit)
  U <- sdr$se_null
  p <- fit$opt$par
  curv <- if (NCOL(U)) {
    sv <- frmtmb:::obj_state_save(fit$obj)
    cv <- vapply(seq_len(NCOL(U)), function(i) {
      as.numeric(frmtmb:::se_obj_curv(fit, p, U[, i]))
    }, 0)
    frmtmb:::obj_state_restore(fit$obj, sv)
    cv
  }
  bnd <- frmtmb:::se_null_boundary(fit, sdr)
  Vp <- sdr$cov_fixed_prop
  chg <- NA_real_
  if (!is.null(Vp) && arm == "lane") {
    mg <- frmtmb:::joint_cov_marginal(fit, sdr, Vp, sdr$cov_fixed_root)
    chg <- max(abs(mg$Vf - Vp)) / max(abs(diag(Vp)))
  }
  cat(sprintf(paste("seed %d: lost [%s] whiten %s | se_null cols %d,",
                    "boundary %s, se_obj_curv %s | marginal change of Vf %s\n"),
              seed, paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              !is.null(fit$beta_whiten), NCOL(U),
              paste(bnd, collapse = ","),
              paste(format(curv, digits = 4), collapse = ","),
              format(chg, digits = 4)))
  if (NCOL(U) && any(bnd)) {
    r <- fit$obj$env$random
    f <- setdiff(seq_len(nrow(sdr$jointPrecision)), r)
    wi <- frmtmb:::joint_cov_white_inner(fit, sdr, r, f)
    if (!is.null(wi$J)) {
      jb <- which(rownames(sdr$jointPrecision) == "beta")
      Jb <- wi$J[match(jb, r), , drop = FALSE]
      Nb <- Jb %*% U[, bnd, drop = FALSE]
      sdb <- sqrt(diag(stats::vcov(fit)))
      cat("  boundary column moves the coefficients by (per unit, over",
          "their SE):", format(abs(Nb[, 1]) / sdb, digits = 3), "\n")
    }
  }
  fi <- quiet(fitted(fit), "fitted")
  se <- if (length(dim(fi)) == 3L) fi[, "Est.Error", ] else fi[, "Est.Error"]
  sb <- quiet(summary(fit), "summary")$fixed[xs, "Est.Error"]
  if (case %in% c("g1", "g5")) {
    lmf <- stats::lm(stats::as.formula(paste("y ~", paste(xs, collapse = "+"))),
                     data = d)
    rse <- predict(lmf, se.fit = TRUE)$se.fit
    rsb <- sqrt(diag(vcov(lmf)))[xs]
  } else if (case %in% c("c1", "c5", "i4915")) {
    rf <- ref_cum(as.matrix(d[, xs]), as.integer(d$yc))
    rse <- rf$se
    rsb <- rf$seb
  } else {
    fm <- quiet(frm(fo, data = d, family = fam), "ML fit")
    sm <- frmtmb:::sdr_of(fm)
    cat(sprintf("  ML lost [%s]\n",
                paste(names(sm$se_lost), sm$se_lost, collapse = ",")))
    rse <- quiet(fitted(fm), "ML fitted")[, "Est.Error"]
    rsb <- quiet(summary(fm), "ML summary")$fixed[xs, "Est.Error"]
  }
  cat(sprintf(paste("RESULT %s %s seed %d: fitted NaN %d of %d, max rel",
                    "%.3e | summary NaN %d, rel %s\n"),
              arm, case, seed, sum(is.na(se)), length(se),
              suppressWarnings(max(abs(se / rse - 1), na.rm = TRUE)),
              sum(is.na(sb)),
              if (any(is.finite(sb))) format(max(abs(sb / rsb - 1),
                                                 na.rm = TRUE), digits = 4)
              else "none"))
}

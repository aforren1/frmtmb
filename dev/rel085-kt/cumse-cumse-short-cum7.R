# rel085 key-table copy (lane cumse) of dev/reviews/cumse-short-cum7.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - lane arm library: rellib-r24 (was wt-cumse-lib); .libPaths drops the second rellib-r23 entry: lane = c(rellib-r24, user lib), base = c(rellib-r23, user lib)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Short check of lane cumse, fix round 1, on the review's F1/F2 design
# (cumulative REML of x..x^7 with (1 | g), tau_raw_1 lost): against the RTMB
# REML reference of cumse-review-cum7*.R,
#  (a) summary() SE of the coefficients against the marginal reference,
#  (b) fitted() in-sample SEs against the marginal reference,
#  (c) joint_cov_marginal(): W = H U and the marginal outer covariance
#      against the reference's outer Hessian and its inverse,
#  (d) conditional_effects(x1) se__ against the reference at its grid.
# Optional ulp move of the covariate, x * (1 + 2e-15 k).
#   Rscript cumse-short-cum7.R <base|lane> <seeds> [k]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
kk <- if (length(a) > 2) eval(parse(text = a[3])) else 0L
deg <- 7L
lib <- if (arm == "lane") "C:/Users/adf44/source/r/rellib-r24" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 230), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
Fz <- function(z) 1 / (1 + exp(-z))
fz <- function(z) Fz(z) * (1 - Fz(z))
for (seed in seeds) for (k in kk) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  us <- stats::rnorm(ng, 0, 0.5)[d$g]
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                "+ (1 | g)"))
  fit <- quiet(frm(fo, data = d, family = cumulative(), REML = TRUE), "fit")
  sdr <- frmtmb:::sdr_of(fit)
  # reference
  X <- as.matrix(d[, xs])
  qx <- qr(X)
  Qx <- qr.Q(qx)
  Ri <- backsolve(qr.R(qx), diag(deg))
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
  ig <- which(nm == "gamma"); ib <- which(nm == "b")
  to_beta <- function(Vg) {
    Vb <- matrix(0, deg, deg)
    Vb[qx$pivot, qx$pivot] <- Ri %*% Vg %*% t(Ri)
    Vb
  }
  marg <- sqrt(diag(to_beta(V[ig, ig])))
  t1 <- pr[["a1"]]; t2 <- pr[["a1"]] + exp(pr[["a2"]])
  # gradient rows of the category probabilities at rows with design Xq
  # (coefficients in the reference's gamma basis) and group loads Zb
  pse <- function(Xq, eta, Zb = NULL) {
    out <- matrix(NA_real_, nrow(Xq), 3)
    for (kc in 1:3) {
      G <- matrix(0, nrow(Xq), length(nm))
      de <- switch(kc, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta),
                   fz(t2 - eta))
      dt1 <- switch(kc, fz(t1 - eta), -fz(t1 - eta), 0)
      dt2 <- switch(kc, 0, fz(t2 - eta), -fz(t2 - eta))
      G[, ig] <- de * Xq
      if (!is.null(Zb)) G[cbind(seq_len(nrow(Xq)), ib[Zb])] <- de
      G[, nm == "a1"] <- dt1 + dt2
      G[, nm == "a2"] <- dt2 * exp(pr[["a2"]])
      out[, kc] <- sqrt(rowSums((G %*% V) * G))
    }
    out
  }
  eta_in <- drop(Qx %*% pr[ig]) + pr[ib][gi]
  ref_in <- pse(Qx, eta_in, gi)
  cat(sprintf("seed %d k %d: lost [%s] | ref code %d, outer eigen %s\n",
              seed, k, paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              opt$convergence,
              paste(format(eigen(he, only.values = TRUE)$values, digits = 4),
                    collapse = " ")))
  # (a)
  sm <- quiet(summary(fit), "summary")
  pkg <- sm$fixed[xs, "Est.Error"]
  cat("  (a) summary SE:", format(pkg, digits = 5), "\n")
  cat("      ref marg  :", format(marg, digits = 5), "\n")
  cat(sprintf("RESULT-a %s seed %d k %d: NaN %d of 7, finite pkg/marg %s\n",
              arm, seed, k, sum(is.na(pkg)),
              if (any(is.finite(pkg))) paste(format(range(pkg / marg,
                                                         na.rm = TRUE),
                                                   digits = 4),
                                            collapse = "..") else "none"))
  # (b)
  fi <- quiet(fitted(fit), "fitted")
  se <- fi[, "Est.Error", ]
  rel <- abs(se / ref_in - 1)
  cat(sprintf(paste("RESULT-b %s seed %d k %d: fitted NaN %d of %d, max rel",
                    "%.3e, median %.3e, > 1e-3 %d\n"),
              arm, seed, k, sum(is.na(se)), length(se),
              suppressWarnings(max(rel, na.rm = TRUE)),
              stats::median(rel, na.rm = TRUE), sum(rel > 1e-3, na.rm = TRUE)))
  # (c) the outer covariance the package reads, against the reference's
  onm <- frmtmb:::outer_par_names(fit)
  jc <- frmtmb:::get_joint_cov(fit)
  rn <- jc$names
  fpos <- which(!rn %in% c("b", "beta"))
  Vf_pkg <- as.matrix(if (frmtmb:::jc_is_sparse(jc)) jc$V$Vf else
    jc$V[fpos, fpos])
  # the reference's outer order (a1, a2, theta) put in the package's
  po <- match(c("theta", "a1", "a2"), names(opt$par))
  stopifnot(identical(onm, c("theta_1", "tau_raw_1", "tau_raw_2")))
  he <- he[po, po]
  Vf_ref <- solve(he)
  cat("      outer names:", paste(onm, collapse = " "), "\n")
  cat("  (c) Vf pkg diag:", format(diag(Vf_pkg), digits = 6), "\n")
  cat("      Vf ref diag:", format(diag(Vf_ref), digits = 6), "\n")
  cat(sprintf("RESULT-c %s seed %d k %d: max |Vf pkg / Vf ref - 1| %.3e\n",
              arm, seed, k, max(abs(Vf_pkg / Vf_ref - 1))))
  U <- sdr$se_null
  if (NCOL(U)) {
    p <- fit$opt$par
    sv <- frmtmb:::obj_state_save(fit$obj)
    cu <- frmtmb:::se_obj_curv(fit, p, U[, 1])
    s <- attr(cu, "step")
    Wp <- if (!is.null(s)) {
      (as.numeric(fit$obj$gr(p + s * U[, 1])) -
         as.numeric(fit$obj$gr(p - s * U[, 1]))) / (2 * s)
    }
    frmtmb:::obj_state_restore(fit$obj, sv)
    Wr <- drop(he %*% U[, 1])
    cat(sprintf(paste("      U %s | curvature pkg %.5g ref u'Hu %.5g |",
                      "W pkg %s ref %s\n"),
                paste(format(U[, 1], digits = 4), collapse = " "),
                as.numeric(cu), drop(crossprod(U[, 1], he %*% U[, 1])),
                paste(format(Wp, digits = 5), collapse = " "),
                paste(format(Wr, digits = 5), collapse = " ")))
    H <- fit$cache$hessian_fixed$H
    if (is.matrix(H)) {
      cat("      fit-time H u:", format(drop(H %*% U[, 1]), digits = 5), "\n")
    }
  }
  # (d) conditional_effects grid
  ce <- quiet(conditional_effects(fit, effects = "x1"), "ce")[[1]]
  Xn <- as.matrix(ce[, xs])
  Xq <- Xn[, qx$pivot] %*% Ri
  # Xq gamma = Xn beta: beta[piv] = Ri gamma
  eta_ce <- drop(Xq %*% pr[ig])
  rce <- pse(Xq, eta_ce)
  ci <- match(as.character(ce$cats__), c("lo", "mid", "hi"))
  rs <- rce[cbind(seq_len(nrow(ce)), ci)]
  nan <- is.nan(ce$se__)
  fin <- !nan & rs > 0
  cat(sprintf(paste("RESULT-d %s seed %d k %d: ce se__ NaN %d of %d; ref SE",
                    "at the NaN rows %s; finite rows max |pkg/ref - 1| %s",
                    "(rows with ref > 1e-8: %d)\n"),
              arm, seed, k, sum(nan), nrow(ce),
              if (any(nan)) paste(format(range(rs[nan]), digits = 4),
                                  collapse = "..") else "none",
              if (any(fin & rs > 1e-8))
                format(max(abs(ce$se__[fin & rs > 1e-8] /
                                 rs[fin & rs > 1e-8] - 1)), digits = 4)
              else "none", sum(fin & rs > 1e-8)))
  ff <- which(fin & rs > 1e-8)
  if (length(ff)) {
    o <- ff[order(-abs(ce$se__[ff] / rs[ff] - 1))][seq_len(min(4, length(ff)))]
    print(data.frame(x1 = ce$x1[o], cat = ce$cats__[o], est = ce$estimate__[o],
                     pkg = ce$se__[o], ref = rs[o]))
    big <- ff[rs[ff] > 1e-3]
    cat(sprintf("      finite rows with ref SE > 1e-3: %d, max |pkg/ref - 1| %s\n",
                length(big), if (length(big)) format(max(abs(ce$se__[big] /
                  rs[big] - 1)), digits = 4) else "none"))
  }
  cat("      ce estimate__ range at NaN rows:",
      if (any(nan)) format(range(ce$estimate__[nan]), digits = 4) else "-",
      "\n")
}

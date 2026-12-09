# Reviewer (d089 dcorpus): probes of single claims.
#   Rscript dev/dcorpus-rev-probe.R <part>
# Run from the worktree root. Parts:
#   noint   slopes2 noint seeds 1-20: frm default, autoscale = FALSE, the
#           mean/sd twin, the x/sd twin, lme4 ML on x and on the mean/sd twin
#   alias   d-alias-ri-reml: the package's log-sd SEs and gradient over 20
#           ulp draws, and the Hessian at the fit (is 405 noise?)
#   hill    d-nl-hill-step: hand objective in log space, profile in h and a
#           wide multi-start; is a finite point below the stated limit?
#   cumpow  d-nl-cumpow-s22: hand cumulative logit, profile in b and a
#           wide multi-start
#   inhaler c-real-inhaler: SE of treat by profile curvature on frm's
#           objective and on clmm (offset), against the reference
a <- commandArgs(TRUE)
part <- a[1]
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
q <- function(expr) suppressMessages(suppressWarnings(expr))
case_of <- function(id) fc_load_case(file.path(fc_root(), "cases",
                                               paste0(id, ".R")))

if (part == "noint") {
  cs <- case_of("d-slope-noint")
  for (seed in 1:20) {
    d <- cs$data(seed)
    dS <- d; dS$x <- (d$x - mean(d$x)) / sd(d$x)
    dV <- d; dV$x <- d$x / sd(d$x)
    ll <- function(f) if (inherits(f, "error")) NA else as.numeric(logLik(f))
    nw <- 0L
    fD <- withCallingHandlers(tryCatch(cs$fit(d), error = function(e) e),
      warning = function(w) { nw <<- nw + 1L; invokeRestart("muffleWarning") },
      message = function(m) invokeRestart("muffleMessage"))
    fF <- tryCatch(q(cs$fit(d, control = frmtmb_control(autoscale = FALSE))),
                   error = function(e) e)
    fS <- tryCatch(q(cs$fit(dS)), error = function(e) e)
    fV <- tryCatch(q(cs$fit(dV)), error = function(e) e)
    l4 <- q(lme4::lmer(y ~ x + (0 + x | g), data = d, REML = FALSE))
    l4S <- q(lme4::lmer(y ~ x + (0 + x | g), data = dS, REML = FALSE))
    cat(sprintf(paste0("noint seed %2d  D %.6f (warn %d)  F %.6f  ",
                       "S(mean/sd) %.6f  V(x/sd) %.6f  lme4 %.6f  ",
                       "lme4 S %.6f  D-lme4 %.2e  S-D %.3f\n"),
                seed, ll(fD), nw, ll(fF), ll(fS), ll(fV), as.numeric(logLik(l4)),
                as.numeric(logLik(l4S)), ll(fD) - as.numeric(logLik(l4)),
                ll(fS) - ll(fD)))
  }
}

if (part == "alias") {
  cs <- case_of("d-alias-ri-reml")
  for (k in 0:19) {
    d <- fc_draw_data(cs, k)
    w <- character(0)
    f <- withCallingHandlers(cs$fit(d),
      warning = function(x) { w <<- c(w, class(x)[1]); invokeRestart("muffleWarning") },
      message = function(m) invokeRestart("muffleMessage"))
    se <- q(fc_pkg_se(f))
    p <- f$opt$par
    g <- as.numeric(f$obj$gr(p))
    H <- fc_hess_ad(f$obj, p)
    ev <- eigen(H, symmetric = TRUE)$values
    # the exact flat direction: the objective as a function of the sum of
    # the two variances only; its derivative along the tangent at the fit
    th <- grep("^theta", names(p))
    s2 <- exp(2 * p[th])
    tan <- c(1 / s2[1], -1 / s2[2]) / 2  # d(log s) keeping s1^2 + s2^2
    gt <- sum(g[th] * tan / sqrt(sum(tan^2)))
    cat(sprintf(paste0("alias k %2d  logsd %.6f %.6f  SE %s  |g| %.2e  ",
                       "g_tangent %.2e  eig %s  warn %s\n"),
                k, p[th[1]], p[th[2]],
                paste(sprintf("%.4g", se[grep("^theta", names(se))]), collapse = " "),
                max(abs(g)), gt, paste(sprintf("%.3g", ev), collapse = " "),
                paste(unique(w), collapse = ";")))
  }
}

if (part == "hill") {
  cs <- case_of("d-nl-hill-step")
  d <- cs$data(cs$seed)
  f <- q(cs$fit(d))
  cat("frm fit objective", f$opt$objective, " estimates",
      paste(signif(f$opt$par, 8), collapse = " "), "\n")
  x <- d$x; y <- d$y; n <- length(y)
  # Emax * x^h / (EC50^h + x^h) = Emax * plogis(h (log x - log EC50))
  nll <- function(Em, lec, h) {
    mu <- Em * plogis(h * (log(x) - lec))
    s2 <- mean((y - mu)^2)
    n / 2 * log(2 * pi * s2) + n / 2
  }
  # check against the package's objective at its fit
  pf <- f$opt$par
  cat("hand at frm's point (sigma profiled):",
      nll(pf[1], log(pf[2]), pf[3]), "\n")
  prof <- function(h) {
    best <- Inf
    for (lec in seq(log(4.6), log(5.49), length.out = 25)) {
      o <- optim(c(10, lec), function(v) nll(v[1], v[2], h), method = "BFGS",
                 control = list(reltol = 1e-14, maxit = 1000))
      best <- min(best, o$value)
    }
    best
  }
  for (h in c(2, 5, 10, 20, 40, 62, 124, 150, 200, 305, 500, 1e3, 1e4, 1e5,
              1e6)) {
    cat(sprintf("hill profile h %-8g %.6f\n", h, prof(h)))
  }
  # the step limit: lower rows 0, the lowest upper row free, others Emax
  up <- x > 5
  i1 <- which(up)[which.min(x[up])]
  rest <- which(up)[-which.min(x[up])]
  Em <- mean(y[rest])
  mu <- ifelse(up, Em, 0)
  mu[i1] <- y[i1]
  cat("lowest upper x", x[i1], " y", y[i1], "\n")
  cat(sprintf("hill step limit %.6f\n",
              n / 2 * log(2 * pi * mean((y - mu)^2)) + n / 2))
  # wide multi-start in (Emax, log EC50, log h), h up to e^7
  set.seed(5)
  vals <- numeric(400)
  for (i in 1:400) {
    v0 <- c(runif(1, 5, 15), runif(1, log(0.5), log(12)), runif(1, -2, 7))
    o <- tryCatch(optim(v0, function(v) {
      r <- nll(v[1], v[2], exp(v[3])); if (is.finite(r)) r else 1e10
    }, method = "Nelder-Mead", control = list(maxit = 5000, reltol = 1e-12)),
    error = function(e) list(value = Inf, par = v0))
    vals[i] <- o$value
  }
  cat("hill multistart (400, Nelder-Mead): best", sprintf("%.6f", min(vals)),
      " quantiles", paste(sprintf("%.4f", quantile(vals, c(0, .1, .5))),
                          collapse = " "), "\n")
}

if (part == "cumpow") {
  cs <- case_of("d-nl-cumpow-s22")
  d <- cs$data(cs$seed)
  f <- q(cs$fit(d))
  cat("frm fit objective", f$opt$objective, "\n")
  xp <- d$xp; y <- as.integer(d$y); K <- 4
  nll_eta <- function(eta, th) {
    cth <- c(-Inf, th, Inf)
    p <- plogis(cth[y + 1] - eta) - plogis(cth[y] - eta)
    -sum(log(pmax(p, 1e-300)))
  }
  thr <- function(v) cumsum(c(v[1], exp(v[2:3])))
  nll <- function(la, b, v) nll_eta(exp(la) * xp^b, thr(v))
  nlln <- function(a, b, v) nll_eta(a * xp^b, thr(v))
  prof <- function(b) {
    best <- Inf
    for (la in c(-6, -3, -1, 0, 1)) {
      o <- optim(c(0, 0, 0, 0), function(w) {
        r <- nlln(w[1], b, w[2:4]); if (is.finite(r)) r else 1e10 },
        method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
      o2 <- optim(c(la, 0, 0, 0), function(w) {
        r <- nll(w[1], b, w[2:4]); if (is.finite(r)) r else 1e10 },
        method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
      best <- min(best, o$value, o2$value)
    }
    best
  }
  for (b in c(3, 1, 0.5, 0.1, -0.5, -1, -2, -5, -10, -20, -40, -80, -160, -320)) {
    cat(sprintf("cumpow profile b %-6g %.6f\n", b, prof(b)))
  }
  set.seed(6)
  vals <- numeric(400); bs <- numeric(400)
  for (i in 1:400) {
    w0 <- c(runif(1, -3, 3), runif(1, -30, 10), runif(1, -3, 3),
            runif(2, -2, 1))
    o <- optim(w0, function(w) {
      r <- nlln(w[1], w[2], w[3:5]); if (is.finite(r)) r else 1e10 },
      method = "BFGS", control = list(reltol = 1e-14, maxit = 3000))
    vals[i] <- o$value; bs[i] <- o$par[2]
  }
  o <- order(vals)[1:8]
  cat("cumpow multistart (400): best values", paste(sprintf("%.5f", vals[o]),
      collapse = " "), "\n   at b", paste(sprintf("%.3g", bs[o]), collapse = " "),
      "\n")
  ix <- order(xp)[1:5]
  cat("lowest xp rows", paste(xp[ix], collapse = " "), " y",
      paste(y[ix], collapse = " "), "\n")
  ix <- order(-xp)[1:5]
  cat("highest xp rows", paste(xp[ix], collapse = " "), " y",
      paste(y[ix], collapse = " "), "\n")
}

if (part == "inhaler") {
  cs <- case_of("c-real-inhaler")
  d <- cs$data(cs$seed)
  f <- q(cs$fit(d))
  keys <- fc_outer_keys(f)
  j <- which(keys == "beta:treat")
  p0 <- f$opt$par
  b0 <- p0[j]
  fn <- function(p) as.numeric(f$obj$fn(p))
  gr <- function(p) as.numeric(f$obj$gr(p))
  pr <- function(b) {
    o <- nlminb(p0[-j], function(v) { p <- p0; p[-j] <- v; p[j] <- b; fn(p) },
                function(v) { p <- p0; p[-j] <- v; p[j] <- b; gr(p)[-j] },
                control = list(rel.tol = 1e-14, iter.max = 2000))
    o$objective
  }
  ref <- fc_read_tsv(file.path(fc_root(), "data", "refs", "c-real-inhaler.tsv"))
  cat("reference SE(treat): se_use", ref$se_use[ref$key == "beta:treat"],
      " se_indep", ref$se_indep[ref$key == "beta:treat"], "\n")
  cat("package SE(treat):", q(fc_pkg_se(f))[["beta:treat"]], "\n")
  for (h in c(0.2, 0.1, 0.05)) {
    cv <- (pr(b0 + h) - 2 * pr(b0) + pr(b0 - h)) / h^2
    cat(sprintf("frm profile curvature h %.2f: SE %.6f\n", h, 1 / sqrt(cv)))
  }
  m <- q(ordinal::clmm(factor(rating, ordered = TRUE) ~ treat + period +
                         carry + (1 | subject), data = d,
                       control = ordinal::clmm.control(method = "nlminb",
                                                       gradTol = 1e-10)))
  bc <- coef(m)[["treat"]]
  cat("clmm treat", bc, " SE", sqrt(diag(vcov(m)))[["treat"]], " nll",
      -as.numeric(logLik(m)), " frm nll", f$opt$objective, "\n")
  cp <- function(b) {
    d$off <- b * d$treat
    mm <- q(ordinal::clmm(factor(rating, ordered = TRUE) ~ period + carry +
                            offset(off) + (1 | subject), data = d,
                          control = ordinal::clmm.control(method = "nlminb",
                                                          gradTol = 1e-10)))
    -as.numeric(logLik(mm))
  }
  for (h in c(0.2, 0.1, 0.05)) {
    cv <- (cp(bc + h) - 2 * cp(bc) + cp(bc - h)) / h^2
    cat(sprintf("clmm profile curvature h %.2f: SE %.6f\n", h, 1 / sqrt(cv)))
  }
}
cat("PROBE DONE", part, "\n")

# Review of lane seremeas: the precision gate off the lane's sample.
# Cumulative REML of a raw polynomial x..x^deg (no intercept), x in
# [lo, hi], K categories (2 to 4), optionally (1 | g), with the covariate
# moved by 2e-15 k of itself. Reference: RTMB REML with the coefficients
# inner on an orthonormal basis (as dev/seremeas-small.R).
#   Rscript seremeas-rv-3.R <base|lane> <K> <group 0|1> <deg> <lo> <hi> <seeds> <ks>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
K <- as.integer(a[2])
grp <- a[3] == "1"
deg <- as.integer(a[4])
lo <- as.numeric(a[5])
hi <- as.numeric(a[6])
seeds <- eval(parse(text = a[7]))
ks <- eval(parse(text = a[8]))
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "K", K, "group", grp, "deg", deg, "x in", lo, hi, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
for (seed in seeds) for (k in ks) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, lo, hi),
                  g = factor(rep(seq_len(ng), length.out = n)))
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  cuts <- switch(as.character(K), "2" = c(-Inf, 0.4, Inf),
                 "3" = c(-Inf, 0, 0.8, Inf), "4" = c(-Inf, -0.5, 0.3, 1.1, Inf))
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n), cuts,
                     labels = c("a", "b", "c", "d")[seq_len(K)]),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                if (grp) "+ (1 | g)"))
  ws <- character(0)
  t0 <- proc.time()[["elapsed"]]
  fit <- withCallingHandlers(
    frm(fo, data = d, family = cumulative(), REML = TRUE),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  sdr <- frmtmb:::sdr_of(fit)
  an <- fit$cache$se_fit_an
  X <- as.matrix(d[, xs])
  qx <- qr(X)
  Qx <- qr.Q(qx)
  Ri <- backsolve(qr.R(qx), diag(deg))
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  pars <- list(a1 = 0, a2 = numeric(K - 2L))
  if (grp) pars$theta <- log(0.4)
  pars$gamma <- rep(0, deg)
  if (grp) pars$b <- rep(0, ng)
  nll <- function(p) {
    getAll(p)
    eta <- drop(Qx %*% gamma)
    if (grp) eta <- eta + b[gi]
    cut <- a1
    if (K > 2) cut <- c(a1, a1 + cumsum(exp(a2)))
    Fc <- lapply(seq_along(cut), function(j) 1 / (1 + exp(-(cut[j] - eta))))
    pr <- Fc[[1]]
    out <- -sum((y == 1) * log(pr))
    for (j in 2:K) {
      pj <- if (j < K) Fc[[j]] - Fc[[j - 1]] else 1 - Fc[[K - 1]]
      out <- out - sum((y == j) * log(pj))
    }
    if (grp) out <- out - sum(dnorm(b, 0, exp(theta), log = TRUE))
    out
  }
  obj <- MakeADFun(nll, pars, random = c("gamma", if (grp) "b"),
                   silent = TRUE)
  opt <- q(nlminb(obj$par, obj$fn, obj$gr))
  he <- optimHess(opt$par, obj$fn, obj$gr)
  V <- as.matrix(solve(sdreport(obj, getJointPrecision = TRUE)$jointPrecision))
  nm <- names(obj$env$last.par.best)
  ig <- which(nm == "gamma")
  Vb <- matrix(0, deg, deg)
  Vb[qx$pivot, qx$pivot] <- Ri %*% V[ig, ig] %*% t(Ri)
  marg <- sqrt(diag(Vb))
  sm <- q(summary(fit))$fixed
  pkg <- sm[xs, "Est.Error"]
  cat(sprintf(paste("RESULT %s K %d grp %d deg %d seed %d k %d: np %d lost [%s]",
                    "| remeasured %s | ref outer eigen %s |",
                    "coef NaN %d, pkg/ref %s | logLik diff %.3g | warnings %d | %.1fs\n"),
              arm, K, grp, deg, seed, k, length(fit$opt$par),
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              format(isTRUE(an$remeasured)),
              paste(format(eigen(he, only.values = TRUE)$values, digits = 3),
                    collapse = " "),
              sum(is.na(pkg)),
              if (any(is.finite(pkg))) paste(format(range(pkg / marg,
                                                         na.rm = TRUE),
                                                   digits = 4),
                                            collapse = "..") else "none",
              fit$opt$objective - opt$objective,
              length(ws), proc.time()[["elapsed"]] - t0))
  for (w in unique(ws)) cat("   W:", substr(gsub("\n", " ", w), 1, 140), "\n")
}
cat("DONE\n")

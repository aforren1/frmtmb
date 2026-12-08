# Lane seremeas: dev/seremeas-small.R that also prints the coefficient SEs (SEVALS lines).
# Re-review of lane cumse, fix round 2: the axis rule estimates a row's
# noise as the largest asymmetry in it. With one outer parameter there is
# no off-diagonal, E is 0 and the rule cannot ask; with two, one entry
# decides. Cumulative REML of x..x^7 (no intercept, x in [1, 2]) with K
# categories and optionally (1 | g), against an RTMB REML reference
# (coefficients inner on an orthonormal basis; group effects inner).
#   Rscript cumse-rr-small.R <base|lane> <K: 2|3> <group: 0|1> <seeds> <ks>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
K <- as.integer(a[2])
grp <- a[3] == "1"
seeds <- eval(parse(text = a[4]))
ks <- eval(parse(text = a[5]))
deg <- 7L
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib" else
  "C:/Users/adf44/source/r/rellib-r27"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")), "arm", arm, "K", K, "group", grp,
    "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
for (seed in seeds) for (k in ks) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  cuts <- if (K == 2) c(-Inf, 0.4, Inf) else c(-Inf, 0, 0.8, Inf)
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n), cuts,
                     labels = c("lo", "mid", "hi")[seq_len(K)]),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                if (grp) "+ (1 | g)"))
  ws <- character(0)
  fit <- withCallingHandlers(
    frm(fo, data = d, family = cumulative(), REML = TRUE),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  sdr <- frmtmb:::sdr_of(fit)
  h <- fit$cache$hessian_fixed
  rat <- if (is.matrix(h$H) && is.matrix(h$E)) {
    abs(diag(h$H)) / pmax(apply(abs(h$E), 1, max), 0)
  }
  an <- fit$cache$se_fit_an
  # reference
  X <- as.matrix(d[, xs])
  qx <- qr(X)
  Qx <- qr.Q(qx)
  Ri <- backsolve(qr.R(qx), diag(deg))
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  pars <- list(a1 = 0)
  if (K == 3) pars$a2 <- 0
  if (grp) pars$theta <- log(0.4)
  pars$gamma <- rep(0, deg)
  if (grp) pars$b <- rep(0, ng)
  nll <- function(p) {
    getAll(p)
    eta <- drop(Qx %*% gamma)
    if (grp) eta <- eta + b[gi]
    F1 <- 1 / (1 + exp(-(a1 - eta)))
    out <- if (K == 2) {
      -sum((y == 1) * log(F1) + (y == 2) * log(1 - F1))
    } else {
      F2 <- 1 / (1 + exp(-(a1 + exp(a2) - eta)))
      -sum((y == 1) * log(F1) + (y == 2) * log(F2 - F1) +
             (y == 3) * log(1 - F2))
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
  cat(sprintf("SEVALS K %d grp %d seed %d k %d: %s\n", K, grp, seed, k,
              paste(sprintf("%.10g", pkg), collapse = " ")))
  cat(sprintf(paste("RESULT %s K %d grp %d seed %d k %d: np %d lost [%s]",
                    "| diag/noise %s | remeasured %s | ref outer eigen %s |",
                    "coef NaN %d, pkg/marg %s | warnings %d\n"),
              arm, K, grp, seed, k, length(fit$opt$par),
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              paste(format(rat, digits = 3), collapse = " "),
              format(isTRUE(an$remeasured)),
              paste(format(eigen(he, only.values = TRUE)$values, digits = 3),
                    collapse = " "),
              sum(is.na(pkg)),
              if (any(is.finite(pkg))) paste(format(range(pkg / marg,
                                                         na.rm = TRUE),
                                                   digits = 4),
                                            collapse = "..") else "none",
              length(ws)))
}

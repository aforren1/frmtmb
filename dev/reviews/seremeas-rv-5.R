# Review of lane seremeas: rv-3's designs whose SE ratio moved with the
# ulp draw. Reference 1: RTMB REML at the package's outer estimates (as
# test-se-axis.R's axis_reference()). Reference 2: the outer SEs from a
# Richardson Hessian of the package's own AD gradient.
#   Rscript seremeas-rv-5.R <base|lane> <K> <group 0|1> <deg> <lo> <hi> <seeds> <ks>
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
  fit <- q(frm(fo, data = d, family = cumulative(), REML = TRUE))
  sdr <- frmtmb:::sdr_of(fit)
  th <- fit$opt$par
  at <- c(th[names(th) == "tau_raw"], th[names(th) == "theta"])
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
    out <- -sum((y == 1) * log(Fc[[1]]))
    for (j in 2:K) {
      pj <- if (j < K) Fc[[j]] - Fc[[j - 1]] else 1 - Fc[[K - 1]]
      out <- out - sum((y == j) * log(pj))
    }
    if (grp) out <- out - sum(dnorm(b, 0, exp(theta), log = TRUE))
    out
  }
  obj <- MakeADFun(nll, pars, random = c("gamma", if (grp) "b"), silent = TRUE)
  g_at <- obj$gr(at)
  rp <- sdreport(obj, par.fixed = at, getJointPrecision = TRUE)
  V <- as.matrix(solve(rp$jointPrecision))
  ig <- which(names(obj$env$last.par) == "gamma")
  Vb <- matrix(0, deg, deg)
  Vb[qx$pivot, qx$pivot] <- Ri %*% V[ig, ig] %*% t(Ri)
  ref1 <- sqrt(diag(Vb))
  # the RTMB outer Hessian by Richardson, at the same point
  Hr <- numDeriv::jacobian(function(x) as.numeric(obj$gr(x)), at, method = "Richardson")
  Hr <- (Hr + t(Hr)) / 2
  # the package's outer Hessian by Richardson, at its estimates
  Hp <- numDeriv::jacobian(function(x) as.numeric(fit$obj$gr(x)), th, method = "Richardson")
  Hp <- (Hp + t(Hp)) / 2
  fit$obj$fn(th)
  sm <- q(summary(fit))$fixed
  pkg <- sm[xs, "Est.Error"]
  se_outer <- sqrt(diag(sdr$cov.fixed))
  se_rich <- sqrt(diag(solve(Hp)))
  cat(sprintf("RESULT %s K %d grp %d deg %d seed %d k %d: lost [%s] | rtmb |grad| at pkg est %.2e | coef pkg/ref-at-est %s | outer pkg/Richardson %s | rtmb sdreport outer H / Richardson diag %s\n",
              arm, K, grp, deg, seed, k,
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              max(abs(g_at)),
              paste(format(range(pkg / ref1), digits = 4), collapse = ".."),
              paste(format(se_outer / se_rich, digits = 4), collapse = " "),
              paste(format(diag(solve(rp$cov.fixed)) / diag(Hr), digits = 4), collapse = " ")))
}
cat("DONE\n")

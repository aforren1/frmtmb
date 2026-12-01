# Lane cumse, fix round 1, F2: the package's outer Hessian of the review's
# degree-7 cumulative REML fit (fit$cache$hessian_fixed$H) against the RTMB
# reference's optimHess(), in the package's order (theta, tau_1, tau_2),
# and the marginal outer covariance each gives once the lost threshold's
# diagonal is replaced by the objective's measured curvature.
#   Rscript dev/cumse-f2hess.R <seeds>
seeds <- eval(parse(text = commandArgs(trailingOnly = TRUE)[1]))
.libPaths(c("C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
deg <- 7L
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
  fit <- suppressWarnings(suppressMessages(
    frm(fo, data = d, family = cumulative(), REML = TRUE)))
  s <- frmtmb:::sdr_of(fit)
  H <- fit$cache$hessian_fixed$H
  X <- as.matrix(d[, xs])
  Qx <- qr.Q(qr(X))
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  I1 <- as.numeric(y == 1); I2 <- as.numeric(y == 2)
  I3 <- as.numeric(y == 3)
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
  he <- optimHess(opt$par, obj$fn, obj$gr)[c(3, 1, 2), c(3, 1, 2)]
  cat(sprintf("seed %d lost [%s]\n", seed,
              paste(names(s$se_lost), s$se_lost, collapse = ",")))
  cat("  package H:", if (is.null(H)) "NULL" else format(H, digits = 6), "\n")
  cat("  ref H    :", format(he, digits = 6), "\n")
  Vr <- solve(he)
  cat("  ref marginal Vf:", format(Vr, digits = 6), "\n")
  if (!is.null(H) && all(dim(H) == 3L)) {
    H2 <- H
    H2[2, 2] <- he[2, 2]
    cat("  solve(package H, ref h_aa):", format(solve(H2), digits = 6), "\n")
  }
}

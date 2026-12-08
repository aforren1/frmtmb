# Review of lane seremeas: cumulative REML, K = 4, x..x^6, x in [1, 2], no
# group (rv-3/rv-5 design K4g0d6). The first threshold's outer SE against
# Richardson Hessians of the package's AD gradient at two step sizes, with
# the finite-difference Hessian's diagonal, noise and the gate's inputs.
#   Rscript seremeas-rv-6.R <base|lane> <seeds> <ks>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
ks <- eval(parse(text = a[3]))
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")), "arm", arm, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
K <- 4L
deg <- 6L
for (seed in seeds) for (k in ks) {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::runif(n, 1, 2), g = factor(rep(1:30, length.out = n)))
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                     c(-Inf, -0.5, 0.3, 1.1, Inf), labels = c("a", "b", "c", "d")),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:deg), collapse = " + ")))
  fit <- q(frm(fo, data = d, family = cumulative(), REML = TRUE))
  sdr <- frmtmb:::sdr_of(fit)
  p <- fit$opt$par
  h <- fit$cache$hessian_fixed
  H <- h$H
  E <- h$E
  ne <- apply(abs(E), 1, max)
  rich <- function(dd) {
    J <- numDeriv::jacobian(function(x) as.numeric(fit$obj$gr(x)), p,
                            method = "Richardson",
                            method.args = list(d = dd, r = 6))
    (J + t(J)) / 2
  }
  R1 <- rich(1e-4)
  R2 <- rich(1e-2)
  fit$obj$fn(p)
  se_pkg <- sqrt(diag(sdr$cov.fixed))
  se_r1 <- sqrt(diag(solve(R1)))
  se_r2 <- sqrt(diag(solve(R2)))
  cat(sprintf("RESULT %s seed %d k %d: se_pkg %s | se_rich(1e-4) %s | se_rich(1e-2) %s | Hdiag %s | Rdiag %s | noise %s | |d|/noise %s | units %s | H12 %.6g R12 %.6g | cor12 pkg %.6f rich %.6f\n",
              arm, seed, k,
              paste(sprintf("%.6g", se_pkg), collapse = " "),
              paste(sprintf("%.6g", se_r1), collapse = " "),
              paste(sprintf("%.6g", se_r2), collapse = " "),
              paste(sprintf("%.6g", diag(H)), collapse = " "),
              paste(sprintf("%.6g", diag(R1)), collapse = " "),
              paste(sprintf("%.3g", ne), collapse = " "),
              paste(sprintf("%.3g", abs(diag(H)) / ne), collapse = " "),
              paste(sprintf("%.3g", fit$par_units %||% rep(1, length(p))), collapse = " "),
              H[1, 2], R1[1, 2],
              H[1, 2] / sqrt(H[1, 1] * H[2, 2]), R1[1, 2] / sqrt(R1[1, 1] * R1[2, 2])))
}
cat("DONE\n")

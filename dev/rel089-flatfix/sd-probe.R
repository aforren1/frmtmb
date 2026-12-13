# rel089 flat fix, main's second-difference rule: before coding it, the
# objective along each flat direction the installed build names, on the
# flagged fits main lists. Per direction v (natural units, unit length at
# unit diagonal) and a target rise R: t = sqrt(2 R / (tol * big)), big the
# largest eigenvalue of the scaled Hessian; the rises f(x +/- t v) - f(x),
# the curvature ratio (f+ + f- - 2 f0) / t^2 / big, and the same at t / 2
# (a quadratic direction gives the same ratio at both).
#   Rscript dev/rel089-flatfix/sd-probe.R > dev/rel089-flatfix/sd-probe.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
source("dev/fitcorpus/lib.R")
q <- function(expr) withCallingHandlers(expr,
  warning = function(w) invokeRestart("muffleWarning"),
  message = function(m) invokeRestart("muffleMessage"))
tol <- ns$cert_flat_tol
probe <- function(lab, fit) {
  fl <- fit$cert$evidence$flat
  cat(sprintf("\n== %s: level %s flat %s ratio %.3g coords %s pars %s\n", lab,
              fit$cert$level, fl$flat, fl$ratio %||% NA, fl$coords %||% NA,
              paste(fl$pars, collapse = "+")))
  N <- attr(fl$pars, "null")
  H <- attr(fl$pars, "hess")
  if (!is.matrix(N)) return(invisible())
  obj <- fit$obj
  p <- as.numeric(fit$opt$par)
  st <- ns$obj_state_save(obj)
  on.exit(ns$obj_state_restore(obj, st))
  fn <- function(x) {
    ns$obj_state_restore(obj, st)
    v <- tryCatch(suppressWarnings(as.numeric(obj$fn(x))), error = function(e) NaN)
    if (length(v) != 1) NaN else v
  }
  f0 <- fn(p)
  D <- sqrt(abs(diag(H)))
  keep <- rowSums(abs(N)) > 0 | TRUE
  S <- H / outer(D, D)
  big <- max(abs(eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values))
  cat(sprintf("   f0 %.10g  big %.4g  columns %d\n", f0, big, ncol(N)))
  for (j in seq_len(ncol(N))) {
    v <- N[, j]
    for (R in c(1, 1e-2, 1e-4)) {
      t <- sqrt(2 * R / (tol * big))
      one <- function(tt) {
        fp <- fn(p + tt * v); fm <- fn(p - tt * v)
        c(fp - f0, fm - f0, (fp + fm - 2 * f0) / tt^2 / big)
      }
      a <- one(t); b <- one(t / 2)
      cat(sprintf("   dir %d R %-6g t %.3g: rises %.3g %.3g ratio %.3g | at t/2: rises %.3g %.3g ratio %.3g\n",
                  j, R, t, a[1], a[2], a[3], b[1], b[2], b[3]))
    }
  }
}
`%||%` <- function(a, b) if (is.null(a)) b else a
# test-se-reparam.R's body
set.seed(2)
n <- 2000
d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
d$y <- sin(3 * d$x) + 0.05 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
f <- bf(y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b4 * x4 + b5 * x5 +
          b6 * x6 + A * exp(-k * z),
        b0 + b1 + b2 + b3 + b4 + b5 + b6 + A + k ~ 1, nl = TRUE)
l0 <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6, data = d)
probe("se-reparam body", q(frm(f, data = d, start = list(beta = c(unname(stats::coef(l0)), 0.05, 0.5)))))
# corpus
for (id in c("d-alias-ri-reml", "d-nl-ridge-weakprior", "n-skewn-three-bodies")) {
  cs <- fc_load_cases(id)[[1]]
  probe(paste(id, "k=0"), q(cs$fit(fc_draw_data(cs, if (id == "n-skewn-three-bodies") 4 else 0))))
}
# probe6 seed 3 REML
set.seed(3)
nn <- 300L
da <- data.frame(x = stats::rnorm(nn), g = factor(rep(1:30, length.out = nn)))
da$g2 <- factor(paste0("h", as.integer(da$g)))
da$y <- 1 + 0.5 * da$x + stats::rnorm(30L, 0, 0.7)[da$g] + stats::rnorm(nn, 0, 0.5)
set.seed(103)
da$h <- factor(sample(12L, nn, TRUE))
probe("probe6 seed 3 REML", q(frm(y ~ x + (1 | g) + (1 | g2) + (1 | h), data = da, REML = TRUE)))
# test-se-limit.R's poisson two counts
dp <- data.frame(x = c(seq(0, 10, length.out = 30), 15 - 1e-3, 15), y = c(rep(0L, 30), 1L, 1L))
probe("poisson two counts 1e-3", q(frm(y ~ x, family = poisson(), data = dp)))
cat("SD PROBE DONE\n")

# rel089 flat fix, main's V1 question: on test-se-reparam.R's nonlinear
# body (seed 2, A = 0.05), is the SE shown along the flat direction too
# large? Along the verdict's flat direction v (natural units, unit at
# unit diagonal): the objective's curvature (second differences at
# several steps) against the curvature the SE check's covariance implies
# (v' solve(V) v, V the covariance it kept, sdr$cov_fixed_raw), and the
# variance of v' theta under V against 1 / (objective's curvature) where
# v is an eigenvector. Also lm()'s SEs of b0..b6 with A and k held at the
# estimates (a lower bound for the joint ones).
#   Rscript dev/rel089-flatfix/body-se.R > dev/rel089-flatfix/body-se.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(2)
n <- 2000
d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
d$y <- sin(3 * d$x) + 0.05 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
f <- bf(y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b4 * x4 + b5 * x5 +
          b6 * x6 + A * exp(-k * z),
        b0 + b1 + b2 + b3 + b4 + b5 + b6 + A + k ~ 1, nl = TRUE)
l0 <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6, data = d)
fit <- suppressWarnings(frm(f, data = d, start = list(beta = c(unname(stats::coef(l0)), 0.05, 0.5))))
fl <- fit$cert$evidence$flat
cat("level", fit$cert$level, " flat", fl$flat, " ratio", signif(fl$ratio, 3), " coords", fl$coords, "\n")
N <- attr(fl$pars, "null")
sdr <- ns$sdr_of(fit)
V <- sdr$cov_fixed_raw
cat("SE check tier", fit$cache$se_fit_an$tier, "\n")
p <- as.numeric(fit$opt$par)
st <- ns$obj_state_save(fit$obj)
fn <- function(x) { ns$obj_state_restore(fit$obj, st); as.numeric(fit$obj$fn(x)) }
f0 <- fn(p)
Hse <- tryCatch(solve(V), error = function(e) NULL)
for (j in seq_len(NCOL(N))) {
  v <- N[, j]
  cs <- vapply(c(100, 1000, 10000), function(t) (fn(p + t * v) + fn(p - t * v) - 2 * f0) / t^2, 0)
  cse <- if (!is.null(Hse)) drop(t(v) %*% Hse %*% v) else NA
  cat(sprintf("direction %d: objective curvature at t = 1e2, 1e3, 1e4: %s; SE check's v' V^-1 v %.4g; ratio objective / SE check %.3g; sqrt %.3g\n",
              j, paste(signif(cs, 4), collapse = " "), cse, cs[2] / cse, sqrt(cs[2] / cse)))
  cat(sprintf("   var(v' theta) under V %.4g, sd %.4g; 1 / objective curvature %.4g, sd %.4g\n",
              drop(t(v) %*% V %*% v), sqrt(drop(t(v) %*% V %*% v)), 1 / cs[2], 1 / sqrt(cs[2])))
}
nm <- ns$outer_par_names(fit)
se_raw <- sqrt(diag(V))
names(se_raw) <- nm
cat("SEs the SE check kept (before the flat verdict):\n"); print(signif(se_raw, 4))
est <- fit$opt$par
A <- est[8]; kk <- est[9]
d$r <- d$y - A * exp(-kk * d$z)
cat("lm SEs with A and k held:\n")
print(signif(summary(stats::lm(r ~ x1 + x2 + x3 + x4 + x5 + x6, data = d))$coefficients[, 2], 4))
cat("BODY SE DONE\n")

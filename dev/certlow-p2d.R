# Lane certlow item 2 (d): the construction of test-cert-flat.R's new
# test (gaussian REML alias), SEs per parameter by eps.
source("dev/certlow-head.R")
set.seed(1)
n <- 300L; ng <- 30L
d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng), length.out = n)))
d$g2 <- factor(paste0("h", d$g))
d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] + stats::rnorm(n, 0, 0.5)
for (reml in TRUE) {
fit <- suppressWarnings(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = reml))
fl <- fit$cert$evidence$flat
N <- attr(fl$pars, "null"); H <- attr(fl$pars, "hess")
D <- sqrt(abs(diag(H)))
j <- which(names(fit$opt$par) != "theta")
sdr <- ns$sdr_of(fit)
cat("REML", reml, "par names:", names(fit$opt$par), " level", fit$cert$level, "\n")
print(round(N, 4))
for (eps in c(0, 1e-3, 0.05)) {
  N2 <- N
  for (c in seq_len(NCOL(N2))) N2[j, c] <- eps * sqrt(sum((N2[, c] * D)^2)) / D[j]
  s0 <- sdr
  s0$cov.fixed <- sdr$cov_fixed_raw %||% sdr$cov.fixed
  dimnames(s0$cov.fixed) <- dimnames(sdr$cov.fixed)
  s0[c("cov_fixed_prop", "cov_fixed_raw", "se_lost", "se_null")] <- NULL
  s1 <- ns$sdr_flat_lost(fit, s0, attr(fl$pars, "outer"), N2, H)
  cat("eps", eps, "se:", format(sqrt(diag(s1$cov.fixed)), digits = 3), "\n")
  cat("   raw se:", format(sqrt(diag(s0$cov.fixed)), digits = 3), "\n")
}
}

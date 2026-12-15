# Lane certlow item 2 (c): the mechanism of the OpenBLAS NaN rows, built
# on any BLAS. A cumulative fit with two aliased grouping factors gets the
# flat verdict on the two sds, with directions that load only on them.
# OpenBLAS gave such directions small loadings (below the naming cut) on
# other parameters. Here the verdict's directions are given a loading of
# `eps` (at unit diagonal) on the first threshold's internal parameter and
# on x, as such rounding would, and passed through sdr_flat_lost() as the
# verdict passes them; vcov() then shows which rows are NaN.
# Usage: Rscript dev/certlow-p2c.R <before|after>
source("dev/certlow-head.R")
set.seed(1)
n <- 300L
ng <- 30L
d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng), length.out = n)))
d$g2 <- factor(paste0("h", d$g))
lat <- 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] + stats::rlogis(n)
d$y <- as.integer(cut(lat, c(-Inf, -1, 0, 1, Inf)))
for (eps in c(0, 1e-8, 1e-5, 1e-3, 0.05)) {
  fit <- suppressWarnings(frm(y ~ x + (1 | g) + (1 | g2), data = d,
                              family = cumulative()))
  fl <- fit$cert$evidence$flat
  N <- attr(fl$pars, "null")
  H <- attr(fl$pars, "hess")
  on <- ns$outer_par_names(fit)
  D <- sqrt(abs(diag(H)))
  j <- match(c("x", "tau_raw_1"), on)
  if (anyNA(j)) j <- c(match("beta", names(fit$opt$par)), match("tau_raw", names(fit$opt$par)))
  N2 <- N
  for (c in seq_len(NCOL(N2))) {
    nrm <- sqrt(sum((N2[, c] * D)^2))
    N2[j, c] <- eps * nrm / D[j]
  }
  sdr <- fit$cache$sdr
  s0 <- sdr
  s0$cov.fixed <- sdr$cov_fixed_raw %||% sdr$cov.fixed
  dimnames(s0$cov.fixed) <- dimnames(sdr$cov.fixed)
  s0$cov_fixed_prop <- NULL
  s0$cov_fixed_raw <- NULL
  s0$se_lost <- NULL
  s0$se_null <- NULL
  fit$cache$se_flat_null <- N2
  fit$cache$sdr <- ns$sdr_flat_lost(fit, s0, attr(fl$pars, "outer"), N2, H)
  se <- sqrt(diag(suppressWarnings(vcov(fit))))
  nanr <- names(se)[!is.finite(se)]
  cat(sprintf("eps %-6g level %s named [%s] | vcov NaN rows: %s\n", eps,
              fit$cert$level, paste(attr(fl$pars, "outer"), collapse = ","),
              if (length(nanr)) paste(nanr, collapse = ",") else "none"))
}
cat("P2C DONE\n")

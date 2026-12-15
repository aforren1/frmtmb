# Lane certlow item 2 (e): the vcov() NaN rows, with the flat direction
# built rather than read from a verdict, so that no rounding decides it:
# a cumulative fit with two aliased grouping factors, the direction
# theta_1 - theta_2 (unit diagonal) given a loading eps on every other
# parameter, passed through sdr_flat_lost() as the flat verdict passes
# its directions. 20 ulp draws of x.
# Usage: Rscript dev/certlow-p2e.R <before|after>
source("dev/certlow-head.R")
set.seed(1)
n <- 300L; ng <- 30L
d0 <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng), length.out = n)))
d0$g2 <- factor(paste0("h", d0$g))
lat <- 0.5 * d0$x + stats::rnorm(ng, 0, 0.7)[d0$g] + stats::rlogis(n)
d0$y <- as.integer(cut(lat, c(-Inf, -1, 0, 1, Inf)))
res <- list()
for (k in 0:19) {
  d <- d0; d$x <- d0$x * (1 + 2e-15 * k)
  fit <- suppressMessages(suppressWarnings(
    frm(y ~ x + (1 | g) + (1 | g2), data = d, family = cumulative())))
  sdr <- ns$sdr_of(fit)
  V0 <- sdr$cov_fixed_raw %||% sdr$cov.fixed
  H <- solve(V0)
  D <- sqrt(abs(diag(H)))
  pn <- names(fit$opt$par)
  th <- which(pn == "theta")
  for (eps in c(0, 1e-3, 0.05)) {
    N <- matrix(0, length(pn), 1)
    N[th, 1] <- c(1, -1) / D[th]
    nrm <- sqrt(sum((N[, 1] * D)^2))
    N[-th, 1] <- eps * nrm / D[-th]
    s0 <- sdr
    s0$cov.fixed <- V0
    dimnames(s0$cov.fixed) <- dimnames(sdr$cov.fixed)
    s0[c("cov_fixed_prop", "cov_fixed_raw", "se_lost", "se_null")] <- NULL
    on <- ns$outer_par_names(fit)
    f2 <- fit
    f2$cache <- list2env(as.list(fit$cache))
    f2$cache$se_flat_null <- N
    f2$cache$sdr <- ns$sdr_flat_lost(f2, s0, on[th], N, H)
    se <- sqrt(diag(suppressWarnings(vcov(f2))))
    res[[length(res) + 1]] <- data.frame(k = k, eps = eps,
      nan = paste(names(se)[!is.finite(se)], collapse = ","))
  }
}
r <- do.call(rbind, res)
for (e in unique(r$eps)) {
  z <- r[r$eps == e, ]
  tab <- table(ifelse(nzchar(z$nan), z$nan, "none"))
  cat(sprintf("eps %-6g vcov NaN rows over %d draws: %s\n", e, nrow(z),
              paste(names(tab), tab, sep = " x", collapse = "; ")))
}
cat("P2E DONE\n")

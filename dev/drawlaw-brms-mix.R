# Lane drawlaw, backlog 6474: brms 2.23.0 (default priors) on
# mixture(poisson, poisson) fitted to one-component data (the sweep
# generator, 300 rows, seeds given), the reference for predict()'s
# heavy tail. 4 chains of 2000 after 1000 warmup, seed 11; one compile,
# then update(newdata = ). Per seed: max R-hat, divergences, the
# posterior quantiles of the coefficients and weights, and the rows'
# means of posterior_epred() and of posterior_predict() against the
# truth exp(1 + 0.3 x); the Pareto k of posterior_epred()'s upper tail
# per row (posterior::pareto_khat).
# Usage: Rscript dev/drawlaw-brms-mix.R <seed> [...]
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("brms", format(packageVersion("brms")), "\n")
n <- 300L
source("dev/ppdraw-sweep-gen.R")
b0 <- NULL
for (seed in as.integer(args)) {
  d <- gen("mixture_poisson", "boundary", seed)
  truth <- exp(1 + 0.3 * d$x)
  t0 <- proc.time()[[3]]
  fam <- brms::mixture("poisson", "poisson")
  b <- suppressMessages(suppressWarnings(if (is.null(b0)) {
    brms::brm(brms::bf(y ~ x), family = fam, data = d, chains = 4,
              iter = 3000, warmup = 1000, seed = 11, refresh = 0, cores = 1)
  } else {
    update(b0, newdata = d, chains = 4, iter = 3000, warmup = 1000,
           seed = 11, refresh = 0, cores = 1, recompile = FALSE)
  }))
  if (is.null(b0)) b0 <- b
  rh <- max(brms::rhat(b), na.rm = TRUE)
  ndiv <- sum(subset(brms::nuts_params(b), Parameter == "divergent__")$Value)
  ep <- brms::posterior_epred(b)
  set.seed(1)
  pp <- brms::posterior_predict(b)
  kh <- apply(ep, 2, function(v) posterior::pareto_khat(v, tail = "right"))
  cat(sprintf("== seed %d brms %.0f s draws %d max rhat %.3f divergent %d | epred mae %.4g median-row |err| %.4g | predict mae %.4g | khat rows median %.3f max %.3f > 0.7 on %d of %d\n",
              seed, proc.time()[[3]] - t0, nrow(ep), rh, ndiv,
              mean(abs(colMeans(ep) - truth)),
              stats::median(abs(colMeans(ep) - truth)),
              mean(abs(colMeans(pp) - truth)), stats::median(kh), max(kh),
              sum(kh > 0.7), length(kh)))
  A <- as.matrix(b)
  A <- A[, grep("^(b_|theta)", colnames(A)), drop = FALSE]
  print(round(t(apply(A, 2, stats::quantile, c(0.01, 0.05, 0.5, 0.95,
                                                0.99))), 3))
  saveRDS(list(ep_mean = colMeans(ep), pp_mean = colMeans(pp), kh = kh,
               truth = truth, A = A),
          sprintf("dev/drawlaw-out/brmsmix-%d.rds", seed))
}
cat("DONE\n")

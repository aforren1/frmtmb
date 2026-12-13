# Reviewer of lane nestq: the alpha -> +Inf limit of the five data seeds
# in closed form (lim_nll()), maximized over the other five parameters by
# BFGS then Nelder-Mead, from the Laplace fit (quadrature = FALSE, default
# start; base build). Compared with the lane's limit references (alpha
# held at 1e6, Nelder-Mead capped at 100 iterations). Checks lim_nll()
# against my_nll() at alpha 1e8 at the seed 20261212 end.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/nestq-rev-common.R")
lane_lim <- c(`20261209` = 143.1607256344, `20261210` = 147.2441597431,
              `20261211` = 150.5464752919, `20261212` = 154.6480553802,
              `20261213` = 154.9567402685)
lane_ref <- c(`20261209` = 143.0873492156, `20261210` = 147.2441597431,
              `20261211` = 150.1447235703, `20261212` = 154.6480553802,
              `20261213` = 154.9567402685)
res <- list()
for (seed in 20261209:20261213) {
  d <- sim(seed)
  lf <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal())))
  p0 <- lf$opt$par[-4]
  t0 <- proc.time()[[3]]
  fn <- function(q) tryCatch(lim_nll(q, d), error = function(e) 1e10)
  o1 <- optim(p0, fn, method = "BFGS",
              control = list(reltol = 1e-14, maxit = 500, ndeps = rep(1e-5, 5)))
  o2 <- optim(o1$par, fn, method = "Nelder-Mead",
              control = list(reltol = 1e-14, maxit = 2000))
  o3 <- optim(o2$par, fn, method = "BFGS",
              control = list(reltol = 1e-14, maxit = 500, ndeps = rep(1e-6, 5)))
  best <- if (o3$value < o2$value) o3 else o2
  cat(sprintf("seed %d: limit (closed form) %s  BFGS %s code %d, NM %s code %d, BFGS2 %s code %d  (%.1fs)\n",
              seed, f10(best$value), f10(o1$value), o1$convergence,
              f10(o2$value), o2$convergence, f10(o3$value), o3$convergence,
              proc.time()[[3]] - t0))
  cat(sprintf("   lane limit %s (lane - mine %+.5f); lane reference %s (ref - my limit %+.5f)\n",
              f10(lane_lim[[as.character(seed)]]),
              lane_lim[[as.character(seed)]] - best$value,
              f10(lane_ref[[as.character(seed)]]),
              lane_ref[[as.character(seed)]] - best$value))
  cat("   point:", paste(format(best$par, digits = 8), collapse = " "), "\n")
  res[[as.character(seed)]] <- best
}
saveRDS(res, "dev/nestq-rev-limit.rds")
# check the closed form against the general integral at a huge alpha
d <- sim(20261212L)
q <- res[["20261212"]]$par
for (a in c(1e6, 1e8)) {
  p <- c(q[1:3], a, q[4:5])
  t0 <- proc.time()[[3]]
  v <- my_nll(p, d)
  cat(sprintf("seed 20261212 at the limit end: my_nll alpha %g = %s, lim_nll = %s, diff %+.2e (%.1fs)\n",
              a, f10(v), f10(lim_nll(q, d)), v - lim_nll(q, d), proc.time()[[3]] - t0))
}
cat("done\n")

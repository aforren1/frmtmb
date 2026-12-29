# Which verdict GEV fits near xi = -1 reach (the log1p link).
#   Rscript dev/prune-ends.R <lib> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
sh <- as.integer(a[2]); S <- as.integer(a[3])
g <- expand.grid(seed = 1:60, xi = c(-0.9, -0.97, -1, -1.03), n = c(60, 400))
for (i in which(seq_len(nrow(g)) %% S == sh)) {
  r <- g[i, ]; set.seed(r$seed + 1000 * r$n); x <- rnorm(r$n)
  y <- 0.3 * x + ((-log(runif(r$n)))^(-r$xi) - 1) / r$xi
  k <- character(0)
  m <- withCallingHandlers(tryCatch(frm(y ~ x, family = gen_extreme_value(), data = data.frame(x, y)), error = function(e) NULL),
    warning = function(c) { k <<- c(k, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) { k <<- c(k, class(c)[1]); invokeRestart("muffleMessage") })
  cat("GEV", r$xi, r$n, paste(sort(unique(grep("gev", k, value = TRUE))), collapse = ";"), "\n")
}

# Reviewer of lane nestq: lim_nll() (closed form at alpha = +Inf) against
# the general integral at alpha 1e4, 1e6 and 1e7 at the limit's end, by
# two codes: the reviewer's my_nll() and the lane's true_v()
# (dev/nestq-truev.R with the dstarts density), seeds 20261211, 20261212.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/nestq-rev-common.R")
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^dsn <- ", src):(grep("^# -log L by nested", src) - 1)]))
source("dev/nestq-truev.R")
lim <- readRDS("dev/nestq-rev-limit.rds")
for (seed in c(20261211L, 20261212L)) {
  d <- sim(seed)
  q <- lim[[as.character(seed)]]$par
  cat(sprintf("seed %d lim_nll %s\n", seed, f10(lim_nll(q, d))))
  for (a in if (seed == 20261211L) c(1e4, 1e6, 1e7) else 1e7) {
    p <- c(q[1:3], a, q[4:5])
    t0 <- proc.time()[[3]]
    v1 <- tryCatch(my_nll(p, d), error = function(e) NA_real_)
    v2 <- tryCatch(true_v(p, d), error = function(e) NA_real_)
    cat(sprintf("  alpha %-6g my_nll %s true_v %s (%.1fs)\n", a, f10(v1), f10(v2),
                proc.time()[[3]] - t0))
  }
}
cat("done\n")

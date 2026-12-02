# Lane drawlaw, fix round 1 (review finding 2): predict() with its
# summary, 1000 draws, on an unfired poisson GLM of n rows, base against
# the lane: the time of two calls, gc()'s "max used" after a reset (the
# review's instrument) and the process's peak working set before and
# after (ps), in a fresh process per arm and n.
# Usage: Rscript dev/drawlaw-big.R <lib or "base"> <n>
args <- commandArgs(TRUE)
lib <- args[1]
n <- as.integer(args[2])
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
q <- function(expr) suppressMessages(suppressWarnings(expr))
peak <- function() ps::ps_memory_full_info()[["peak_wset"]] / 2^20
set.seed(8)
db <- data.frame(x = stats::rnorm(n))
db$y <- stats::rpois(n, exp(1 + 0.3 * db$x))
fb <- q(frm(bf(y ~ x), family = poisson(), data = db))
for (r in 1:2) {
  p0 <- peak()
  invisible(gc(reset = TRUE))
  set.seed(1)
  t0 <- proc.time()[[3]]
  sb <- q(predict(fb, ndraws = 1000))
  t1 <- proc.time()[[3]] - t0
  mx <- sum(gc()[, 6])
  cat(sprintf("n %6d call %d summary predict %6.2f s | gc max used %6.0f MB | peak working set %6.0f MB (before %6.0f) | fire %s | est sum %.6f\n",
              n, r, t1, mx, peak(), p0,
              isTRUE(fb$cache[["draw_check"]]$fire), sum(sb[, "Estimate"])))
}

# Review of lane drawlaw (6474's check): the cost of predict() with its
# summary on an unfired poisson GLM by rows and ndraws, with the Estimate
# column's check (summary, robust = FALSE) and without it (robust = TRUE),
# and the peak memory gc() reports.
# Usage: Rscript drawlaw-rv-scale.R <lib|base>
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
q <- function(expr) suppressMessages(suppressWarnings(expr))
set.seed(8)
n <- 20000
db <- data.frame(x = stats::rnorm(n))
db$y <- stats::rpois(n, exp(1 + 0.3 * db$x))
fb <- q(frm(bf(y ~ x), family = poisson(), data = db))
for (nr in c(5000, 20000)) for (nd in c(250, 500, 1000, 2000)) {
  for (rob in c(FALSE, TRUE)) {
    nd_ <- db[seq_len(nr), ]
    gc(reset = TRUE)
    set.seed(1)
    t0 <- proc.time()[[3]]
    s <- q(predict(fb, newdata = nd_, ndraws = nd, robust = rob))
    t1 <- proc.time()[[3]] - t0
    cat(sprintf("rows %5d ndraws %4d robust %-5s %7.2f s  gc max %6.0f MB\n",
                nr, nd, rob, t1, sum(gc()[, 6])))
  }
}
cat("DONE\n")

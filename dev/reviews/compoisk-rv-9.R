# Review of lane compoisk (lane build): compois() at counts above 1e9,
# with timestamps: the rate solve alone, then building the objective.
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ts <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
ts("frmtmb", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")))
for (m in c(5e8, 2e9)) {
  t0 <- proc.time()[[3]]
  v <- frmtmb:::cmp_solve(log(m), 1)
  ts(sprintf("cmp_solve(log(%g), nu = 1) = %s in %.1f s", m, format(v),
             proc.time()[[3]] - t0))
}
d <- data.frame(y = 2e9 + 1234)
ts("building compois() objective, 1 row y = 2e9")
t0 <- proc.time()[[3]]
ob <- frm(bf(y ~ 1), family = compois(), data = d, dry_run = "objective")$obj
ts(sprintf("built in %.1f s", proc.time()[[3]] - t0))
t0 <- proc.time()[[3]]
v <- ob$fn(ob$par)
ts(sprintf("one objective %s in %.1f s", format(v), proc.time()[[3]] - t0))
cat("RV9 DONE\n")

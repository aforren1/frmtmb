# Lane ppout, fix round 1: where a cumulative output's time goes, core
# predict(), 100 replicates x 1000 rows, worktree sources (load_all)
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
WT <- "C:/Users/adf44/source/r/frmtmb-wt-ppout"
suppressMessages(pkgload::load_all(WT, quiet = TRUE))
set.seed(20261203)
N <- 1000
d2 <- data.frame(x = rnorm(N))
d2$y <- ordered(cut(d2$x + rlogis(N), c(-Inf, -1, 0, 1, Inf),
                    labels = c("a", "b", "c", "d")))
fo <- frm(bf(y ~ x), family = cumulative(), data = d2)
for (o in c("random", "probability")) {
  pf <- file.path(WT, "dev/ppout-out", paste0("rprof-cum-", o, ".out"))
  Rprof(pf, interval = 0.005)
  t <- system.time(predict(fo, summary = FALSE, ndraws = 100, output = o))
  Rprof(NULL)
  sp <- summaryRprof(pf)
  cat("\n==", o, sprintf("%.2f s", t[["elapsed"]]), "\n")
  print(utils::head(sp$by.total[, c("total.time", "total.pct")], 30))
}

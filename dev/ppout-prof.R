# Lane ppout, fix round 1: where the remaining output time goes, on the
# worktree sources (pkgload::load_all()), 500 draws x 1000 rows.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
WT <- "C:/Users/adf44/source/r/frmtmb-wt-ppout"
suppressMessages({
  pkgload::load_all(WT, quiet = TRUE)
  pkgload::load_all(file.path(WT, "extensions/frmtmb.sample"), quiet = TRUE)
})
set.seed(20261203)
N <- 1000
d <- data.frame(x = rnorm(N))
d$yg <- rnorm(N, 1 + d$x)
d$yp <- rpois(N, exp(0.5 + 0.5 * d$x))
prof <- function(label, expr) {
  pf <- file.path(WT, "dev/ppout-out", paste0("rprof-", label, ".out"))
  Rprof(pf, interval = 0.005)
  t <- system.time(expr)
  Rprof(NULL)
  sp <- summaryRprof(pf)
  cat("\n==", label, sprintf("%.2f s", t[["elapsed"]]), "by.self top 12\n")
  print(utils::head(sp$by.self[, c("self.time", "self.pct")], 12))
  cat("by.total top 25\n")
  print(utils::head(sp$by.total[, c("total.time", "total.pct")], 25))
}
fg <- frm(bf(yg ~ x), family = gaussian(), data = d)
dg <- suppressWarnings(suppressMessages(
  frm_sample(fg, chains = 1, iter = 1000, warmup = 500, refresh = 0,
             seed = 7)))
fp <- frm(bf(yp ~ x), family = poisson(), data = d)
dpo <- suppressWarnings(suppressMessages(
  frm_sample(fp, chains = 1, iter = 1000, warmup = 500, refresh = 0,
             seed = 7)))
prof("random-gauss", posterior_predict(dg))
prof("quant-gauss", posterior_predict(dg, output = "quantile", p = 0.3))
prof("pit-pois", posterior_predict(dpo, output = "pit"))

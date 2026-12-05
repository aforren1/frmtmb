# Reviewer probe (lane ppout): cost of posterior_predict(output = ) on
# 4000 draws x 1000 rows. Data seed 20261203, chain seed 7.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(frmtmb.sample)})
cat("lib: frmtmb", dirname(find.package("frmtmb")), "| frmtmb.sample",
    dirname(find.package("frmtmb.sample")), "| brms",
    as.character(packageVersion("brms")), "\n")
cat("profmem capability:", capabilities("profmem"), "\n")
out_dir <- "C:/Users/adf44/source/r/frmtmb-wt-ppout/dev/reviews/ppout-rv-out"
set.seed(20261203)
N <- 1000
d <- data.frame(x = rnorm(N))
d$yg <- rnorm(N, 1 + d$x)
d$yp <- rpois(N, exp(0.5 + 0.5 * d$x))
peak <- function(expr) {
  invisible(gc(reset = TRUE))
  t <- system.time(r <- expr)
  g <- gc()
  list(r = r, t = t[["elapsed"]], peak_mb = sum(g[, ncol(g)]))
}
for (cs in list(list("yg", gaussian()), list("yp", poisson()))) {
  fit <- frm(bf(as.formula(paste(cs[[1]], "~ x"))), family = cs[[2]], data = d)
  ts <- system.time(ds <- suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 4, iter = 1500, warmup = 500, refresh = 0,
               seed = 7))))
  S <- nrow(as.matrix(ds$draws))
  cat(sprintf("\nFAMILY %s: %d draws, sampling %.1f s\n", cs[[2]]$family, S,
              ts[["elapsed"]]))
  for (o in list(list(), list(output = "probability"),
                 list(output = "density"), list(output = "pit"))) {
    set.seed(11)
    pk <- peak(do.call(posterior_predict, c(list(ds), o)))
    cat(sprintf("TIMING %-9s %-12s %4d x %4d  %7.2f s  %.3f ms/draw  peak %.0f Mb\n",
                cs[[2]]$family, o$output %||% "random", nrow(pk$r),
                ncol(pk$r), pk$t, 1000 * pk$t / nrow(pk$r), pk$peak_mb))
  }
  # the quantile on 200 draws, scaled
  pk <- peak(posterior_predict(ds, output = "quantile", p = 0.3,
                               draw_ids = 1:200))
  cat(sprintf("TIMING %-9s quantile      200 x %4d  %7.2f s  %.3f ms/draw  (x%d = %.0f s at %d draws)\n",
              cs[[2]]$family, ncol(pk$r), pk$t, 1000 * pk$t / 200, S / 200,
              pk$t * S / 200, S))
  # where pit spends, with memory
  pf <- file.path(out_dir, paste0("rprof-pit-", cs[[2]]$family, ".out"))
  Rprof(pf, memory.profiling = TRUE, interval = 0.005)
  r <- posterior_predict(ds, output = "pit", draw_ids = 1:500)
  Rprof(NULL)
  sp <- summaryRprof(pf, memory = "both")
  bt <- sp$by.total
  cat("  Rprof pit (500 draws), by.total top 25:\n")
  print(utils::head(bt[, c("total.time", "total.pct", "mem.total")], 25))
  bs <- sp$by.self
  cat("  by.self top 15:\n")
  print(utils::head(bs[, c("self.time", "self.pct", "mem.total")], 15))
  cat(sprintf("  allocated (Rprof mem.total of the top frame) %.0f Mb over 500 draws = %.2f Mb/draw\n",
              max(bt$mem.total), max(bt$mem.total) / 500))
  if (cs[[1]] == "yp") {
    pf <- file.path(out_dir, "rprof-quant-poisson.out")
    Rprof(pf, memory.profiling = TRUE, interval = 0.005)
    r <- posterior_predict(ds, output = "quantile", p = 0.3, draw_ids = 1:50)
    Rprof(NULL)
    sp <- summaryRprof(pf, memory = "both")
    cat("  Rprof quantile poisson (50 draws), by.self top 15:\n")
    print(utils::head(sp$by.self[, c("self.time", "self.pct", "mem.total")], 15))
  }
}
cat("\ndone\n")

# Lane ppout, fix round 1, finding 2: the cost of the outputs on the
# reviewer's cases (dev/reviews/ppout-rv-perf.R, ppout-rv-ord.R): 4000
# draws x 1000 rows, gaussian and poisson; cumulative through core
# predict(), 100 replicates x 1000 rows. Data seed 20261203, chains 7.
# Usage: Rscript dev/ppout-perf.R <arm>
#   before: the installed lane build (the code the review measured)
#   after:  the worktree sources through pkgload::load_all()
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a)) a[1] else "after"
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
WT <- "C:/Users/adf44/source/r/frmtmb-wt-ppout"
if (arm == "after") {
  suppressMessages({
    pkgload::load_all(WT, quiet = TRUE)
    pkgload::load_all(file.path(WT, "extensions/frmtmb.sample"),
                      quiet = TRUE)
  })
} else {
  suppressPackageStartupMessages({
    library(frmtmb)
    library(frmtmb.sample)
  })
}
cat("arm", arm, "| frmtmb from", getNamespaceInfo("frmtmb", "path"), "\n")
only <- if (length(a) > 1L) a[-1] else c("gaussian", "poisson", "cumulative")
set.seed(20261203)
N <- 1000
d <- data.frame(x = rnorm(N))
d$yg <- rnorm(N, 1 + d$x)
d$yp <- rpois(N, exp(0.5 + 0.5 * d$x))
outs <- list(list(), list(output = "probability"), list(output = "density"),
             list(output = "pit"), list(output = "quantile", p = 0.3))
res <- list()
for (cs in list(list("yg", gaussian()), list("yp", poisson()))) {
  if (!cs[[2]]$family %in% only) next
  fit <- frm(bf(as.formula(paste(cs[[1]], "~ x"))), family = cs[[2]],
             data = d)
  ds <- suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 4, iter = 1500, warmup = 500, refresh = 0,
               seed = 7)))
  for (o in outs) {
    set.seed(11)
    gc()
    t <- system.time(r <- do.call(posterior_predict, c(list(ds), o)))
    nm <- paste(cs[[2]]$family, o$output %||% "random")
    res[[nm]] <- r
    cat(sprintf("TIMING %-9s %-12s %4d x %4d  %7.2f s  %.3f ms/draw\n",
                cs[[2]]$family, o$output %||% "random", nrow(r), ncol(r),
                t[["elapsed"]], 1000 * t[["elapsed"]] / nrow(r)))
  }
}
if ("cumulative" %in% only) {
  set.seed(20261203)
  d2 <- data.frame(x = rnorm(N))
  d2$y <- ordered(cut(d2$x + rlogis(N), c(-Inf, -1, 0, 1, Inf),
                      labels = c("a", "b", "c", "d")))
  fo <- frm(bf(y ~ x), family = cumulative(), data = d2)
  S <- 100
  for (o in outs) {
    set.seed(11)
    t <- system.time(r <- do.call(predict, c(list(fo, summary = FALSE,
                                                  ndraws = S), o)))
    nm <- paste("cumulative", o$output %||% "random")
    res[[nm]] <- r
    cat(sprintf("TIMING cumulative %-12s %d x %d  %.2f s  %.2f ms/draw\n",
                o$output %||% "random", nrow(r), ncol(r), t[["elapsed"]],
                1000 * t[["elapsed"]] / S))
  }
}
saveRDS(res, file.path(WT, "dev/ppout-out", paste0("perf-", arm, ".rds")))
cat("PERF DONE\n")

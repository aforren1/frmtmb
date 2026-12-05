# Lane ppout: what an output costs beside random draws, on 1000 draws
# x 100 rows (gaussian and poisson), seed 20261203, chains seed 7.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(frmtmb.sample)})
cat("lib: frmtmb.sample", dirname(find.package("frmtmb.sample")), "\n")
set.seed(20261203)
d <- data.frame(x = rnorm(100))
d$yg <- rnorm(100, 1 + d$x)
d$yp <- rpois(100, exp(0.5 + 0.5 * d$x))
for (cs in list(list("yg", gaussian()), list("yp", poisson()))) {
  fit <- frm(bf(as.formula(paste(cs[[1]], "~ x"))), family = cs[[2]], data = d)
  ds <- suppressWarnings(suppressMessages(frm_sample(fit, chains = 2,
    iter = 1000, refresh = 0, seed = 7)))
  for (o in list(list(), list(output = "probability"),
                 list(output = "density"), list(output = "pit"),
                 list(output = "quantile", p = 0.3))) {
    t <- system.time(r <- do.call(posterior_predict, c(list(ds), o)))
    cat(sprintf("TIMING %s %-12s %4d x %3d  %.2f s\n", cs[[2]]$family,
                o$output %||% "random", nrow(r), ncol(r), t[["elapsed"]]))
  }
}

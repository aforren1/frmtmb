# Reviewer of lane gp: brms 2.23.0 on two questions.
#  pois:  posterior_predict() sd of an exact gp() poisson field on the data of
#         dev/gp-reml-draw.R (set.seed(9200), y ~ Poisson(exp(1 + sin(x)))),
#         2 chains of 2000, seed 1, at x 5.5, 10.5, 12, 15, 60, rows 5, 15.
#  names: variables() of y ~ gp(x1) + gp(x1, cov = "matern32") and
#         y ~ gp(x1, x2, k = 5) + gp(x1, k = 5) (data of dev/gp-brmsnames.R),
#         one chain of 300, seed 1: the sdgp/lscale order and the zgp names in
#         full, beside frmtmb's variables() on the lane.
# Args: what (pois|names)
args <- commandArgs(TRUE)
what <- args[1]
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(brms)})
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")),
    "brms", as.character(packageVersion("brms")), "\n")
if (what == "pois") {
  set.seed(9200)
  n <- 30
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- stats::rpois(n, exp(1 + sin(d$x)))
  nd <- data.frame(x = c(5.5, 10.5, 12, 15, 60, d$x[5], d$x[15]))
  t0 <- proc.time()[[3]]
  b <- brm(bf(y ~ gp(x)), data = d, family = poisson(), chains = 2, iter = 2000,
           seed = 1, refresh = 0, backend = "rstan")
  cat("brms wall", proc.time()[[3]] - t0, "\n")
  print(summary(b))
  pb <- posterior_predict(b, newdata = nd)
  cat("BRMS pois sd", paste(sprintf("%.3f", apply(pb, 2, sd)), collapse = " "), "\n")
  cat("BRMS pois mean", paste(sprintf("%.3f", colMeans(pb)), collapse = " "), "\n")
  pe <- posterior_epred(b, newdata = nd)
  cat("BRMS pois epred sd", paste(sprintf("%.3f", apply(pe, 2, sd)), collapse = " "), "\n")
} else {
  set.seed(5006)
  n <- 60
  d <- data.frame(x1 = sort(runif(n, 0, 10)), x2 = runif(n, 0, 10))
  d$y <- sin(d$x1) + 0.2 * rnorm(n)
  forms <- list(two_cov = y ~ gp(x1) + gp(x1, cov = "matern32"),
                pair = y ~ gp(x1, x2, k = 5) + gp(x1, k = 5))
  for (nm in names(forms)) {
    fo <- forms[[nm]]
    b <- suppressWarnings(brm(fo, data = d, family = gaussian(), chains = 1,
                              iter = 300, warmup = 150, refresh = 0, seed = 1,
                              silent = 2))
    v <- variables(b)
    g <- grep("^(sdgp|lscale|zgp)_", v, value = TRUE)
    cat("=====", nm, "\nBRMS", paste(g[!grepl("^zgp", g)], collapse = " "), "\n")
    z <- grep("^zgp", g, value = TRUE)
    cat("BRMS zgp first/last of each:", paste(head(z, 2), collapse = " "), "...",
        paste(tail(z, 2), collapse = " "), "| n", length(z), "| with __:",
        paste(head(grep("__", z, value = TRUE), 3), collapse = " "), "\n")
    f <- suppressWarnings(suppressMessages(frm(fo, data = d, family = gaussian())))
    fv <- tryCatch(variables(f), error = function(e) paste("ERROR", conditionMessage(e)))
    fg <- grep("^(sdgp|lscale|zgp)_", fv, value = TRUE)
    cat("FRM ", paste(fg[!grepl("^zgp", fg)], collapse = " "), "\n")
    fz <- grep("^zgp", fg, value = TRUE)
    cat("FRM zgp n", length(fz), "| with __:", paste(head(grep("__", fz, value = TRUE), 3),
                                                   collapse = " "), "\n")
    cat("FRM zgp set equal to brms:", setequal(fz, z), "\n")
  }
}
cat("DONE\n")

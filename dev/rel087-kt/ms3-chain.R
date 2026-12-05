# Merge step 3 follow-up to ms3-probe.R: frm_sample() failed on the
# truncated com_poisson case at shape 0.3 (rstan "no more scalars to
# read", seeds 7 to 10). Is it the clamped data (many rows at ub = 8) or
# the truncated shape-0.3 model? Prints the fit and the sampler error for
# the clamped data and for data filtered to the window instead.
# Usage: Rscript dev/rel087-kt/ms3-chain.R > dev/rel087-kt/out/ms3-chain.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.sample)
})
cat("ms3-chain | frmtmb", as.character(packageVersion("frmtmb")),
    "| frmtmb.sample", as.character(packageVersion("frmtmb.sample")),
    "| brms", as.character(packageVersion("brms")), "\n")
rcp <- getFromNamespace("rcom_poisson", "brms")
n <- 40L
set.seed(20261204)
invisible(rcp(n, 3, 2))
yc03 <- rcp(n, 3, 0.3)
set.seed(3)
yy <- rcp(2000, 3, 0.3)
sets <- list(clamped = pmin(pmax(yc03, 1), 8),
             filtered = yy[yy >= 1 & yy <= 8][seq_len(n)])
for (nm in names(sets)) {
  y <- sets[[nm]]
  cat("\n==", nm, ": table(y) ==\n")
  print(table(y))
  fit <- suppressWarnings(frm(bf(y | trunc(lb = 1, ub = 8) ~ 1),
                              family = brmsfamily("com_poisson"),
                              data = data.frame(y = y)))
  cat("convergence:", fit$opt$convergence %||% NA, " logLik:",
      as.numeric(logLik(fit)), "\n")
  print(eval_dpars(fit)[[1L]][c("mu", "shape")] |> lapply(unique))
  for (sd in c(7, 8)) {
    t0 <- proc.time()[["elapsed"]]
    r <- tryCatch(frm_sample(fit, chains = 1, iter = 46, warmup = 40,
                             refresh = 0, seed = sd),
                  error = function(e) e)
    cat(sprintf("seed %d: %s (%.1f s)\n", sd,
                if (inherits(r, "error")) paste("ERROR", substr(
                  conditionMessage(r), 1, 120)) else
                  paste("ok,", nrow(r$draws), "draws"),
                proc.time()[["elapsed"]] - t0))
  }
}

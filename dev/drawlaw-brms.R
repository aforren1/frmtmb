# Lane drawlaw, backlog 5478: brms 2.23.0 posteriors (default priors) on
# the random-slope fires, the reference for the new-level interval.
# Per id: brm() on the fit's data (4 chains, 6000 iterations after 1000
# warmup, seed 11; one compile per model, then update(newdata = )), the
# new level's predictive (posterior_predict(allow_new_levels = TRUE,
# sample_new_levels = "gaussian"), 20000 draws), its 90% and 98% widths
# and coverage under the known-parameter law, and the in-sample MAE of
# posterior_epred()'s mean against the true conditional mean.
# Draws saved to dev/drawlaw-out/brms-<id>.rds.
# Usage: Rscript dev/drawlaw-brms.R <id> [...]
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
# brms is not attached: its bf() would mask frmtmb's in the generators
cat("lib:", dirname(find.package("frmtmb")), "brms",
    format(packageVersion("brms")), "\n")
source("dev/drawlaw-cases.R")
dir.create("dev/drawlaw-out", showWarnings = FALSE)
compiled <- list()
for (id in args) {
  cs <- dl_case(id)
  kind <- strsplit(id, ":")[[1]][1]
  fo <- switch(kind,
    S0.1 = , S0.2 = brms::bf(y ~ x + (1 + x | g)),
    slpw = , slp10 = brms::bf(Reaction ~ Days + (Days | Subject)),
    prsp = brms::bf(y ~ x + (1 + x | g)))
  fam <- if (kind == "prsp") brms::brmsfamily("poisson") else
    brms::brmsfamily("gaussian")
  key <- paste(kind == "prsp", deparse(fo$formula))
  t0 <- proc.time()[[3]]
  b <- suppressMessages(suppressWarnings(if (is.null(compiled[[key]])) {
    brms::brm(fo, family = fam, data = cs$d, chains = 4, iter = 6000,
        warmup = 1000, seed = 11, refresh = 0, cores = 1)
  } else {
    update(compiled[[key]], newdata = cs$d, chains = 4, iter = 6000,
           warmup = 1000, seed = 11, refresh = 0, cores = 1,
           recompile = FALSE)
  }))
  if (is.null(compiled[[key]])) compiled[[key]] <- b
  rh <- max(brms::rhat(b), na.rm = TRUE)
  ndiv <- sum(subset(brms::nuts_params(b), Parameter == "divergent__")$Value)
  ep <- brms::posterior_epred(b)
  line <- sprintf("== %s brms %.0f s draws %d max rhat %.4f divergent %d | mae %.4f",
                  id, proc.time()[[3]] - t0, nrow(ep), rh, ndiv,
                  mean(abs(colMeans(ep) - cs$mu)))
  pn <- NULL
  if (!is.null(cs$oracle)) {
    set.seed(1)
    pn <- brms::posterior_predict(b, newdata = cs$nd, allow_new_levels = TRUE,
                                  sample_new_levels = "gaussian")[, 1]
    line <- paste(line, "| new", dl_cover(pn, cs$oracle))
  }
  cat(line, "\n")
  sm <- brms::posterior_summary(b)
  print(round(sm[grep("^(b_|sd_|cor_|sigma)", rownames(sm)), ], 4))
  saveRDS(list(pn = pn, epred_mean = colMeans(ep), mu = cs$mu,
               oracle = cs$oracle), sprintf("dev/drawlaw-out/brms-%s.rds",
                                            gsub(":", "_", id)))
}
cat("DONE\n")

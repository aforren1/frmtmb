# Reviewer: R-side readers on fitted models, base vs lane: logLik,
# estimates, fitted() category probabilities, OSA residuals (no cs()),
# predict() draws summary, for ordinal fits off the logit and a cauchit
# bernoulli. Saves an RDS per arm; ordinal-rv-epred2.R compares.
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-epred.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
set.seed(20261205)
n <- 400
d <- data.frame(x = rnorm(n), z = rnorm(n),
                g = factor(sample(c("a", "b"), n, TRUE)))
u <- rlogis(n) + 0.8 * d$x
d$y <- 1L + (u > -1) + (u > 0.3) + (u > 1.5)
d$yh <- ifelse(runif(n) < plogis(-1 + 0.5 * d$z), 0L, d$y)
d$yb <- rbinom(n, 1, pcauchy(0.3 + 0.7 * d$x))
cases <- list(
  acat_cloglog = list(bf(y ~ x), quote(acat("cloglog"))),
  acat_probit_gr = list(bf(y | thres(gr = g) ~ x), quote(acat("probit"))),
  cum_cauchit = list(bf(y ~ x, disc ~ 0 + z), quote(cumulative("cauchit"))),
  sratio_cloglog = list(bf(y ~ x), quote(sratio("cloglog"))),
  cratio_probit_gr = list(bf(y | thres(gr = g) ~ x), quote(cratio("probit"))),
  hcum_probit = list(bf(yh ~ x, hu ~ z), quote(hurdle_cumulative("probit"))),
  cum_logit = list(bf(y ~ x), quote(cumulative())),
  bern_cauchit = list(bf(yb ~ x), quote(bernoulli("cauchit")))
)
res <- list()
for (nm in names(cases)) {
  cc <- cases[[nm]]
  r <- tryCatch({
    fit <- suppressWarnings(frm(cc[[1]], data = d, family = eval(cc[[2]])))
    f <- fitted(fit)
    osa <- if (!grepl("hcum", nm)) {
      tryCatch(residuals(fit, type = "osa")[, "Estimate"],
               error = function(e) conditionMessage(e))
    }
    list(ll = as.numeric(logLik(fit)), par = fit$opt$par,
         fitted = if (length(dim(f)) == 3) f[, "Estimate", ] else f[, "Estimate"],
         osa = osa)
  }, error = function(e) list(err = conditionMessage(e)))
  res[[nm]] <- r
  cat(nm, if (is.null(r$err)) format(r$ll, digits = 14) else r$err, "\n")
}
saveRDS(res, paste0("dev/reviews/ordinal-rv-out/epred-", arm, ".rds"))
cat("DONE epred", arm, "\n")

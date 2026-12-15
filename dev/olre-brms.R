# brms 2.24.0 on the lane's cases (the acceptance fixtures, k = 0): what
# the posterior says about the split of the two sds. brms's default
# priors; 4 chains of 1000 warmup and 1000 draws, seed 1.
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressPackageStartupMessages(library(brms))
options(mc.cores = 1)
fit_b <- function(fo, d, ...) {
  brm(fo, data = d, chains = 4, iter = 2000, seed = 1, refresh = 0,
      silent = 2, ...)
}
summ <- function(label, b, pars) {
  dr <- as_draws_df(b)
  np <- nuts_params(b)
  cat("\n####", label, "\n")
  cat("divergent:", sum(np$Value[np$Parameter == "divergent__"]),
      "| max Rhat:", sprintf("%.3f", max(rhat(b), na.rm = TRUE)), "\n")
  for (p in pars) {
    v <- dr[[p]]
    cat(sprintf("  %-22s median %.3f  90%% [%.3f, %.3f]  sd %.3f\n", p,
                median(v), quantile(v, 0.05), quantile(v, 0.95), sd(v)))
  }
  if (length(pars) >= 2L) {
    cm <- cor(as.data.frame(dr)[pars])
    cat("  correlation of the draws:\n")
    print(round(cm, 2))
  }
}
src <- new.env()
sys.source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-fixtures.R", envir = src)

d <- src$fx_mo()
b <- fit_b(bf(y ~ x + (1 | obs), sigma ~ mo(z)), d)
summ("mo: y ~ x + (1 | obs), sigma ~ mo(z)", b,
     c("sd_obs__Intercept", "b_sigma_Intercept", "bsp_sigma_moz"))
d <- src$fx_resig()
b <- fit_b(bf(y ~ x + (1 | obs), sigma ~ 1 + (1 | h)), d)
summ("resig: y ~ x + (1 | obs), sigma ~ 1 + (1 | h)", b,
     c("sd_obs__Intercept", "b_sigma_Intercept", "sd_h__sigma_Intercept"))
d <- src$fx_nl()
b <- fit_b(bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE), d,
           prior = prior(normal(0, 10), nlpar = "a"))
summ("nl: y ~ a + b, a ~ 1, b ~ 0 + (1 | g1)", b,
     c("sd_g1__b_Intercept", "b_a_Intercept", "r_g1__b[a,Intercept]"))
b <- fit_b(bf(y_slope ~ a + b * x, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE), d,
           prior = prior(normal(0, 10), nlpar = "a"))
summ("nl absent: y_slope ~ a + b * x, a ~ 1, b ~ 0 + (1 | g1)", b,
     c("sd_g1__b_Intercept", "b_a_Intercept", "r_g1__b[a,Intercept]"))

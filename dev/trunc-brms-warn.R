# Lane trunc, item 3: what brms 2.24.0's log_lik() says on an infinite
# cell, run on a case. A Fixed_param brms fit of
#   y | trunc(lb = 3000, ub = 3010) ~ 1, asym_laplace,
# at mu = 0, sigma = 1, quantile = 0.3, where brms's R-side window mass
# is not finite (dev/trunc-tails.R, asym_laplace up 2), then log_lik()
# and loo() of it, and the same window in frmtmb.
#   TRUNC_ARM=<lane|base> Rscript dev/trunc-brms-warn.R
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
trunc_helpers(c("helper-brms.R"))
set.seed(1)
d <- data.frame(y = 3000 + 10 * runif(20))
bform <- brms::bf(y | trunc(lb = 3000, ub = 3010) ~ 1)
fam <- brms::asym_laplace()
prior <- brms_flat_prior(bform, data = d, family = fam)
code <- brms::make_stancode(bform, data = d, family = fam, prior = prior)
sdat <- brms_standata(bform, data = d, family = fam, prior = prior)
scaffold <- suppressMessages(brms::brm(bform, data = d, family = fam,
                                       prior = prior, empty = TRUE))
cat("Stan parameters:", brms_stan_par_names(code), "\n")
# the translator's shapes, from a frmtmb fit of the same model, then the
# point moved to mu = 0
fit <- suppressWarnings(frm(y | trunc(lb = 3000, ub = 3010) ~ 1,
                            family = asym_laplace(), data = d))
pars <- stan_pars_from_fit(fit, sdat, code, NULL)
sf <- suppressMessages(rstan::sampling(
  brms_stan_model(code), data = sdat, chains = 1, iter = 4, warmup = 0,
  algorithm = "Fixed_param", init = list(pars), refresh = 0, seed = 1))
# Stan would not start at the point itself, so the draws are moved there
# after sampling; brms reads them from here
s <- sf@sim$samples[[1]]
cat("sampled:", names(s), "\n")
for (nm in grep("Intercept", names(s), value = TRUE)) s[[nm]][] <- 0
s[["sigma"]][] <- 1
s[["quantile"]][] <- 0.3
sf@sim$samples[[1]] <- s
scaffold$fit <- sf
bb <- brms::rename_pars(scaffold)
show_cond <- function(expr) {
  withCallingHandlers(
    tryCatch(expr, error = function(e) {
      cat("  ERROR:", conditionMessage(e), "\n")
      NULL
    }),
    warning = function(w) {
      cat("  WARNING:", gsub("\n", " ", conditionMessage(w)), "\n")
      invokeRestart("muffleWarning")
    })
}
cat("== brms::log_lik()\n")
ll <- show_cond(brms::log_lik(bb))
if (!is.null(ll)) cat("  cells:", paste(unique(as.vector(ll)), collapse = " "), "\n")
cat("== brms::loo()\n")
lo <- show_cond(brms::loo(bb))
cat("== frmtmb: the same row at the same point\n")
f <- frmtmb:::as_frmtmb_family(asym_laplace())
v <- frmtmb:::row_lpdf(f, 3005, 3005,
                       list(mu = 0, sigma = 1, quantile = 0.3),
                       list(trunc_lb = 3000, trunc_ub = 3010), NULL)
cat("  row_lpdf:", format(v, digits = 12), "\n")
cat("DONE trunc-brms-warn\n")

# Lane ordinal, round of 2026-12-03: brms-15 under brms 2.23.0 and
# brms 2.24.0. cratio("cloglog") with disc ~ 0 + z on row 12e's data,
# seed 20260930: brms 2.23.0's gradient was NaN at frmtmb's optimum, so
# row 12e ran this shape on seed 20260931. Prints brms's log density
# less frmtmb's logLik, and brms's gradient there.
#
# Usage: Rscript dev/ordinal-r87-brms15.R brms224|brms223 [seed]
args <- commandArgs(TRUE)
arm <- args[1]
seed <- if (length(args) >= 2) as.integer(args[2]) else 20260930L
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            if (arm == "brms224") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE =
             "C:/Users/adf44/source/r/frmtmb-wt-ordinal/dev/stan-cache")
suppressPackageStartupMessages({
  library(frmtmb)
  library(testthat)
})
cat("lib: frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"),
    "| brms", format(packageVersion("brms")), find.package("brms"), "\n")
# the helpers read frmtmb internals, as they do inside testthat
henv <- new.env(parent = asNamespace("frmtmb"))
sys.source("tests/testthat/helper-brms.R", envir = henv)
for (nm in ls(henv)) assign(nm, get(nm, henv))
# row 12e's data (test-brms-likelihood.R, ord_disc_data())
set.seed(seed)
n <- 300
d <- data.frame(x = rnorm(n), z = rnorm(n),
                g = factor(sample(c("a", "b"), n, TRUE)))
u <- stats::rlogis(n) / exp(0.4 * d$z) + 0.8 * d$x
d$y <- 1L + (u > -1.2) + (u > -0.2) + (u > 0.8) + (u > 1.8)
fit <- frm(bf(y ~ x, disc ~ 0 + z), family = cratio("cloglog"), data = d,
           control = frmtmb_control(grad_tol = 1e-6, restarts = 3))
bform <- brms::bf(y ~ x, disc ~ 0 + z)
fam <- brms::cratio("cloglog")
prior <- brms_flat_prior(bform, data = d, family = fam)
code <- brms::make_stancode(bform, data = d, family = fam, prior = prior)
sdat <- brms_standata(bform, data = d, family = fam, prior = prior)
rtab <- brms_ranef_table(bform, d, fam, prior)
sf <- suppressMessages(rstan::sampling(brms_stan_model(code), data = sdat,
                                       chains = 0))
pars <- stan_pars_from_fit(fit, sdat, code, rtab)
up <- rstan::unconstrain_pars(sf, pars)
lp <- rstan::log_prob(sf, up, adjust_transform = FALSE, gradient = FALSE)
g <- brms_lp_grad(sf, up, fit, pars)
cat(sprintf(paste("BRMS15 seed=%d logLik=%.10f lp-logLik=%.3g",
                  "nan_grad=%d of %d max|finite grad|=%.3g\n"),
            seed, as.numeric(logLik(fit)), lp - as.numeric(logLik(fit)),
            sum(!is.finite(g)), length(g), max(abs(g[is.finite(g)]))))

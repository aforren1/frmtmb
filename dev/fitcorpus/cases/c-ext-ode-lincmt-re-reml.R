# One-compartment oral PK in closed form, random effects on both rates,
# REML (the vignette lists REML = TRUE among what works).
case <- list(
  id = "c-ext-ode-lincmt-re-reml",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.ode/man/frm_lincmt.Rd example, the formula fit:",
    "set.seed(2026), 6 subjects x 8 times, conc ~ frm_lincmt(ka, ke, V,",
    "ncmt = 1, depot), lka ~ 1 + (1 | id), lke ~ 1 + (1 | id), lV ~ 1"),
  mechanism = "none",
  family_group = "ode",
  extension = "frmtmb.ode",
  re = "intercept x2 (nonlinear parameters)",
  method = "REML",
  packages = "frmtmb.ode",
  seed = 2026L,
  data = function(seed) {
    set.seed(seed)
    tt <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12)
    dd <- data.frame(id = factor(rep(1:6, each = length(tt))),
                     time = rep(tt, 6), dose = 100)
    ka <- exp(rnorm(6, 0, 0.3))[as.integer(dd$id)]
    ke <- exp(rnorm(6, log(0.2), 0.25))[as.integer(dd$id)]
    dd$conc <- 100 * ka / (10 * (ka - ke)) *
      (exp(-ke * dd$time) - exp(-ka * dd$time)) + rnorm(nrow(dd), 0, 0.3)
    dd
  },
  fit = function(d, ...) frm(
    bf(conc ~ frm_lincmt(parms = list(ka = exp(lka), ke = exp(lke),
                                      V = exp(lV)),
                         times = time, group = id, ncmt = 1,
                         depot = TRUE, init = list(depot = dose)),
       lka ~ 1 + (1 | id), lke ~ 1 + (1 | id), lV ~ 1, nl = TRUE) +
      gaussian(),
    data = d, start = list(beta = c(0, log(0.25), log(8))), REML = TRUE,
    ...),
  ulp = function(d, k) fc_ulp_response(d, k, "conc")
  # no independent route: route B is a second multi-start
)

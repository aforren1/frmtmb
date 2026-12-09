# One-compartment oral PK as an ODE (RTMBode), random effects on both
# rates.
case <- list(
  id = "c-ext-ode-ode-re",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.ode/man/frm_ode.Rd example: set.seed(2026), 6",
    "subjects x 8 times, conc ~ frm_ode(pk_dyn, init = list(dose, 0), ...),",
    "lka ~ 1 + (1 | id), lke ~ 1 + (1 | id), lV ~ 1"),
  mechanism = "none",
  family_group = "ode",
  extension = "frmtmb.ode",
  re = "intercept x2 (nonlinear parameters)",
  method = "ML",
  packages = "frmtmb.ode",
  seed = 2026L,
  data = function(seed) {
    set.seed(seed)
    tt <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12)
    n_id <- 6
    dd <- data.frame(id = factor(rep(seq_len(n_id), each = length(tt))),
                     time = rep(tt, n_id), dose = 100)
    ka <- exp(rnorm(n_id, 0, 0.3))[as.integer(dd$id)]
    ke <- exp(rnorm(n_id, log(0.2), 0.25))[as.integer(dd$id)]
    dd$conc <- 100 * ka / (10 * (ka - ke)) *
      (exp(-ke * dd$time) - exp(-ka * dd$time)) + rnorm(nrow(dd), 0, 0.3)
    dd
  },
  fit = function(d, ...) {
    pk_dyn <- function(t, y, p) {
      list(c(-p[1] * y[1], p[1] * y[1] / p[3] - p[2] * y[2]))
    }
    frm(bf(conc ~ frm_ode(pk_dyn,
                          init   = list(dose, 0),
                          times  = time,
                          parms  = list(exp(lka), exp(lke), exp(lV)),
                          group  = id,
                          states = c("depot", "central"),
                          output = "central"),
           lka ~ 1 + (1 | id), lke ~ 1 + (1 | id), lV ~ 1, nl = TRUE) +
          gaussian(),
        data = d, start = list(beta = c(0, log(0.25), log(8))), ...)
  },
  ulp = function(d, k) fc_ulp_response(d, k, "conc")
  # no independent route: route B is a second multi-start
)

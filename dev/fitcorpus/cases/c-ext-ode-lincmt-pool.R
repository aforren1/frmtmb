# One-compartment oral PK in closed form, pooled (no random effects).
case <- list(
  id = "c-ext-ode-lincmt-pool",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.ode/man/frm_lincmt.Rd example data (set.seed(2026),",
    "6 subjects x 8 times); varied: no random effects, lka ~ 1, lke ~ 1,",
    "lV ~ 1 (the pooled fit)"),
  mechanism = "none",
  family_group = "ode",
  extension = "frmtmb.ode",
  re = "none",
  method = "ML",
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
       lka ~ 1, lke ~ 1, lV ~ 1, nl = TRUE) + gaussian(),
    data = d, start = list(beta = c(0, log(0.25), log(8))), ...),
  ulp = function(d, k) fc_ulp_response(d, k, "conc"),
  ref = list(
    # The Bateman function in plain R, C(t) = D ka / (V (ka - ke))
    # (exp(-ke t) - exp(-ka t)), gaussian errors with one sigma: the
    # model frm_lincmt(ncmt = 1, depot = TRUE) writes for a single dose
    # at time 0, so the same likelihood, no constant. The curve has a
    # flip-flop mirror (ka and ke swapped, V times ke / ka) of the same
    # value, so the value is the same whichever this route reaches.
    indep = function(d) {
      nll <- function(p) {
        ka <- exp(p[1]); ke <- exp(p[2]); V <- exp(p[3])
        mu <- d$dose * ka / (V * (ka - ke)) *
          (exp(-ke * d$time) - exp(-ka * d$time))
        -sum(stats::dnorm(d$conc, mu, exp(p[4]), log = TRUE))
      }
      best <- NULL
      for (st in list(c(0, log(0.25), log(8), 0),
                      c(0.5, log(0.15), log(12), -1),
                      c(-0.5, log(0.3), log(6), 0.5))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-14,
                                                   eval.max = 5000,
                                                   iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))
      list(nll = best$objective,
           se = c("beta:lka_(Intercept)" = se[1],
                  "beta:lke_(Intercept)" = se[2],
                  "beta:lV_(Intercept)" = se[3],
                  "betad:sigma_(Intercept)" = se[4]),
           how = "hand-written Bateman likelihood, plain R, 3 starts")
    }
  )
)

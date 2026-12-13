# Royston-Parmar proportional hazards on flexsurv's bc data, df = 3.
case <- list(
  id = "c-ext-surv-rp-bc-df3",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.survival/vignettes/royston-parmar.Rmd, chunk 'fit':",
    "bf(recyrs | cens(censored) ~ group), royston_parmar(df = 3), flexsurv bc"),
  mechanism = "none",
  family_group = "survival",
  extension = "frmtmb.survival",
  re = "none",
  method = "ML",
  packages = "frmtmb.survival",
  seed = 1L,
  data = function(seed) {
    e <- new.env()
    utils::data("bc", package = "flexsurv", envir = e)
    d <- e$bc
    # cens() reads 1 as right censored; Surv()'s status is the reverse
    d$censored <- 1 - d$censrec
    d
  },
  fit = function(d, ...) frm(bf(recyrs | cens(censored) ~ group),
                             family = royston_parmar(df = 3), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "recyrs"),
  ref = list(
    # flexsurvspline(k = df - 1, scale = "hazard") evaluates the same
    # function on the same knots (the vignette's 'identity' chunk hands
    # flexsurv's coefficients to frmtmb's objective and the two agree to
    # about ten ulps), with the same constant, so nll = -loglik. Its
    # coefficients are the same parameters: gamma0 is mu's intercept,
    # the group effects are mu's, gamma1..3 are the other dpars.
    indep = function(d) {
      fs <- flexsurv::flexsurvspline(
        survival::Surv(recyrs, censrec) ~ group, data = d, k = 2,
        scale = "hazard", control = list(reltol = 1e-14, maxit = 5000))
      r <- fs$res
      se <- c("beta:(Intercept)" = r["gamma0", "se"],
              "beta:groupMedium" = r["groupMedium", "se"],
              "beta:groupPoor" = r["groupPoor", "se"],
              "betad:gamma1_(Intercept)" = r["gamma1", "se"],
              "betad:gamma2_(Intercept)" = r["gamma2", "se"],
              "betad:gamma3_(Intercept)" = r["gamma3", "se"])
      list(nll = -fs$loglik, se = se,
           how = paste("flexsurv", utils::packageVersion("flexsurv"),
                       "flexsurvspline k = 2 hazard"))
    }
  )
)

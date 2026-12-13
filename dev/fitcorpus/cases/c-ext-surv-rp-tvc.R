# Royston-Parmar with a time-varying group effect (a formula on gamma1),
# df = 2, flexsurv's bc data.
case <- list(
  id = "c-ext-surv-rp-tvc",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.survival/tests/testthat/test-royston-parmar.R,",
    "'a covariate on gamma1 is a time-varying effect':",
    "bf(recyrs | cens(censored) ~ group, gamma1 ~ group), df = 2 (flexsurv",
    "k = 1); the vignette's 'tvc' chunk at df = 2"),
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
    d$censored <- 1 - d$censrec
    d
  },
  fit = function(d, ...) frm(bf(recyrs | cens(censored) ~ group,
                                gamma1 ~ group),
                             family = royston_parmar(df = 2), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "recyrs"),
  ref = list(
    # flexsurvspline(anc = list(gamma1 = ~ group)) is the same model on
    # the same knots, same constant (the test asserts equal maxima)
    indep = function(d) {
      fs <- flexsurv::flexsurvspline(
        survival::Surv(recyrs, censrec) ~ group, data = d, k = 1,
        scale = "hazard", anc = list(gamma1 = ~ group),
        control = list(reltol = 1e-14, maxit = 5000))
      r <- fs$res
      se <- c("beta:(Intercept)" = r["gamma0", "se"],
              "beta:groupMedium" = r["groupMedium", "se"],
              "beta:groupPoor" = r["groupPoor", "se"],
              "betad:gamma1_(Intercept)" = r["gamma1", "se"],
              "betad:gamma1_groupMedium" = r["gamma1(groupMedium)", "se"],
              "betad:gamma1_groupPoor" = r["gamma1(groupPoor)", "se"],
              "betad:gamma2_(Intercept)" = r["gamma2", "se"])
      list(nll = -fs$loglik, se = se,
           how = paste("flexsurv", utils::packageVersion("flexsurv"),
                       "flexsurvspline k = 1 hazard, anc gamma1"))
    }
  )
)

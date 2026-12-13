# Theophylline as an ODE with the doses as events, random effects on
# both rates.
case <- list(
  id = "c-ext-ode-theoph",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.ode/vignettes/ode.Rmd, the Theoph fit:",
    "datasets::Theoph through frm_ode_records(), frm_ode(pk_dyn, events =",
    "doses, atol = rtol = 1e-10), lka ~ 1 + (1 | Subject),",
    "lke ~ 1 + (1 | Subject), lV ~ 1, start (0.5, log 0.08, log 0.5)"),
  mechanism = "none",
  family_group = "ode",
  extension = "frmtmb.ode",
  re = "intercept x2 (nonlinear parameters)",
  method = "ML",
  packages = "frmtmb.ode",
  seed = 1L,
  data = function(seed) {
    d <- datasets::Theoph
    d$Subject <- factor(as.character(d$Subject))
    dose_rec <- d[!duplicated(d$Subject), c("Subject", "Time", "Dose")]
    dose_rec$Time <- 0
    rec <- rbind(
      data.frame(Subject = d$Subject, Time = d$Time, evid = 0, amt = 0,
                 cmt = 2, conc = d$conc),
      data.frame(Subject = dose_rec$Subject, Time = 0, evid = 1,
                 amt = dose_rec$Dose, cmt = 1, conc = NA))
    rec <- rec[order(rec$Subject, rec$Time, rec$evid), ]
    theo <- frm_ode_records(rec, id = "Subject", time = "Time")
    out <- theo$data
    # the events table rides with the data so fit() needs nothing else
    attr(out, "events") <- theo$events
    out
  },
  fit = function(d, ...) {
    pk_dyn <- function(t, y, p) {
      list(c(-p[1] * y[1], p[1] * y[1] / p[3] - p[2] * y[2]))
    }
    doses <- attr(d, "events")
    frm(bf(conc ~ frm_ode(pk_dyn,
                          init   = list(0, 0),
                          times  = Time,
                          parms  = list(exp(lka), exp(lke), exp(lV)),
                          group  = Subject,
                          states = c("depot", "central"),
                          output = "central",
                          events = doses,
                          atol   = 1e-10,
                          rtol   = 1e-10),
           lka ~ 1 + (1 | Subject), lke ~ 1 + (1 | Subject), lV ~ 1,
           nl = TRUE) + gaussian(),
        data = d, start = list(beta = c(0.5, log(0.08), log(0.5))), ...)
  },
  ulp = function(d, k) fc_ulp_response(d, k, "conc")
  # no independent route: route B is a second multi-start
)

# Wiener diffusion, intercepts only, bias fixed at 0.5.
case <- list(
  id = "c-ext-eam-wiener",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.eam/man/wiener.Rd example: set.seed(1),",
    "ddm_simulate(300, mu 0.8, bs 1.4, ndt 0.3, bias 0.5),",
    "bf(rt | dec(upper) ~ 1, bias = 0.5), wiener()"),
  mechanism = "none",
  family_group = "eam",
  extension = "frmtmb.eam",
  re = "none",
  method = "ML",
  packages = "frmtmb.eam",
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    ddm_simulate(300, mu = 0.8, bs = 1.4, ndt = 0.3, bias = 0.5)
  },
  fit = function(d, ...) frm(bf(rt | dec(upper) ~ 1, bias = 0.5),
                             family = wiener(), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "rt"),
  ref = list(
    # RWiener's first-passage density (Navarro and Fuss series, unit
    # diffusion coefficient), maximized over (drift, boundary
    # separation, ndt) with the bias at 0.5: the same density as
    # wiener() with sd 1, so the same maximum, no constant. ndt is kept
    # below the shortest rt by a logistic map.
    indep = function(d) {
      resp <- ifelse(d$upper == 1, "upper", "lower")
      tmin <- min(d$rt)
      nll <- function(p) {
        a <- exp(p[2]); t0 <- tmin * stats::plogis(p[3])
        -sum(vapply(seq_len(nrow(d)), function(i)
          RWiener::dwiener(d$rt[i], alpha = a, tau = t0, beta = 0.5,
                           delta = p[1], resp = resp[i], give_log = TRUE),
          0))
      }
      best <- NULL
      for (st in list(c(0.5, log(1.2), 0), c(1, log(1.6), 1),
                      c(0, log(1), -1))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-13,
                                                   eval.max = 3000,
                                                   iter.max = 3000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      list(nll = best$objective,
           se = c("beta:(Intercept)" = sqrt(solve(H)[1, 1])),
           how = paste("RWiener", utils::packageVersion("RWiener"),
                       "dwiener, plain R likelihood, 3 starts"))
    }
  )
)

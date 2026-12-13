# Linear ballistic accumulator race, three accumulators.
case <- list(
  id = "c-ext-eam-lba3",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.eam/man/lba.Rd example: set.seed(1),",
    "lba_simulate(400, v = c(2.4, 1.6, 1.0), A 0.5, k 0.4, ndt 0.2),",
    "bf(rt | vint(choice) ~ 1), lba(3)"),
  mechanism = "none",
  family_group = "eam",
  extension = "frmtmb.eam",
  re = "none",
  method = "ML",
  packages = "frmtmb.eam",
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    lba_simulate(400, v = c(2.4, 1.6, 1.0), A = 0.5, k = 0.4, ndt = 0.2)
  },
  fit = function(d, ...) frm(bf(rt | vint(choice) ~ 1), family = lba(3),
                             data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "rt"),
  ref = list(
    # rtdists::dLBA with sd_v = 1 and posdrift = TRUE is ?lba's density
    # (normal drifts truncated at 0, start point uniform on (0, A),
    # threshold b = A + k, the responder's defective density times the
    # others' survivor functions). Maximized over (three drift means,
    # log A, log k, ndt below the shortest rt): the same density, no
    # constant.
    indep = function(d) {
      tmin <- min(d$rt)
      nll <- function(p) {
        A <- exp(p[4]); b <- A + exp(p[5]); t0 <- tmin * stats::plogis(p[6])
        v <- -sum(log(rtdists::dLBA(d$rt, d$choice, A = A, b = b, t0 = t0,
                                    mean_v = p[1:3], sd_v = 1,
                                    posdrift = TRUE)))
        if (is.finite(v)) v else 1e10
      }
      best <- NULL
      for (st in list(c(2, 1.5, 1, log(0.5), log(0.4), 0),
                      c(3, 2, 1, log(0.3), log(0.6), 1),
                      c(1.5, 1.2, 0.8, log(0.8), log(0.2), -1))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-13,
                                                   eval.max = 5000,
                                                   iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      # the drift means are on the identity scale on both sides
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))[1:3]
      list(nll = best$objective,
           se = c("beta:v1_(Intercept)" = se[1], "beta:v2_(Intercept)" = se[2],
                  "beta:v3_(Intercept)" = se[3]),
           how = paste("rtdists", utils::packageVersion("rtdists"),
                       "dLBA posdrift, plain R likelihood, 3 starts"))
    }
  )
)

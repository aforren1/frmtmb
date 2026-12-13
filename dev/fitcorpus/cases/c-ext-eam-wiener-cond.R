# Wiener diffusion with a condition effect on drift and on boundary
# separation, bias fixed at 0.5.
case <- list(
  id = "c-ext-eam-wiener-cond",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.eam/man/wiener.Rd example, varied: two conditions",
    "of 200 trials, drift 0.4 and 1.2, bs 1.2 and 1.6, ndt 0.3, seed 3;",
    "bf(rt | dec(upper) ~ cond, bs ~ cond, bias = 0.5)"),
  mechanism = "none",
  family_group = "eam",
  extension = "frmtmb.eam",
  re = "none",
  method = "ML",
  packages = "frmtmb.eam",
  seed = 3L,
  data = function(seed) {
    set.seed(seed)
    cond <- factor(rep(c("a", "b"), each = 200))
    b <- cond == "b"
    d <- ddm_simulate(400, mu = ifelse(b, 1.2, 0.4), bs = ifelse(b, 1.6, 1.2),
                      ndt = 0.3, bias = 0.5)
    d$cond <- cond
    d
  },
  fit = function(d, ...) frm(bf(rt | dec(upper) ~ cond, bs ~ cond,
                                bias = 0.5),
                             family = wiener(), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "rt"),
  ref = list(
    # RWiener's density as in c-ext-eam-wiener, with drift and log
    # boundary separation linear in cond (wiener()'s bs link is log):
    # the same density, no constant. SEs of the drift coefficients.
    indep = function(d) {
      resp <- ifelse(d$upper == 1, "upper", "lower")
      x <- as.numeric(d$cond == "b")
      tmin <- min(d$rt)
      nll <- function(p) {
        v <- p[1] + p[2] * x; a <- exp(p[3] + p[4] * x)
        t0 <- tmin * stats::plogis(p[5])
        -sum(vapply(seq_len(nrow(d)), function(i)
          RWiener::dwiener(d$rt[i], alpha = a[i], tau = t0, beta = 0.5,
                           delta = v[i], resp = resp[i], give_log = TRUE),
          0))
      }
      best <- NULL
      for (st in list(c(0.5, 0, log(1.3), 0, 0), c(0.3, 0.8, 0.2, 0.3, 1),
                      c(1, -0.5, 0.4, -0.2, -1))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-13,
                                                   eval.max = 3000,
                                                   iter.max = 3000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))
      list(nll = best$objective,
           se = c("beta:(Intercept)" = se[1], "beta:condb" = se[2]),
           how = paste("RWiener", utils::packageVersion("RWiener"),
                       "dwiener, plain R likelihood, 3 starts"))
    }
  )
)

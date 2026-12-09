# Reversal task: the learning rate differs before and after the reversal.
case <- list(
  id = "c-ext-learn-rev",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.learn/man/frmtmb.learn-package.Rd example:",
    "frm_task_design('reversal', 10 subjects x 40 trials, seed 5), alpha",
    "0.35, tau 3; bf(choice | reward(pay1, pay2) ~ after_reversal, tau ~ 1)"),
  mechanism = "none",
  family_group = "learn",
  extension = "frmtmb.learn",
  re = "none",
  method = "ML",
  packages = "frmtmb.learn",
  seed = 5L,
  data = function(seed) {
    d <- frm_task_design("reversal", n_subject = 10, n_trial = 40,
                         seed = seed)
    d$choice <- frm_task_simulate(
      bandit2arm_delta(subject = id, trial = trial), d,
      pars = list(alpha = 0.35, tau = 3), seed = seed)[[1]]$choice
    d
  },
  fit = function(d, ...) frm(bf(choice | reward(pay1, pay2) ~ after_reversal,
                                tau ~ 1),
                             family = bandit2arm_delta(subject = id,
                                                       trial = trial),
                             data = d, ...),
  ulp = fc_ulp_col("pay1"),
  ref = list(
    # The delta rule of c-ext-learn-delta with logit alpha linear in the
    # trial's after_reversal indicator (the rate that moves the value
    # after trial t is the one on row t). The same likelihood, no
    # constant.
    indep = function(d) {
      d <- d[order(d$id, d$trial), ]
      d$aft <- as.numeric(d$after_reversal != levels(factor(
        d$after_reversal))[1])
      nll <- function(p) {
        tau <- exp(p[3])
        tot <- 0
        for (s in unique(d$id)) {
          r <- d[d$id == s, ]
          al <- stats::plogis(p[1] + p[2] * r$aft)
          q <- c(0, 0)
          for (i in seq_len(nrow(r))) {
            p1 <- stats::plogis(tau * (q[1] - q[2]))
            ch <- r$choice[i]
            tot <- tot + log(if (ch == 1) p1 else 1 - p1)
            pay <- if (ch == 1) r$pay1[i] else r$pay2[i]
            q[ch] <- q[ch] + al[i] * (pay - q[ch])
          }
        }
        -tot
      }
      best <- NULL
      for (st in list(c(0, 0, 1), c(-1, 0.5, 0.5), c(1, -0.5, 1.5))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-14,
                                                   eval.max = 3000,
                                                   iter.max = 3000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))
      list(nll = best$objective,
           se = c("beta:alpha_(Intercept)" = se[1],
                  "beta:alpha_after_reversalafter" = se[2],
                  "betad:tau_(Intercept)" = se[3]),
           how = "hand-written delta rule and softmax, plain R, 3 starts")
    }
  )
)

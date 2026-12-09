# Two-armed bandit, delta-rule learning with a softmax choice rule.
case <- list(
  id = "c-ext-learn-delta",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.learn/man/bandit2arm_delta.Rd example:",
    "frm_task_design('bandit2arm', 8 subjects x 40 trials, seed 1), choices",
    "drawn at alpha 0.4, tau 3; bf(choice | reward(pay1, pay2) ~ 1, tau ~ 1)"),
  mechanism = "none",
  family_group = "learn",
  extension = "frmtmb.learn",
  re = "none",
  method = "ML",
  packages = "frmtmb.learn",
  seed = 1L,
  data = function(seed) {
    d <- frm_task_design("bandit2arm", n_subject = 8, n_trial = 40,
                         seed = seed)
    d$choice <- frm_task_simulate(
      bandit2arm_delta(subject = id, trial = trial), d,
      pars = list(alpha = 0.4, tau = 3), seed = seed)[[1]]$choice
    d
  },
  fit = function(d, ...) frm(bf(choice | reward(pay1, pay2) ~ 1, tau ~ 1),
                             family = bandit2arm_delta(subject = id,
                                                       trial = trial),
                             data = d, ...),
  # a category response: the payoff column carries the ulp (the
  # likelihood reads the chosen arm's payoff)
  ulp = fc_ulp_col("pay1"),
  ref = list(
    # The delta rule in plain R as ?bandit2arm_delta writes it: both
    # values start at 0, the chosen arm's moves by alpha (reward - Q),
    # P(arm 1) = plogis(tau (Q1 - Q2)); alpha on the logit scale, tau on
    # the log scale. The same likelihood, no constant.
    indep = function(d) {
      d <- d[order(d$id, d$trial), ]
      nll <- function(p) {
        al <- stats::plogis(p[1]); tau <- exp(p[2])
        tot <- 0
        for (s in unique(d$id)) {
          r <- d[d$id == s, ]
          q <- c(0, 0)
          for (i in seq_len(nrow(r))) {
            p1 <- stats::plogis(tau * (q[1] - q[2]))
            ch <- r$choice[i]
            tot <- tot + log(if (ch == 1) p1 else 1 - p1)
            pay <- if (ch == 1) r$pay1[i] else r$pay2[i]
            q[ch] <- q[ch] + al * (pay - q[ch])
          }
        }
        -tot
      }
      best <- NULL
      for (st in list(c(0, 1), c(-1, 0.5), c(1, 1.5))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-14,
                                                   eval.max = 3000,
                                                   iter.max = 3000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))
      list(nll = best$objective,
           se = c("beta:alpha_(Intercept)" = se[1],
                  "betad:tau_(Intercept)" = se[2]),
           how = "hand-written delta rule and softmax, plain R, 3 starts")
    }
  )
)

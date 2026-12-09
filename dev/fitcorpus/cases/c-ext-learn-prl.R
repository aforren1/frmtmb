# Probabilistic reversal with fictitious (counterfactual) updating and a
# choice bias.
case <- list(
  id = "c-ext-learn-prl",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.learn/man/prl_fictitious.Rd example:",
    "frm_task_design('reversal', 6 subjects x 40 trials, seed 4), payoffs",
    "recoded to -1/+1, alpha 0.3, bias 0, tau 3;",
    "bf(choice | reward(pay1, pay2) ~ 1, bias ~ 1, tau ~ 1)"),
  mechanism = "none",
  family_group = "learn",
  extension = "frmtmb.learn",
  re = "none",
  method = "ML",
  packages = "frmtmb.learn",
  seed = 4L,
  data = function(seed) {
    d <- frm_task_design("reversal", n_subject = 6, n_trial = 40,
                         seed = seed)
    d$pay1 <- 2 * d$pay1 - 1
    d$pay2 <- 2 * d$pay2 - 1
    d$choice <- frm_task_simulate(
      prl_fictitious(subject = id, trial = trial), d,
      pars = list(alpha = 0.3, bias = 0, tau = 3), seed = seed)[[1]]$choice
    d
  },
  fit = function(d, ...) frm(bf(choice | reward(pay1, pay2) ~ 1, bias ~ 1,
                                tau ~ 1),
                             family = prl_fictitious(subject = id,
                                                     trial = trial),
                             data = d, ...),
  # every payoff is -1 or +1 here, so a ulp of pay1 moves every row
  ulp = fc_ulp_col("pay1")
  # no independent route: route B is a second multi-start
)

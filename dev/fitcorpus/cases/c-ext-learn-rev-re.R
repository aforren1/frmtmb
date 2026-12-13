# Reversal task with a subject random intercept on the learning rate
# (Laplace).
case <- list(
  id = "c-ext-learn-rev-re",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.learn/vignettes/learning.Rmd, chunks 'design',",
    "'simulate', 'fit': reversal task, 20 subjects x 60 trials,",
    "logit alpha = qlogis(0.30) + 1.1 after + N(0, 0.5), tau 3;",
    "bf(choice | reward(pay1, pay2) ~ after_reversal + (1 | id), tau ~ 1).",
    "Varied: seed 7 for the vignette's 1, where sd(alpha | id) is at 0 (a",
    "boundary fit). Seeds 2, 3, 4, 7 are interior and seed 6 warns; at",
    "seed 4 route A takes a spurious dip of the Laplace objective"),
  mechanism = "none",
  family_group = "learn",
  extension = "frmtmb.learn",
  re = "intercept",
  method = "ML",
  packages = "frmtmb.learn",
  seed = 7L,
  data = function(seed) {
    set.seed(seed)
    d <- frm_task_design("reversal", n_subject = 20, n_trial = 60,
                         seed = seed)
    subj <- levels(d$id)
    u <- stats::rnorm(length(subj), 0, 0.5)
    after <- d$after_reversal == "after"
    eta <- stats::qlogis(0.30) + 1.1 * after + u[as.integer(d$id)]
    d$choice <- frm_task_simulate(
      bandit2arm_delta(subject = id, trial = trial), d,
      pars = list(alpha = stats::plogis(eta), tau = 3), seed = seed)[[1]]$choice
    d
  },
  fit = function(d, ...) frm(bf(choice | reward(pay1, pay2) ~
                                  after_reversal + (1 | id), tau ~ 1),
                             family = bandit2arm_delta(subject = id,
                                                       trial = trial),
                             data = d, ...),
  ulp = fc_ulp_col("pay1")
  # no independent route: route B is a second multi-start
)

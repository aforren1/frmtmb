# Reinforcement learning with a Wiener diffusion choice rule (RLDDM).
case <- list(
  id = "c-ext-learn-rlddm",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.learn/man/rlddm.Rd example:",
    "frm_task_design('bandit2arm', 6 subjects x 40 trials, seed 1), alpha",
    "0.4, drift 3, bs 1.6, ndt 0.2, bias 0.5; bf(rt | dec(choice) +",
    "reward(pay1, pay2) ~ 1, drift ~ 1, bs ~ 1, ndt ~ 1, bias ~ 1)"),
  mechanism = "none",
  family_group = "learn",
  extension = "frmtmb.learn",
  re = "none",
  method = "ML",
  packages = "frmtmb.learn",
  seed = 1L,
  data = function(seed) {
    d <- frm_task_design("bandit2arm", n_subject = 6, n_trial = 40,
                         seed = seed)
    s <- frm_task_simulate(rlddm(subject = id, trial = trial), d,
                           pars = list(alpha = 0.4, drift = 3, bs = 1.6,
                                       ndt = 0.2, bias = 0.5), seed = seed)
    s[[1]]
  },
  fit = function(d, ...) frm(bf(rt | dec(choice) + reward(pay1, pay2) ~ 1,
                                drift ~ 1, bs ~ 1, ndt ~ 1, bias ~ 1),
                             family = rlddm(subject = id, trial = trial),
                             data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "rt")
  # no independent route: route B is a second multi-start
)

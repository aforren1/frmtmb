# Wiener diffusion with a subject random intercept on drift (Laplace).
case <- list(
  id = "c-ext-eam-wiener-re",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.eam/man/wiener.Rd example, varied: 15 subjects of",
    "40 trials, subject drift 0.8 + N(0, 0.5), bs 1.4, ndt 0.3, seed 7;",
    "bf(rt | dec(upper) ~ 1 + (1 | subj), bias = 0.5)"),
  mechanism = "none",
  family_group = "eam",
  extension = "frmtmb.eam",
  re = "intercept",
  method = "ML",
  packages = "frmtmb.eam",
  seed = 7L,
  data = function(seed) {
    set.seed(seed)
    ns <- 15; nt <- 40
    subj <- factor(rep(seq_len(ns), each = nt))
    u <- rnorm(ns, 0, 0.5)
    d <- ddm_simulate(ns * nt, mu = 0.8 + u[as.integer(subj)], bs = 1.4,
                      ndt = 0.3, bias = 0.5)
    d$subj <- subj
    d
  },
  fit = function(d, ...) frm(bf(rt | dec(upper) ~ 1 + (1 | subj),
                                bias = 0.5),
                             family = wiener(), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "rt")
  # no independent route: no installed package fits a Wiener GLMM by
  # Laplace; route B is a second multi-start
)

# One-boundary go/no-go diffusion with a response deadline.
case <- list(
  id = "c-ext-eam-gng",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.eam/man/wiener_gng.Rd example: set.seed(1),",
    "wiener_gng_simulate(600, mu 1.0, bs 1.4, ndt 0.25, deadline 1.5),",
    "bf(rt | dec(responded) ~ 1, bias = 0.5), wiener_gng(deadline = 1.5)"),
  mechanism = "none",
  family_group = "eam",
  extension = "frmtmb.eam",
  re = "none",
  method = "ML",
  packages = "frmtmb.eam",
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    wiener_gng_simulate(600, mu = 1.0, bs = 1.4, ndt = 0.25, deadline = 1.5)
  },
  fit = function(d, ...) frm(bf(rt | dec(responded) ~ 1, bias = 0.5),
                             family = wiener_gng(deadline = 1.5), data = d,
                             ...),
  ulp = function(d, k) fc_ulp_response(d, k, "rt")
  # no independent route: the no-response probability needs the
  # first-passage CDF at the deadline, which RWiener gives only by its
  # own series; route B is a second multi-start
)

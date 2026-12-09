# Racing diffusion model, three accumulators.
case <- list(
  id = "c-ext-eam-rdm3",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.eam/man/rdm.Rd example: set.seed(1),",
    "rdm_simulate(400, v = c(3.0, 2.0, 1.2), A 0.5, k 0.5, ndt 0.2),",
    "bf(rt | vint(choice) ~ 1), rdm(3)"),
  mechanism = "none",
  family_group = "eam",
  extension = "frmtmb.eam",
  re = "none",
  method = "ML",
  packages = "frmtmb.eam",
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    rdm_simulate(400, v = c(3.0, 2.0, 1.2), A = 0.5, k = 0.5, ndt = 0.2)
  },
  fit = function(d, ...) frm(bf(rt | vint(choice) ~ 1), family = rdm(3),
                             data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "rt")
  # no independent route: no installed package writes the racing
  # diffusion with a uniform start point; route B is a second
  # multi-start
)

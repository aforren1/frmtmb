# Complex Wishart cross-spectrum likelihood, intercepts only.
case <- list(
  id = "c-ext-coup-cw-int",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.coupling/man/cross_wishart.Rd example: set.seed(4),",
    "4096 samples, 16 segments, rows below freq 0.1,",
    "bf(w11 | vreal(w22, w12r, w12i) + vint(n) ~ 1, pow2 ~ 1, coh ~ 1,",
    "phase ~ 1), cross_wishart()"),
  mechanism = "none",
  family_group = "coupling",
  extension = "frmtmb.coupling",
  re = "none",
  method = "ML",
  packages = "frmtmb.coupling",
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    src <- rnorm(4096)
    xs <- frm_cross_spectrum(src + rnorm(4096), 0.9 * src + rnorm(4096),
                             segments = 16)
    xs[xs$freq < 0.1, ]
  },
  fit = function(d, ...) frm(bf(w11 | vreal(w22, w12r, w12i) + vint(n) ~ 1,
                                pow2 ~ 1, coh ~ 1, phase ~ 1),
                             family = cross_wishart(), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "w11")
  # no independent route: route B is a second multi-start
)

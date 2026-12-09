# Complex Wishart over every channel pair of a four-channel recording:
# per-pair powers and phase, coherence drawn from a pair random effect.
case <- list(
  id = "c-ext-coup-cw-pairs",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.coupling/vignettes/coherence.Rmd, chunks 'pairs' and",
    "'pairs-fit': four channels of 4096 samples, sfreq 128, 16 segments,",
    "frm_cross_pairs(); w11 ~ 0 + pair, pow2 ~ 0 + pair,",
    "coh ~ 1 + (1 | pair), phase ~ 0 + pair. Seed 5, drawn fresh"),
  mechanism = "none",
  family_group = "coupling",
  extension = "frmtmb.coupling",
  re = "intercept (6 levels)",
  method = "ML",
  packages = "frmtmb.coupling",
  seed = 5L,
  data = function(seed) {
    set.seed(seed)
    n4 <- 4096
    s4 <- rnorm(n4)
    X <- cbind(Fz = s4 + rnorm(n4), Cz = 0.8 * s4 + rnorm(n4),
               Pz = 0.5 * s4 + rnorm(n4), Oz = 0.25 * s4 + rnorm(n4))
    frm_cross_pairs(X, sfreq = 128, segments = 16)
  },
  fit = function(d, ...) frm(bf(w11 | vreal(w22, w12r, w12i) + vint(n) ~
                                  0 + pair,
                                pow2 ~ 0 + pair, coh ~ 1 + (1 | pair),
                                phase ~ 0 + pair),
                             family = cross_wishart(), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "w11")
  # no independent route: route B is a second multi-start
)

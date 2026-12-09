# Complex Wishart coherence spectrum: penalized smooths in frequency on
# both powers and on coherence.
case <- list(
  id = "c-ext-coup-cw-smooth",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.coupling/vignettes/coherence.Rmd, chunks 'prep' and",
    "'spectrum': AR(0.9) source, 4096 samples, sfreq 128, 16 segments;",
    "w11 ~ s(freq, k = 10), pow2 ~ s(freq, k = 10), coh ~ s(freq, k = 10),",
    "phase ~ 1. Seed 3, drawn fresh"),
  mechanism = "none",
  family_group = "coupling",
  extension = "frmtmb.coupling",
  re = "smooth x3",
  method = "ML",
  packages = "frmtmb.coupling",
  seed = 3L,
  data = function(seed) {
    set.seed(seed)
    src <- as.numeric(stats::filter(rnorm(4096), 0.9, method = "recursive"))
    a <- src + rnorm(4096, 0, 0.5)
    b <- 0.9 * src + rnorm(4096, 0, 2)
    frm_cross_spectrum(a, b, sfreq = 128, segments = 16)
  },
  fit = function(d, ...) frm(bf(w11 | vreal(w22, w12r, w12i) + vint(n) ~
                                  s(freq, k = 10),
                                pow2 ~ s(freq, k = 10),
                                coh ~ s(freq, k = 10), phase ~ 1),
                             family = cross_wishart(), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "w11")
  # no independent route: route B is a second multi-start
)

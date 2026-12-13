# Complex Wishart with a coherence contrast between two frequency bands
# and smooth powers (the well specified model of the vignette's trap).
case <- list(
  id = "c-ext-coup-cw-band",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.coupling/vignettes/coherence.Rmd, chunk",
    "'trap-fixed': the 'prep' data with band = freq < 32; w11 ~ s(freq,",
    "k = 8), pow2 ~ s(freq, k = 8), coh ~ band, phase ~ 1. Seed 6, drawn",
    "fresh"),
  mechanism = "none",
  family_group = "coupling",
  extension = "frmtmb.coupling",
  re = "smooth x2",
  method = "ML",
  packages = "frmtmb.coupling",
  seed = 6L,
  data = function(seed) {
    set.seed(seed)
    src <- as.numeric(stats::filter(rnorm(4096), 0.9, method = "recursive"))
    a <- src + rnorm(4096, 0, 0.5)
    b <- 0.9 * src + rnorm(4096, 0, 2)
    sp <- frm_cross_spectrum(a, b, sfreq = 128, segments = 16)
    sp$band <- factor(ifelse(sp$freq < 32, "low", "high"), c("low", "high"))
    sp
  },
  fit = function(d, ...) frm(bf(w11 | vreal(w22, w12r, w12i) + vint(n) ~
                                  s(freq, k = 8),
                                pow2 ~ s(freq, k = 8), coh ~ band,
                                phase ~ 1),
                             family = cross_wishart(), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "w11")
  # no independent route: route B is a second multi-start
)

# Complex Wishart with a person random intercept on all four parameters
# (Laplace), 40 people, 8 segments each; REML.
case <- list(
  id = "c-ext-coup-cw-re-reml",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.coupling/vignettes/coherence.Rmd, chunks 'data' and",
    "'fit': 40 people, n 8, coherence 0.5, phase N(0.8, 0.8), log powers",
    "N(0, 0.3); (1 | id) on mu, pow2, coh and phase. Seed 20260907 as the",
    "vignette's, drawn fresh (the vignette's earlier chunks advance it)"),
  mechanism = "none",
  family_group = "coupling",
  extension = "frmtmb.coupling",
  re = "intercept x4 (uncorrelated terms)",
  method = "REML",
  packages = "frmtmb.coupling",
  seed = 20260907L,
  data = function(seed) {
    one_unit <- function(n, coh, phase, la = 0, lb = 0) {
      a <- exp(la); b <- exp(lb); cm <- b * sqrt(coh / (1 - coh))
      z1 <- complex(real = rnorm(n, 0, sqrt(0.5)),
                    imaginary = rnorm(n, 0, sqrt(0.5)))
      z2 <- complex(real = rnorm(n, 0, sqrt(0.5)),
                    imaginary = rnorm(n, 0, sqrt(0.5)))
      d1 <- a * z1
      d2 <- cm * complex(modulus = 1, argument = -phase) * z1 + b * z2
      cr <- sum(d1 * Conj(d2))
      c(w11 = sum(Mod(d1)^2), w22 = sum(Mod(d2)^2),
        w12r = Re(cr), w12i = Im(cr), n = n)
    }
    set.seed(seed)
    N <- 40; n <- 8
    xs <- as.data.frame(t(replicate(N, one_unit(n, 0.5, rnorm(1, 0.8, 0.8),
                                                la = rnorm(1, 0, 0.3),
                                                lb = rnorm(1, 0, 0.3)))))
    xs$id <- factor(seq_len(N))
    xs
  },
  fit = function(d, ...) frm(bf(w11 | vreal(w22, w12r, w12i) + vint(n) ~
                                  1 + (1 | id),
                                pow2 ~ 1 + (1 | id),
                                coh ~ 1 + (1 | id),
                                phase ~ 1 + (1 | id)),
                             family = cross_wishart(), data = d, REML = TRUE,
                             ...),
  ulp = function(d, k) fc_ulp_response(d, k, "w11")
  # no independent route: route B is a second multi-start
)

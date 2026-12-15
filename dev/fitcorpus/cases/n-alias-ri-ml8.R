# Two aliased group terms (g2 a relabeled g) beside eight covariates, ML:
# only sd_g^2 + sd_g2^2 is identified, so neither log sd has a standard
# error. Twelve outer parameters, so the standard-error check waits for
# the first use.
case <- list(
  id = "n-alias-ri-ml8",
  kind = "NOREPRO",
  repro_note = paste(
    "0.89.1 (rellib-r31) loses both log sds at the first standard-error",
    "use, draw 0: frmtmb_cert_se on data seeds 1 to 6 and 8,",
    "frmtmb_cert_undetermined on seed 7",
    "(dev/r2cases-probe2.log): the natural reading misses the alias, but",
    "the SE check names it, so no SE is wrong to the user"),
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.89.0 release (2026-12-11)',",
    "'From the flat fix of the consolidation': LOW, R2 'On fits with",
    "random effects, the natural reading misses exact variance aliases'",
    "(75 of 80 fits outside the flat band). Construction:",
    "dev/rel089-flatfix/r4/probes/probe14.R alias_data(), sd 0.7, the",
    "data seed 1 (the levels of 0.89.1 at seeds 1 to 8: dev/r2cases-probe2.log)."),
  mechanism = "aliased random-effect sds",
  family_group = "gaussian",
  extension = "core",
  re = "two aliased random intercepts",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 300L
    d <- data.frame(g = factor(rep(1:30, length.out = n)))
    for (j in 1:8) d[[paste0("x", j)]] <- stats::rnorm(n)
    d$g2 <- factor(paste0("h", as.integer(d$g)))
    d$y <- 1 + 0.5 * d$x1 + stats::rnorm(30L, 0, 0.7)[d$g] +
      stats::rnorm(n, 0, 0.5)
    d
  },
  fit = function(d, ...) frm(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 +
                               (1 | g) + (1 | g2), data = d, ...),
  ref = list(
    # only sd_g^2 + sd_g2^2 enters the likelihood (g2 is a relabeled g, so
    # the two effects of a group enter as their sum, whose variance is
    # that sum): each log sd is unidentified by construction
    alias = c("theta:theta_1", "theta:theta_2"),
    # glmmTMB ML on the same model: the same Laplace likelihood (exact
    # here, gaussian), no constant; the coefficients' SEs depend only on
    # the identified sum of the variances
    indep = function(d) fc_indep_glmmTMB(
      y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + (1 | g) + (1 | g2),
      gaussian(), d)
  )
)

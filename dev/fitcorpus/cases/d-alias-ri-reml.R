# Two aliased group terms (g2 a relabeled g): only sd_g^2 + sd_g2^2 is
# identified, so neither log sd has a standard error. Scored on the outer
# parameters' SEs (the item's prediction route is closed).
case <- list(
  id = "d-alias-ri-reml",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.85.0 release (2026-11-30)',",
    "'From lane cumse': LOW 'A prediction through one of two aliased group",
    "terms keeps a finite SE' (seeds 1 and 3: nothing lost). CLOSED for",
    "fitted() by lane silent3 (re_alias_null()); this case scores the",
    "outer parameters' SEs, which the closing line does not cover.",
    "Construction: dev/reviews/cumse-short-alias.R (c5198119), REML, seed 1."),
  mechanism = "aliased random-effect sds",
  family_group = "gaussian",
  extension = "core",
  re = "two aliased random intercepts",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 300L
    ng <- 30L
    d <- data.frame(x = stats::rnorm(n),
                    g = factor(rep(seq_len(ng), length.out = n)))
    d$g2 <- factor(paste0("h", d$g))
    d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] +
      stats::rnorm(n, 0, 0.5)
    d
  },
  fit = function(d, ...) frm(y ~ x + (1 | g) + (1 | g2), data = d,
                             REML = TRUE, ...),
  ref = list(
    # only sd_g^2 + sd_g2^2 enters the likelihood (g2 is a relabeled g):
    # each log sd is unidentified by construction
    alias = c("theta:theta_1", "theta:theta_2"),
    # glmmTMB REML on the same model: the same restricted likelihood (both
    # integrate the coefficients with a flat measure); the coefficients'
    # SEs depend only on the identified sum of the variances
    indep = function(d) fc_indep_glmmTMB(y ~ x + (1 | g) + (1 | g2),
                                         gaussian(), d, REML = TRUE)
  )
)

# An identified nonlinear body A exp(-k z) beside a degree-6 raw
# polynomial in x on [1, 2], A = 0.05: the flat-direction test reads it
# in the coefficients' coordinates (6.1e-14) and refuses the design's
# re-read for its asymmetry, so it calls the fit undetermined and sets
# SEs that exist to NaN. The corpus cannot show that: its reference
# loses the same SEs.
case <- list(
  id = "n-nl-body-asym",
  kind = "NOREPRO",
  repro_note = paste(
    "The item is real but the corpus cannot score it. The reference has",
    "b0 to b5 infinite (lost by the eigenvalue rule at unit diagonal, not",
    "by the flat test's raw-diagonal cut), so 0.89.1's NaN SEs score as",
    "lost-right. 20 draws on rellib-r31: CORRECT-WARNED 15",
    "(frmtmb_cert_undetermined at the maximum) and SE-WRONG-WARNED 5,",
    "where the package gives finite SEs (b0 on all 5) that the reference",
    "has infinite. A direct measurement finds the body identified: the",
    "polynomial's SEs within 1% of lm()'s with A and k held. That points",
    "at the corpus's reference SE rule"),
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.89.0 release (2026-12-11)',",
    "'From the flat fix of the consolidation': MEDIUM 'Where a nonlinear",
    "body's design reading is too asymmetric to trust, the flat test",
    "cannot tell ill-conditioning from a ridge' (R2). Construction:",
    "tests/testthat/test-se-reparam.R reparam_aexp_fit(2, 0.05), 'a nearly",
    "unidentified nonlinear body is refused by the guard', its start from",
    "lm()"),
  mechanism = "SE check machinery; ill-conditioned design",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 2L,
  data = function(seed) {
    set.seed(seed)
    n <- 2000
    d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
    for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
    d$y <- sin(3 * d$x) + 0.05 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
    d
  },
  fit = function(d, ...) {
    f <- bf(y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b4 * x4 + b5 * x5 +
              b6 * x6 + A * exp(-k * z),
            b0 + b1 + b2 + b3 + b4 + b5 + b6 + A + k ~ 1, nl = TRUE)
    l0 <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6, data = d)
    st <- list(beta = c(unname(stats::coef(l0)), 0.05, 0.5))
    frm(f, data = d, start = st, ...)
  }
)

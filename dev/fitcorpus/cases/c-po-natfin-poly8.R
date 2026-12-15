# gaussian y on a raw polynomial of degree 8 in x on [1, 2]: in the
# design's coordinates nlminb can stop at "false convergence (8)" at the
# maximum, and natural_finish() runs on in the natural coordinates.
case <- list(
  id = "c-po-natfin-poly8",
  kind = "CONTROL",
  source = paste(
    "path natural_finish (round R2, lane r2cases part 2): its design case,",
    "natural_finish()'s roxygen and tests/testthat/test-curve-illcond.R",
    "sp_poly_fit(1) (n 200): it stopped at 'false convergence (8)' and",
    "warned, where the natural run of 0.79.1 reported convergence"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(x = stats::runif(200, 1, 2))
    d$y <- sin(3 * d$x) + stats::rnorm(200, 0, 0.3)
    d
  },
  fit = function(d, ...) frm(y ~ x + I(x^2) + I(x^3) + I(x^4) + I(x^5) +
                               I(x^6) + I(x^7) + I(x^8), data = d, ...),
  ref = list(
    # least squares: lm()'s maximum likelihood (logLik.lm is the ML value)
    indep = function(d) {
      m <- stats::lm(y ~ stats::poly(x, 8), data = d)
      list(nll = -as.numeric(stats::logLik(m)),
           how = "lm() on the orthogonal polynomial, the same span")
    },
    # least squares has one maximum, which lm() computes exactly, so one
    # start of route A reaching it is enough (settle.R; as d-nl-loose-pole):
    # the first references left it unsettled on "best reached by one start"
    # with route B 1.9e-8 away
    exhaustive = TRUE,
    # Scored on value only. On a raw polynomial on [1, 2] the Hessian is
    # near singular (smallest eigenvalue ratio at unit diagonal below
    # 1e-15), and the two Hessian routes disagree on which high-order
    # terms are lost, so no route settles the SEs (reference.R: "SE A
    # vs B", "lost sets differ A vs B"). The value is settled.
    se_scored = FALSE
  )
)

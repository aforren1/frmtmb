# gaussian Gompertz curve Asym * exp(-b2 * exp(-b3 * xq)): the default fit
# can stop at a lower maximum where nl_basis_descent() keeps a basis of
# the body's Jacobian.
case <- list(
  id = "c-po-nlbasis-gomp",
  kind = "CONTROL",
  source = paste(
    "path nl_basis_descent, second trigger, a curve (round R2, lane",
    "r2cases part 2): tests/testthat/test-nl-start.R 'the sign probe runs",
    "without a basis whitened at the first stop' (seed 22004, n 300, row",
    "gomp 22): with that basis the sign probe's runs reached nothing,",
    "43.7 below the probe's point"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 22004L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    d <- data.frame(x = round(stats::rnorm(n), 3), z = round(stats::rnorm(n), 3),
                    w = round(stats::rnorm(n), 3),
                    xp = round(stats::runif(n, 0.1, 5), 3),
                    xq = round(stats::runif(n, 0, 5), 3),
                    xb = round(stats::runif(n, 0, 3000), 1),
                    g = factor(sample(1:15, n, TRUE)))
    # the draws of the original design, in its order
    d$ug <- stats::rnorm(15, 0, 0.4)[d$g]
    d$y <- 3 * exp(-2 * exp(-log(2) * d$xq)) + stats::rnorm(n, 0, 0.5)
    d
  },
  fit = function(d, ...) frm(bf(y ~ Asym * exp(-b2 * exp(-b3 * xq)),
                                Asym ~ 1, b2 ~ 1, b3 ~ 1, nl = TRUE),
                             data = d, ...)
)

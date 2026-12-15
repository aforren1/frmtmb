# gaussian nonlinear body Asym / (1 + exp((xmid - x) / scal)): a
# three-parameter logistic growth curve, data drawn from the model.
case <- list(
  id = "c-nl-logis-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 nonlinear control (dev/r2cases-findings.md): SSlogis's",
    "form, Asym 10, xmid 5, scal 1.2, x in [0, 10], sigma 0.5, n 120"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9102L,
  data = function(seed) {
    set.seed(seed)
    n <- 120
    x <- round(stats::runif(n, 0, 10), 4)
    data.frame(x = x, y = 10 / (1 + exp((5 - x) / 1.2)) +
                 stats::rnorm(n, 0, 0.5))
  },
  # a start of the user's, as nls() and nlme() ask for this body: at the
  # default start scal = 0 divides by 0 (frm() says so and stops)
  fit = function(d, ...) frm(bf(y ~ Asym / (1 + exp((xmid - x) / scal)),
                                Asym + xmid + scal ~ 1, nl = TRUE),
                             start = list(beta = c(8, 4, 2)),
                             data = d, ...)
)

# gaussian logistic growth with a random asymptote per group (the Orange
# trees' model of nlme), data drawn from the model.
case <- list(
  id = "c-nl-logis-ri",
  kind = "CONTROL",
  source = paste(
    "round R2 nonlinear control (dev/r2cases-findings.md): nlme's Orange",
    "model Asym / (1 + exp((xmid - x) / scal)) with Asym ~ 1 + (1 | g),",
    "15 groups of 8 ages, Asym 10 (sd 1.5), xmid 5, scal 1.2, sigma 0.4"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept (nonlinear parameter)",
  method = "ML",
  packages = character(0),
  seed = 9105L,
  data = function(seed) {
    set.seed(seed)
    ng <- 15; m <- 8
    g <- factor(rep(seq_len(ng), each = m))
    x <- rep(seq(1, 10, length.out = m), ng)
    asym <- 10 + stats::rnorm(ng, 0, 1.5)
    data.frame(x = x, g = g, y = asym[g] / (1 + exp((5 - x) / 1.2)) +
                 stats::rnorm(ng * m, 0, 0.4))
  },
  # a start of the user's, as nls() and nlme() ask for this body: at the
  # default start scal = 0 divides by 0 (frm() says so and stops)
  fit = function(d, ...) frm(bf(y ~ Asym / (1 + exp((xmid - x) / scal)),
                                Asym ~ 1 + (1 | g), xmid + scal ~ 1,
                                nl = TRUE), data = d,
                             start = list(beta = c(8, 4, 2)), ...)
)

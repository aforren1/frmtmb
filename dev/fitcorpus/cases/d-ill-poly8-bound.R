# A degree-8 raw polynomial with an active upper bound on its top
# coefficient.
case <- list(
  id = "d-ill-poly8-bound",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.83.0 release', 'From lane",
    "nlstop2': LOW. 3359 (degree-8 raw polynomial with an active bound)",
    "still stops 2644, 779 and 2373 short (merged with its duplicate,",
    "'Filed at the 0.73.0 release', 'An active bound on an",
    "ill-conditioned design whose least-squares start is off').",
    "Construction: dev/nlstop2-rerun.R 3359 (c5198119), seed 1."),
  mechanism = "priors and bounds",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    deg <- 8
    set.seed(seed)
    d <- data.frame(x = runif(200, 1, 2))
    d$y <- sin(3 * d$x) + rnorm(200, 0, 0.2)
    for (k in 1:deg) d[[paste0("x", k)]] <- d$x^k
    d
  },
  fit = function(d, ...) {
    xn <- paste0("x", 1:8)
    fo <- as.formula(paste("y ~", paste0(xn, collapse = " + ")))
    # the bound one standard error below the least-squares estimate, so
    # it is active at the maximum
    l0 <- lm(fo, data = d)
    ub <- coef(l0)[["x8"]] - sqrt(diag(vcov(l0)))[["x8"]]
    frm(fo, data = d, prior = set_prior("", class = "b", coef = "x8",
                                        ub = ub), ...)
  },
  ref = list(
    # The log-likelihood is concave in the coefficients at each sigma and
    # the unbounded maximum is above the bound, so the bounded maximum
    # holds x8 at the bound: least squares with x8 * ub as an offset, ML
    # sigma (logLik.lm), the same gaussian likelihood with no constant.
    indep = function(d) {
      xn <- paste0("x", 1:8)
      fo <- as.formula(paste("y ~", paste0(xn, collapse = " + ")))
      l0 <- lm(fo, data = d)
      ub <- coef(l0)[["x8"]] - sqrt(diag(vcov(l0)))[["x8"]]
      d$off <- ub * d$x8
      l1 <- lm(as.formula(paste("y ~", paste0(xn[-8], collapse = " + "),
                                "+ offset(off)")), data = d)
      list(nll = -as.numeric(logLik(l1)),
           how = "lm with the bound coefficient held at ub")
    }
  )
)

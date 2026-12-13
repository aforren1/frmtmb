# A year slope (x = 2000 + 0.03 z) under a normal(0, 0.1) prior on its
# coefficient: route (b) does not run under a prior, and the fit stops
# short, warned.

# The same model on x' = (x - m) / s, fitted by frm with the prior carried
# to the twin's coefficient (b_x' = s b_x, so normal(0, 0.1 s)).
twin_fit <- function(d) {
  s <- stats::sd(d$x)
  d$x <- (d$x - mean(d$x)) / s
  suppressMessages(suppressWarnings(
    frm(y ~ x + (1 + x | g), data = d,
        prior = set_prior(sprintf("normal(0, %.17g)", 0.1 * s),
                          class = "b", coef = "x"))))
}

case <- list(
  id = "d-slope-prior",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane routeb': MEDIUM 'Route (b) does not run under a prior'",
    "(s 0.03: 1.56 and 0.0131 short, warned). Also the priors part of the",
    "0.85.0 'From lane slopecenter' MEDIUM 'Fits at the maximum on a slope",
    "far from zero still warn' (priors stop short). Construction:",
    "dev/routeb-designs.R prior_data and prior_spec, seed 302 (s 0.03,",
    "normal(0, 0.1) on b_x)."),
  mechanism = "random slope far from 0",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "MAP",
  packages = character(0),
  seed = 302L,
  data = function(seed) {
    s <- c(3, 0.3, 0.03)[seed %/% 100]
    set.seed(11)
    g <- factor(rep(1:24, each = 15))
    n <- length(g)
    z <- rnorm(n)
    z2 <- rnorm(n)
    b0 <- rnorm(24, 0, 0.6)
    b1 <- rnorm(24, 0, 0.4)
    d <- data.frame(g = g, x = 2000 + s * z, x2 = 100 + 2 * z2)
    d$y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + rnorm(n)
    d
  },
  fit = function(d, ...) frm(y ~ x + (1 + x | g), data = d,
                             prior = set_prior("normal(0, 0.1)", class = "b",
                                               coef = "x"), ...),
  ref = list(
    # The twin's maximum mapped to the year's units as a start:
    # beta_x = beta_x' / s, beta_0 = beta_0' - m beta_x' / s, and
    # (u0, u1) = T (u0', u1') with T = [1, -m / s; 0, 1 / s], so
    # Sigma = T Sigma' T'. The default box around the fit does not reach
    # a correlation parameter far out.
    starts = function(keys, p_fit) {
      ns <- asNamespace("frmtmb")
      d <- case$data(case$seed)
      m <- mean(d$x)
      s <- stats::sd(d$x)
      ft <- twin_fit(d)
      p <- stats::setNames(as.numeric(ft$opt$par), keys)
      bx <- p[["beta:x"]]
      p[["beta:x"]] <- bx / s
      p[["beta:(Intercept)"]] <- p[["beta:(Intercept)"]] - m * bx / s
      Tm <- rbind(c(1, -m / s), c(0, 1 / s))
      j <- grep("^theta:", keys)
      M <- ns$autoscale_theta_root(p[j], "us", 2)
      p[j] <- ns$autoscale_root_theta(Tm %*% M, "us", 2)
      # three jittered copies, so that more than one start can reach the
      # best value (reference.R asks two)
      p <- unname(p)
      J <- matrix(p, 4, length(p), byrow = TRUE)
      J[-1, ] <- J[-1, ] + 0.1 * sin(outer(1:3, seq_along(p)))
      J
    },
    # The twin's objective: the likelihood is equal (x is in the fixed and
    # the random part with an intercept in both), and the prior's log
    # density is lower by log s in the twin's units, so the twin's
    # objective is the case's plus log s: const = -log s. The twin's tape
    # keeps the digits the year's tape loses near a singular covariance.
    indep = function(d) {
      f <- twin_fit(d)
      list(nll = as.numeric(f$obj$fn(f$opt$par)),
           const = -log(stats::sd(d$x)),
           how = "frm on the standardized twin, prior mapped")
    }
  )
)

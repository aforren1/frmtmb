# A latent ar(cov = TRUE) block beside a random slope on a year column,
# bernoulli: centering is not taken beside a latent residual, and the fit
# stops at code 1 with its outer SEs lost.
case <- list(
  id = "n-ar-cov-yrslope",
  kind = "NOREPRO",
  # does not reproduce on 0.88.0: kept to show the run, not counted as a
  # DEFECT
  repro_note = "not short: the twin agrees within 1e-6 (helper b check)",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From the consolidation': MEDIUM 'A latent `ar(cov = TRUE)` block",
    "beside a random slope on a column far from zero: the fit stops short",
    "with every outer SE lost' (code 1 and a gradient warning; 4 of 6 fits",
    "lose every outer parameter). Construction:",
    "dev/rel088-ms2-heldcenter.R dat(seed, \"osa\"), seed 1. On rellib-r29",
    "the default warns (false convergence, gradient 248) and its logLik",
    "equals the standardized twin's (dev/dcorpus-b-probe1.R osa 1:3)."),
  mechanism = "random slope far from 0; latent residual",
  family_group = "binary",
  extension = "core",
  re = "intercept+slope, correlated; latent ar(cov = TRUE)",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, each = 10)))
    d$t <- rep(1:10, 20)
    z <- stats::rnorm(200)
    d$yr <- 2000 + 3 * z
    d$bin <- stats::rbinom(200, 1, stats::plogis(
      0.2 + 0.4 * d$x + stats::rnorm(20, 0, 0.6)[d$g] +
        stats::rnorm(20, 0, 0.3)[d$g] * z))
    d
  },
  fit = function(d, ...) frm(bin ~ x + (1 + yr | g) + ar(t, g, cov = TRUE),
                             family = bernoulli(), data = d, ...),
  ulp = fc_ulp_col("x"),
  ref = list(
    # The twin's maximum (yr' = (yr - m) / s) mapped to the year's units
    # as a start: (u0, u1) = T (u0', u1') with T = [1, -m / s; 0, 1 / s],
    # so Sigma = T Sigma' T' (theta_1 to theta_3; the ar block's
    # parameters and the coefficients are unchanged). The default box
    # around the fit does not reach a correlation parameter far out.
    starts = function(keys, p_fit) {
      ns <- asNamespace("frmtmb")
      d <- case$data(case$seed)
      m <- mean(d$yr)
      s <- stats::sd(d$yr)
      dt <- d
      dt$yr <- (d$yr - m) / s
      ft <- suppressMessages(suppressWarnings(case$fit(dt)))
      p <- as.numeric(ft$opt$par)
      Tm <- rbind(c(1, -m / s), c(0, 1 / s))
      j <- grep("^theta:", keys)[1:3]
      M <- ns$autoscale_theta_root(p[j], "us", 2)
      p[j] <- ns$autoscale_root_theta(Tm %*% M, "us", 2)
      # three jittered copies, so that more than one start can reach the
      # best value (reference.R asks two)
      p <- unname(p)
      J <- matrix(p, 4, length(p), byrow = TRUE)
      J[-1, ] <- J[-1, ] + 0.1 * sin(outer(1:3, seq_along(p)))
      J
    },
    # The same model on the standardized year, fitted by frm: yr enters
    # only the random block, a linear map of each group's effects, and the
    # Laplace approximation is invariant under a linear map of the random
    # effects, so the value is equal. glmmTMB's ar1() latent is another
    # parametrization whose equality with ar(cov = TRUE) is not shown, so
    # it is not used.
    indep = function(d) {
      d$yr <- (d$yr - mean(d$yr)) / stats::sd(d$yr)
      f <- suppressMessages(suppressWarnings(
        frm(bin ~ x + (1 + yr | g) + ar(t, g, cov = TRUE),
            family = bernoulli(), data = d)))
      list(nll = as.numeric(f$obj$fn(f$opt$par)),
           how = "frm on the standardized twin")
    }
  )
)

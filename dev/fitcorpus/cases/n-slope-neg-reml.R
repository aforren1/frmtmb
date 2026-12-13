# REML, a year slope -0.7 times its intercept (correlation -1): the
# boundary route's gate refuses a pre-fit whose gradient is just above
# grad_tol, and the fit warns at the maximum where the twin gives the
# boundary message.
case <- list(
  id = "n-slope-neg-reml",
  kind = "NOREPRO",
  # does not reproduce on 0.88.0: kept to show the run, not counted as a
  # DEFECT
  repro_note = "boundary message and no warning at draws 0 and 1, at the maximum (helper b check)",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane routeb': LOW 'The boundary route's gate refuses a pre-fit",
    "whose gradient is just above `grad_tol` where the twin's check accepts",
    "it' (REML, 25 groups of 12, x = 1990 + 5 z, slope -0.7 times the",
    "intercept, seed 1). Construction: dev/routeb-review-reml.R neg(1),",
    "REML = TRUE."),
  mechanism = "random slope far from 0; correlation at a limit",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    ng <- 25
    per <- 12
    g <- factor(rep(seq_len(ng), each = per))
    n <- ng * per
    z <- stats::rnorm(n)
    b0 <- stats::rnorm(ng, 0, 0.6)
    data.frame(g = g, x = 1990 + 5 * z,
               y = 1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(n))
  },
  fit = function(d, ...) frm(y ~ x + (1 + x | g), data = d, REML = TRUE, ...),
  ref = list(
    # The twin's maximum (x' = (x - m) / s) mapped to the year's units as
    # a start: (u0, u1) = T (u0', u1') with T = [1, -m / s; 0, 1 / s], so
    # Sigma = T Sigma' T' (the coefficients are inner under REML). The
    # default box around the fit does not reach a correlation parameter
    # far out.
    starts = function(keys, p_fit) {
      ns <- asNamespace("frmtmb")
      d <- case$data(case$seed)
      m <- mean(d$x)
      s <- stats::sd(d$x)
      dt <- d
      dt$x <- (d$x - m) / s
      ft <- suppressMessages(suppressWarnings(case$fit(dt)))
      p <- as.numeric(ft$opt$par)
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
    # glmmTMB REML on x' = (x - m) / s. The likelihood given the
    # coefficients is the same; REML integrates the coefficients with a
    # flat measure, and beta = A beta' with det A = 1 / s, so the twin's
    # restricted likelihood is s times the case's: nll = nll' + log s.
    # The slope's SE scales by 1 / s; the intercept's mixes with the
    # slope, so it is left out.
    indep = function(d) {
      s <- stats::sd(d$x)
      d$x <- (d$x - mean(d$x)) / s
      r <- fc_indep_glmmTMB(y ~ x + (1 + x | g), gaussian(), d, REML = TRUE)
      r$const <- log(s)
      r$se <- c("beta:x" = r$se[["beta:x"]] / s)
      r
    }
  )
)

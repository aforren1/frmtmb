# A random slope proportional to its intercept on a year column (true
# correlation 1 in the centered coordinates): the default warns where the
# twin gives the boundary message.
case <- list(
  id = "d-slope-bnd-prop",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.85.0 release (2026-11-30)',",
    "'From lane slopecenter': LOW (pre-existing) 'A random slope",
    "proportional to its intercept on a year column warns instead of the",
    "boundary message' (seeds 1 and 3 to 5). Lane routeb moved seeds 1, 3",
    "and 5 to the boundary route; seed 4 stays off it",
    "(dev/routeb-findings.md). Construction: dev/routeb-designs.R bnd_data",
    "(dev/slopes2-bnd.R), seed 4."),
  mechanism = "random slope far from 0; correlation at a limit",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "ML",
  packages = character(0),
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    b0 <- stats::rnorm(20, 0, 0.6)
    data.frame(g = g, x = 2000 + 3 * z,
               y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z + stats::rnorm(300))
  },
  fit = function(d, ...) frm(y ~ 1 + (1 + x | g), data = d, ...),
  ref = list(
    # The twin's maximum (the same model on x' = (x - m) / s) mapped to
    # the year's units as a start: (u0, u1) = T (u0', u1') with
    # T = [1, -m / s; 0, 1 / s], so Sigma = T Sigma' T'. The default box
    # around the fit does not reach a correlation parameter far out.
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
    # glmmTMB on the standardized column: x enters only the random block,
    # a linear map of each group's effects, so the ML value is equal and
    # the intercept is the same parameter. lme4 fits this boundary exactly
    # too (dev/routeb-lme4chk.R).
    indep = function(d) {
      d$x <- (d$x - mean(d$x)) / stats::sd(d$x)
      # on the standardized twin only the keys it leaves unchanged: the
      # intercept (x is in no fixed term) and the slope log sd
      fc_indep_glmmTMB(y ~ 1 + (1 + x | g), gaussian(), d,
                       keep = c("beta:(Intercept)", "theta:theta_2"))
    }
  )
)

# An exact alias of two correlated random-slope blocks (g2 a relabeled g)
# on a year column: only the sum of the two covariances is identified, and
# both correlations run to their limit. Scored on the outer SEs.
case <- list(
  id = "d-alias-slope-cor",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From the consolidation': MEDIUM 'An exact alias of two correlated",
    "random-slope blocks at a correlation limit keeps a finite one-term",
    "prediction SE, with no warning' (both correlation parameters at",
    "-880). The prediction route is not scored here; the outer parameters'",
    "SEs are. Construction: dev/rel088-ms1-alias.R dat(), seed 1."),
  mechanism = "aliased random-effect sds; correlation at a limit",
  family_group = "gaussian",
  extension = "core",
  re = "two aliased intercept+slope blocks",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
      stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
    data.frame(g = g, g2 = factor(paste0("h", as.integer(g))),
               x = 2000 + 3 * z, y = eta + stats::rnorm(300))
  },
  fit = function(d, ...) frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = d,
                             ...),
  ref = list(
    # The twin's maximum (the same model on x' = (x - m) / s) mapped to
    # the year's units as a start, block by block: (u0, u1) = T (u0', u1')
    # with T = [1, -m / s; 0, 1 / s], so Sigma = T Sigma' T'. The default
    # box around the fit does not reach a correlation parameter far out.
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
      th <- grep("^theta:", keys)
      for (b in 0:1) {
        j <- th[3 * b + 1:3]
        M <- ns$autoscale_theta_root(p[j], "us", 2)
        p[j] <- ns$autoscale_root_theta(Tm %*% M, "us", 2)
      }
      # three jittered copies, so that more than one start can reach the
      # best value (reference.R asks two)
      p <- unname(p)
      J <- matrix(p, 4, length(p), byrow = TRUE)
      J[-1, ] <- J[-1, ] + 0.1 * sin(outer(1:3, seq_along(p)))
      J
    },
    # glmmTMB on the standardized column: x enters only the random
    # blocks, a linear map of each group's effects in each block, so the
    # ML value is equal and the intercept is the same parameter
    indep = function(d) {
      d$x <- (d$x - mean(d$x)) / stats::sd(d$x)
      # on the standardized twin only the keys it leaves unchanged: the
      # intercept (x is in no fixed term) and the slope log sds
      fc_indep_glmmTMB(y ~ 1 + (1 + x | g) + (1 + x | g2), gaussian(), d,
                       keep = c("beta:(Intercept)", "theta:theta_2", "theta:theta_5"))
    }
  )
)

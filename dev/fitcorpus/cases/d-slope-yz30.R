# A calendar year with 30 percent of rows coded 0, as a random slope:
# short after the default's starts, warned.
case <- list(
  id = "d-slope-yz30",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane slopes2': LOW 'Short fits left after the default's starts,",
    "all warned' (`year_zero30` 2 of 40, up to 0.374). Construction:",
    "dev/slopes2-designs.R designs$year_zero30, seed 10 (0.374 short,",
    "warned, dev/routeb-findings.md 'oos')."),
  mechanism = "random slope far from 0",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "ML",
  packages = character(0),
  seed = 10L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    g <- factor(rep(seq_len(20), each = 15))
    z <- rnorm(n)
    b0 <- rnorm(20, 0, 0.5)
    b1 <- rnorm(20, 0, 0.5)
    eta <- 0.5 + b0[g] + (0.3 + b1[g]) * z
    x <- 2000 + 3 * z
    x[seq_len(n) %% 10 < 3] <- 0
    data.frame(g = g, x = x, y = eta + rnorm(n))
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
    # so the map is linear in each group's effects and the ML value is
    # equal; the intercept is the same parameter
    indep = function(d) {
      d$x <- (d$x - mean(d$x)) / stats::sd(d$x)
      # on the standardized twin only the keys it leaves unchanged: the
      # intercept (x is in no fixed term) and the slope log sd
      fc_indep_glmmTMB(y ~ 1 + (1 + x | g), gaussian(), d,
                       keep = c("beta:(Intercept)", "theta:theta_2"))
    }
  )
)

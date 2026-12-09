# A slope on a column of spread 1e-4, autoscale = FALSE: the correlation
# parameter runs past the clamp at a short stop, and the fit says the
# data do not determine it ("flat") rather than that it stopped short.
case <- list(
  id = "d-slope-corclamp-short",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.84.0 release (2026-11-16)',",
    "LOW 'A flat correlation past the clamp at a short stop keeps the",
    "\"flat\" warning' (dev/slopetrig-findings.md, step 4: gaussian 1e-4",
    "seeds 1, 2, 3, 6 stop 1.68 to 30.5 short). Construction:",
    "dev/slopetrig-cor.R (c5198119), gaussian, spread 1e-4, seed 1."),
  mechanism = "correlation at a limit; random slope scale",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    x0 <- rnorm(300)
    eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * x0
    y <- eta + rnorm(300)
    data.frame(g = g, x = x0 * 1e-4, y = y)
  },
  fit = function(d, ...) frm(y ~ 1 + (1 + x | g), data = d,
                             control = frmtmb_control(autoscale = FALSE),
                             ...),
  ref = list(
    # The twin's maximum (the same model on x' = (x - m) / s) mapped to
    # the column's units as a start: (u0, u1) = T (u0', u1') with
    # T = [1, -m / s; 0, 1 / s], so Sigma = T Sigma' T'. The fit's slope
    # sd may stop far from the maximum's on this scale (log sd near 8.5).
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
    # the intercept is the same parameter
    indep = function(d) {
      d$x <- (d$x - mean(d$x)) / stats::sd(d$x)
      # on the standardized twin only the keys it leaves unchanged: the
      # intercept (x is in no fixed term) and the slope log sd
      fc_indep_glmmTMB(y ~ 1 + (1 + x | g), gaussian(), d,
                       keep = c("beta:(Intercept)", "theta:theta_2"))
    }
  )
)

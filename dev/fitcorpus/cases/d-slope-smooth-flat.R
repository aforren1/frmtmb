# A flat s(w) beside a year slope (x = 2000 + 0.03 z): warns "false
# convergence" and a gradient warning at the maximum (a false alarm).
case <- list(
  id = "d-slope-smooth-flat",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane routeb': MEDIUM 'A flat `s(w)` beside a year slope still",
    "warns at the reference' (3 of 4 warn, within 9.5e-6 of the",
    "reference). Also the 0.85.0 'From lane slopecenter' MEDIUM 'Fits at",
    "the maximum on a slope far from zero still warn'. Construction:",
    "dev/routeb-designs.R smooth_data, seed 1 (both warnings on rellib-r29,",
    "dev/dcorpus-b-probe1.R smooth 1:4)."),
  mechanism = "random slope far from 0; smooth sd near 0",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated; smooth",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    s <- if (seed >= 10) 0.1 else 0.03
    set.seed(seed)
    g <- factor(rep(seq_len(20), each = 15))
    n <- 300
    z <- rnorm(n)
    eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
    d <- data.frame(g = g, x = 2000 + s * z, y = eta + rnorm(n))
    set.seed(100 + seed)
    d$w <- runif(nrow(d))
    d
  },
  fit = function(d, ...) frm(y ~ s(w) + x + (1 + x | g), data = d, ...),
  ref = list(
    # The twin's maximum (x' = (x - m) / s) mapped to the year's units as
    # a start: beta_x = beta_x' / s, beta_0 = beta_0' - m beta_x' / s,
    # and (u0, u1) = T (u0', u1') with T = [1, -m / s; 0, 1 / s], so
    # Sigma = T Sigma' T' (theta_1 to theta_3; theta_4 is the smooth's sd,
    # unchanged). The default box around the fit does not reach a
    # correlation parameter far out.
    starts = function(keys, p_fit) {
      ns <- asNamespace("frmtmb")
      d <- case$data(case$seed)
      m <- mean(d$x)
      s <- stats::sd(d$x)
      dt <- d
      dt$x <- (d$x - m) / s
      ft <- suppressMessages(suppressWarnings(case$fit(dt)))
      p <- stats::setNames(as.numeric(ft$opt$par), keys)
      bx <- p[["beta:x"]]
      p[["beta:x"]] <- bx / s
      p[["beta:(Intercept)"]] <- p[["beta:(Intercept)"]] - m * bx / s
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
    # The same model on the standardized column, fitted by frm: x enters
    # the fixed and the random part with an intercept in both, so the map
    # is linear and the ML value is equal, and the twin's tape does not
    # lose digits near a singular covariance as the year's tape does
    # (dev/round-20261205.md, lane routeb, "user-tape noise"). No other
    # package fits s() with this basis and penalty.
    indep = function(d) {
      d$x <- (d$x - mean(d$x)) / stats::sd(d$x)
      f <- suppressMessages(suppressWarnings(
        frm(y ~ s(w) + x + (1 + x | g), data = d)))
      list(nll = as.numeric(f$obj$fn(f$opt$par)),
           how = "frm on the standardized twin")
    }
  )
)

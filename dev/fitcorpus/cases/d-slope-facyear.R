# A factor-by-year column in a 3 x 3 random block (1 + trt + x): a
# boundary stop that route (b) does not cover, warned at the maximum.
case <- list(
  id = "d-slope-facyear",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane routeb': MEDIUM 'Route (b) at a boundary covers only the",
    "correlation of a 2 x 2 `us()` block past the clamp in both",
    "coordinates; the other boundary stops still warn at the reference'",
    "(`fac_year` seeds 1 and 10, false convergence with a gradient or SE",
    "warning). Also the 0.85.0 'From lane slopecenter' MEDIUM 'Fits at the",
    "maximum on a slope far from zero still warn' (fac_year, trt * year).",
    "Construction: dev/slopes2-designs.R designs$fac_year, seed 1."),
  mechanism = "random slope far from 0; correlation at a limit",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+trt+slope, correlated 3 x 3",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    g <- factor(rep(seq_len(20), each = 15))
    z <- rnorm(n)
    b0 <- rnorm(20, 0, 0.5)
    b1 <- rnorm(20, 0, 0.5)
    trt <- rep(c(1, 0), length.out = n)
    bt <- rnorm(20, 0, 0.5)
    eta <- 0.5 + b0[g] + trt * (0.2 + bt[g]) + trt * (0.3 + b1[g]) * z
    data.frame(g = g, trt = trt, x = trt * (2000 + 3 * z),
               y = eta + rnorm(n))
  },
  fit = function(d, ...) frm(y ~ trt + x + (1 + trt + x | g), data = d, ...),
  ref = list(
    # The twin's maximum (x = m trt + s x' on the treated rows) mapped to
    # the year's units as a start: beta_x = beta_x' / s,
    # beta_trt = beta_trt' - m beta_x' / s, and each group's effects
    # u = T u' with T = [1, 0, 0; 0, 1, -m / s; 0, 0, 1 / s], so
    # Sigma = T Sigma' T'. The default box around the fit does not reach
    # correlation parameters far out.
    starts = function(keys, p_fit) {
      ns <- asNamespace("frmtmb")
      d <- case$data(case$seed)
      on <- d$trt == 1
      m <- mean(d$x[on])
      s <- stats::sd(d$x[on])
      dt <- d
      dt$x[on] <- (d$x[on] - m) / s
      ft <- suppressMessages(suppressWarnings(case$fit(dt)))
      p <- stats::setNames(as.numeric(ft$opt$par), keys)
      bx <- p[["beta:x"]]
      p[["beta:x"]] <- bx / s
      p[["beta:trt"]] <- p[["beta:trt"]] - m * bx / s
      Tm <- rbind(c(1, 0, 0), c(0, 1, -m / s), c(0, 0, 1 / s))
      j <- grep("^theta:", keys)
      M <- ns$autoscale_theta_root(p[j], "us", 3)
      p[j] <- ns$autoscale_root_theta(Tm %*% M, "us", 3)
      # three jittered copies, so that more than one start can reach the
      # best value (reference.R asks two)
      p <- unname(p)
      J <- matrix(p, 4, length(p), byrow = TRUE)
      J[-1, ] <- J[-1, ] + 0.1 * sin(outer(1:3, seq_along(p)))
      J
    },
    # lme4 on x standardized within the treated rows: x = m trt + s x', a
    # linear map of the columns (1, trt, x) of both the fixed and the
    # random part, so the ML value is equal. glmmTMB's logLik() read NA on
    # this twin in the first reference run. lme4's SEs are conditional on
    # the covariance parameters, not the joint Hessian's, so none are
    # compared.
    indep = function(d) {
      on <- d$trt == 1
      m <- mean(d$x[on])
      s <- stats::sd(d$x[on])
      d$x[on] <- (d$x[on] - m) / s
      m4 <- suppressMessages(lme4::lmer(y ~ trt + x + (1 + trt + x | g),
                                        data = d, REML = FALSE))
      list(nll = -as.numeric(stats::logLik(m4)),
           how = paste("lme4", utils::packageVersion("lme4"), "ML"))
    }
  )
)

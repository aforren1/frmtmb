# A year slope in gr(g, by = h) with three levels, autoscale = FALSE:
# a lower maximum with no warning.
case <- list(
  id = "d-slope-grby3-noscale",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane slopes2': MEDIUM 'Under `autoscale = FALSE` a random slope",
    "far from 0 stops at a lower maximum with no warning'; `grby3` is short",
    "on 10 of 10, by up to 62.9. Construction: dev/slopes2-designs.R",
    "designs$grby3, seed 10 (62.946 below the standardized twin, silent,",
    "dev/dcorpus-b-probe1.R grby3 1:10 on rellib-r29)."),
  mechanism = "random slope far from 0",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope by 3 levels, correlated",
  method = "ML",
  packages = character(0),
  seed = 10L,
  data = function(seed) {
    set.seed(8440 + seed)
    G <- 24
    g <- factor(rep(seq_len(G), times = rep(c(8, 12, 20), each = 8)))
    n <- length(g)
    h <- factor(c("a", "b", "c")[(as.integer(g) - 1) %/% 8 + 1])
    z <- rnorm(n)
    d <- data.frame(g = g, h = h, x = 1990 + 2 * z + as.integer(h))
    d$y <- 1 + rnorm(G, 0, 0.6)[g] + (0.4 + rnorm(G, 0, 0.4)[g]) * z +
      rnorm(n)
    d
  },
  fit = function(d, ...) frm(y ~ 1 + (1 + x | gr(g, by = h)), data = d,
                             control = frmtmb_control(autoscale = FALSE),
                             ...),
  ref = list(
    # The box around the fit's lower maximum does not reach the slopes'
    # sds and correlations in the year's units, so the twin's maximum
    # (the same model on x' = (x - m) / s) is mapped to them as a start:
    # each block's effects are (u0, u1) = T (u0', u1') with
    # T = [1, -m / s; 0, 1 / s], so Sigma = T Sigma' T'.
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
      for (b in 0:2) {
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
    # glmmTMB on the standardized column, one us() block per level of h
    # through indicator columns. Each g sits in one level of h, so a
    # group's effects in another level's block meet no row and integrate
    # to 1: the same likelihood as gr(g, by = h). x enters only the random
    # block, so x -> (x - m) / s is a linear map of each group's effects
    # (absorbed by the unstructured covariance) and the ML value is equal;
    # the intercept is the same parameter, so its SE is comparable.
    indep = function(d) {
      d$xs <- (d$x - mean(d$x)) / stats::sd(d$x)
      for (l in levels(d$h)) d[[paste0("i", l)]] <- as.numeric(d$h == l)
      fc_indep_glmmTMB(y ~ 1 + (0 + ia + ia:xs | g) + (0 + ib + ib:xs | g) +
                         (0 + ic + ic:xs | g), gaussian(), d,
                       # on the twin only the keys it leaves unchanged: the
                       # intercept and the slope log sds
                       keep = c("beta:(Intercept)", "theta:theta_2", "theta:theta_5",
                         "theta:theta_8"))
    }
  )
)

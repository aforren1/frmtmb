# A year with 30 percent zeros as a random slope in gr(g, by = h): short
# after the default's starts, warned.
case <- list(
  id = "d-slope-grbyz",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane slopes2': LOW 'Short fits left after the default's starts,",
    "all warned' (`grby` 5 of 20, up to 2.27). Construction:",
    "dev/reviews/slopes2-rv-bulk.R design grby, seed 13 (2.271 below the",
    "standardized twin, an SE warning, on rellib-r29;",
    "dev/dcorpus-b-probe1.R grbyz 1:20)."),
  mechanism = "random slope far from 0",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope by 2 levels, correlated",
  method = "ML",
  packages = character(0),
  seed = 13L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:20, each = 15))
    z <- rnorm(300)
    z2 <- rnorm(300)
    b0 <- rnorm(20, 0, 0.5)
    b1 <- rnorm(20, 0, 0.5)
    b2 <- rnorm(20, 0, 0.5)
    e <- rnorm(300)
    i <- seq_len(300)
    data.frame(g = g, h = factor(as.integer(g) > 10),
               x = ifelse(i %% 10 < 3, 0, 2000 + 3 * z),
               y = 0.5 + b0[g] + (0.3 + b1[g]) * z + e)
  },
  fit = function(d, ...) frm(y ~ 1 + (1 + x | gr(g, by = h)), data = d, ...),
  ref = list(
    # The twin's maximum (the same model on x' = (x - m) / s) mapped to the
    # year's units as a start, block by block: (u0, u1) = T (u0', u1')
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
      J <- matrix(p, 4, length(p), byrow = TRUE)
      J[-1, ] <- J[-1, ] + 0.1 * sin(outer(1:3, seq_along(p)))
      J
    },
    # glmmTMB on the standardized column, one us() block per level of h
    # through indicator columns. Each g sits in one level of h, so a
    # group's effects in the other level's block meet no row and integrate
    # to 1: the same likelihood as gr(g, by = h). x enters only the random
    # block, a linear map of each group's effects, so the ML value is
    # equal and the intercept is the same parameter.
    indep = function(d) {
      d$xs <- (d$x - mean(d$x)) / stats::sd(d$x)
      d$ia <- as.numeric(d$h == "FALSE")
      d$ib <- as.numeric(d$h == "TRUE")
      fc_indep_glmmTMB(y ~ 1 + (0 + ia + ia:xs | g) + (0 + ib + ib:xs | g),
                       gaussian(), d,
                       # on the twin only the keys it leaves unchanged: the
                       # intercept and the slope log sds
                       keep = c("beta:(Intercept)", "theta:theta_2", "theta:theta_5"))
    }
  )
)

# An ordinal fit of prod terms of columns shifted by 1e6.
case <- list(
  id = "d-ord-shift1e6-prod",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.80.0 release': MINOR. Products",
    "and powers of columns shifted by 1e6 under an ordinal family stop 8.6",
    "to 28.6 short, with warnings. Construction:",
    "dev/review-rel-bigx-noint.R (c5198119), seed 1, m 1e6,",
    "`cumulative()` `y ~ w1 * w2`."),
  mechanism = "ill-conditioned design",
  family_group = "ordinal",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    m <- 1e6
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                    f = factor(sample(letters[1:3], n, TRUE)))
    eta <- 0.5 * d$x1 - 0.4 * d$x2 + 0.6 * d$x1 * d$x2 + 0.3 * d$x1^2
    d$yo <- cut(eta + rlogis(n), c(-Inf, -0.5, 0.5, 1.5, Inf),
                labels = 1:4, ordered_result = TRUE)
    d$w1 <- d$x1 + m
    d$w2 <- d$x2 + m
    d[, c("x1", "x2", "w1", "w2", "yo")]
  },
  fit = function(d, ...) frm(yo ~ w1 * w2, family = cumulative(),
                             data = d, ...),
  ulp = fc_ulp_col("w1"),
  ref = list(
    # ordinal::clm (logit) on the centered columns: the thresholds absorb
    # the constant that the shift adds, so its column space and its
    # likelihood are the shifted model's (P(y <= k) = plogis(theta_k -
    # eta) in both), with no constant. Its coefficients are on another
    # basis, so it gives no SEs to compare.
    indep = function(d) {
      d$xc1 <- d$w1 - 1e6
      d$xc2 <- d$w2 - 1e6
      fo <- yo ~ xc1 * xc2
      m <- ordinal::clm(fo, data = d, link = "logit")
      list(nll = -as.numeric(logLik(m)), how = "ordinal::clm, centered")
    },
    # The multi-start on the shifted coefficients cannot find the maximum
    # (their scales differ by 1e6), so these starts map clm's centered
    # maximum to the shifted basis: eta_c = b1 xc1 + b2 xc2 + b3 xc1 xc2
    # is (b1 - b3 m) w1 + (b2 - b3 m) w2 + b3 w1 w2 + C with C = b3 m^2 -
    # (b1 + b2) m, which the thresholds absorb (theta - C); tau_raw is the
    # first threshold, then the logs of the gaps.
    starts = function(keys, p_fit) {
      d <- case$data(case$seed)
      m <- 1e6
      d$xc1 <- d$w1 - m
      d$xc2 <- d$w2 - m
      cm <- ordinal::clm(yo ~ xc1 * xc2, data = d, link = "logit")
      b <- cm$beta
      th <- cm$alpha - (b[["xc1:xc2"]] * m^2 - (b[["xc1"]] + b[["xc2"]]) * m)
      p <- p_fit
      p[keys == "beta:w1"] <- b[["xc1"]] - b[["xc1:xc2"]] * m
      p[keys == "beta:w2"] <- b[["xc2"]] - b[["xc1:xc2"]] * m
      p[keys == "beta:w1:w2"] <- b[["xc1:xc2"]]
      p[grep("^tau_raw:", keys)] <- c(th[1], log(diff(th)))
      rbind(p)
    }
  )
)

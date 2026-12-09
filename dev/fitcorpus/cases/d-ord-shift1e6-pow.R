# An ordinal fit of pow terms of columns shifted by 1e6.
case <- list(
  id = "d-ord-shift1e6-pow",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.80.0 release': MINOR. Products",
    "and powers of columns shifted by 1e6 under an ordinal family stop 8.6",
    "to 28.6 short, with warnings. Construction:",
    "dev/review-rel-bigx-noint.R (c5198119), seed 1, m 1e6,",
    "`cumulative()` `y ~ w1 + I(w1^2)`."),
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
  fit = function(d, ...) frm(yo ~ w1 + I(w1^2), family = cumulative(),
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
      fo <- yo ~ xc1 + I(xc1^2)
      m <- ordinal::clm(fo, data = d, link = "logit")
      list(nll = -as.numeric(logLik(m)), how = "ordinal::clm, centered")
    },
    # The multi-start on the shifted coefficients cannot find the maximum
    # (their scales differ by 1e6), so this start maps clm's centered
    # maximum to the shifted basis: eta_c = b1 xc + b2 xc^2 is (b1 - 2 m
    # b2) w + b2 w^2 + C with C = b2 m^2 - b1 m, which the thresholds
    # absorb (theta - C); tau_raw is the first threshold, then the logs
    # of the gaps.
    starts = function(keys, p_fit) {
      d <- case$data(case$seed)
      m <- 1e6
      d$xc1 <- d$w1 - m
      cm <- ordinal::clm(yo ~ xc1 + I(xc1^2), data = d, link = "logit")
      b <- unname(cm$beta)
      th <- cm$alpha - (b[2] * m^2 - b[1] * m)
      p <- p_fit
      p[keys == "beta:w1"] <- b[1] - 2 * m * b[2]
      p[keys == "beta:I(w1^2)"] <- b[2]
      p[grep("^tau_raw:", keys)] <- c(th[1], log(diff(th)))
      rbind(p)
    }
  )
)

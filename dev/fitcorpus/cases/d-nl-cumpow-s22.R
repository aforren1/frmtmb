# A power body under cumulative(), the review's fresh row pow seed 22.
case <- list(
  id = "d-nl-cumpow-s22",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.83.0 release', 'From lane",
    "nlstop2': LOW. Cumulative `a * xp^b` seed 22 of the review's fresh",
    "rows stops 1.03 short at code 0 with no warning. Construction:",
    "dev/nlstop2-fresh.R (c5198119) gen('cumulative', 'pow', 22002)."),
  mechanism = "nonlinear body",
  family_group = "ordinal",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 22002L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                    w = round(rnorm(n), 3), xp = round(runif(n, 0.1, 5), 3),
                    xq = round(runif(n, 0, 5), 3),
                    xb = round(runif(n, 0, 3000), 1),
                    g = factor(sample(1:15, n, TRUE)))
    d$ug <- rnorm(15, 0, 0.4)[d$g]
    lat <- 1 * d$xp^0.5
    d$nt <- 10L
    d$y <- ordered(cut(lat + rlogis(n), c(-Inf, 0.5, 1.5, 3, Inf),
                       labels = 1:4))
    d[, c("xp", "y")]
  },
  fit = function(d, ...) frm(bf(y ~ a * xp^b, a ~ 1, b ~ 1, nl = TRUE),
                             family = cumulative(), data = d, ...),
  ulp = fc_ulp_col("xp"),
  ref = list(
    # No maximum exists. On the hand-written cumulative logit (the same
    # density, brms's convention P(y <= k) = plogis(theta_k - eta)), with
    # the body written exp(lc) (xp / xp_(4))^b and every other parameter
    # optimized from 40 starts, the profile falls monotonically as b goes
    # down: 408.3554 at b -10, 406.9315 at -40, 406.5733 at -80, 406.5097
    # at -320, and its limit (the three lowest rows, all y = 4, at eta
    # +Inf; the fourth at a free eta; the rest at 0) is 406.5097161, not
    # attained (dev/dcorpus-a-cumpow.R). The fit's 408.3803 is 1.87 above
    # the supremum. The item's best start (407.3511) was a point on this
    # descent, not a maximum.
    no_max = TRUE,
    # the supremum on draw 0, for the gap column (a ulp draw moves it by
    # far less than the gap); the review confirmed it on a log-space twin
    # (dev/dcorpus-rev-cumpow2.R: 406.5097161 at b -307 to -392)
    sup = 406.5097161
  )
)

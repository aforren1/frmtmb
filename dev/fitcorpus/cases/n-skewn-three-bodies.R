# skew_normal with three bodies: mu, sigma and alpha.
case <- list(
  id = "n-skewn-three-bodies",
  kind = "NOREPRO",
  # does not reproduce on 0.88.0: kept to show the run, not counted as a
  # DEFECT
  repro_note = "the default reaches the best of the review's 8 random starts on all 16 rows of the item's grid (dev/dcorpus-a-skew.R)",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.80.0 release': skew_normal with",
    "three bodies (mu, sigma, alpha) stops 68 to 86 nats short on 3 of 16",
    "rows. Construction: dev/review-fitedge-nl.R tri (c5198119),",
    "gen(seed * 100 + 7, slope)."),
  mechanism = "nonlinear body",
  family_group = "skew",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 107L,
  data = function(seed) {
    slope <- 0.6
    set.seed(seed); n <- 300
    d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                    w = round(rnorm(n), 3))
    lat <- 1.5 * exp(slope * d$x) + 0.3 * d$z
    d$yo <- ordered(cut(lat * exp(0.3 * d$z) + rlogis(n),
                        c(-Inf, 0.5, 1.5, 3, Inf), labels = 1:4))
    d$yg <- lat + rnorm(n, 0, 0.5 * exp(0.4 * d$z))
    d$y <- lat + 0.5 * exp(0.3 * d$z) * (rexp(n) - 1) * (1 + 0.5 * (d$w > 0))
    d[, c("x", "z", "w", "y")]
  },
  fit = function(d, ...) {
    f <- bf(y ~ 1) + nlf(mu ~ b1 * (1 - exp(-b2 * x))) +
      nlf(sigma ~ s0 + s1 * s2 * z) + nlf(alpha ~ a1 * a2 * w) +
      lf(b1 ~ 1) + lf(b2 ~ 1) + lf(s0 ~ 1) + lf(s1 ~ 1) + lf(s2 ~ 1) +
      lf(a1 ~ 1) + lf(a2 ~ 1)
    frm(f, family = skew_normal(), data = d, ...)
  },
  ref = list(
    # Not reproduced on 0.88.0: on all 16 rows of the item's grid (bodies
    # exp and sat, seeds 1 to 4, slopes +-0.6) the default fit reaches the
    # best of the review's 8 random starts (dev/dcorpus-a-skew.R); this
    # row is sat, seed 1, slope +0.6. The products s1 s2 and a1 a2 leave
    # one direction each that the data do not determine, so their four
    # SEs are rightly lost; the identified ones take the pseudo-inverse
    # (fc_se_from_H()): s0 0.03797, as the package (dev/dcorpus-a-pinv.R).
    nstart = 50L
  )
)

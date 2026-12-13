# The saturating body b1 (1 - exp(-b2 x)) under gaussian on a curve with a
# level (1.5 exp(0.6 x) + 0.3 z).
case <- list(
  id = "n-nl-satexp-level",
  kind = "NOREPRO",
  # does not reproduce on 0.88.0: kept to show the run, not counted as a
  # DEFECT
  repro_note = "the default reaches 530.4714, the higher maximum the item names (-530.47), with a frmtmb_nl_multistart message (dev/dcorpus-probe2.log)",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.79.0 release', MAJOR list:",
    "'b1 (1 - exp(-b2 x))` under gaussian is about 70 nats short at code",
    "0, no warning, 5 of 5 seeds' (-601.79 against -530.47 at seed 101).",
    "Construction: dev/review-nlfix-d10.R (c5198119), seed 101; the start",
    "(b1, b2) = (-2, -0.5) reaches the higher maximum."),
  mechanism = "nonlinear body",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 101L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    d <- data.frame(x = round(stats::rnorm(n), 3),
                    z = round(stats::rnorm(n), 3))
    lat <- 1.5 * exp(0.6 * d$x) + 0.3 * d$z
    d$y <- lat + stats::rnorm(n, 0, 0.5)
    d
  },
  fit = function(d, ...) frm(bf(y ~ b1 * (1 - exp(-b2 * x)), b1 + b2 ~ 1,
                                nl = TRUE), data = d, ...),
  ref = list(
    # The exact profile: for fixed b2 the mean is linear in b1, so b1 and
    # sigma have closed forms and the gaussian log-likelihood is
    # -n/2 (log(2 pi RSS / n) + 1), the package's; b2 on a fine grid over
    # (-5, 5) and polished by optimize() around the best cell. No constant.
    indep = function(d) {
      x <- d$x
      y <- d$y
      n <- length(y)
      prof <- function(b2) {
        z <- 1 - exp(-b2 * x)
        if (!all(is.finite(z)) || sum(z * z) == 0) return(-Inf)
        b1 <- sum(y * z) / sum(z * z)
        rss <- sum((y - b1 * z)^2)
        -n / 2 * (log(2 * pi * rss / n) + 1)
      }
      g <- seq(-5, 5, by = 1e-3)
      g <- g[g != 0]
      v <- vapply(g, prof, 0)
      i <- which.max(v)
      o <- stats::optimize(prof, c(g[max(1, i - 1)], g[min(length(g), i + 1)]),
                           maximum = TRUE, tol = 1e-12)
      list(nll = -max(o$objective, v[i]),
           how = "exact profile in b2 (grid over (-5, 5) and optimize)")
    },
    # the review's start, and a line of b2 values
    starts = function(keys, p_fit) {
      j1 <- grep("^beta:b1_", keys)
      j2 <- grep("^beta:b2_", keys)
      out <- NULL
      for (b2 in c(-2, -1, -0.5, -0.2, 0.2, 0.5, 1, 2)) {
        p <- p_fit
        p[j1] <- if (b2 < 0) -2 else 2
        p[j2] <- b2
        out <- rbind(out, p)
      }
      out
    }
  )
)

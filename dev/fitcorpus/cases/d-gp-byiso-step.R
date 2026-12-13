# gp(x, x2, by = g, iso = FALSE) on a step-shaped curve: four exact length
# scales, a silent short stop.
case <- list(
  id = "d-gp-byiso-step",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane gpjoint': MEDIUM 'Gaussian fits with two or more exact gp()",
    "length scales still stop silently short, mostly on a step-shaped",
    "curve' (`byiso step 80 3` 5.261). Construction: dev/gpjoint-data.R",
    "gpj_row(\"rv\", \"byiso\", \"step\", 80, 3) (seed 91000 + 37 seed + n)."),
  mechanism = "gp length scales",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact anisotropic by 2 levels",
  method = "ML",
  packages = character(0),
  seed = 3L,
  data = function(seed) {
    n <- 80
    set.seed(91000 + seed * 37 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    f <- function(x) 2 * (x > 5) - 1
    z <- rnorm(n)
    x2 <- round(runif(n, 0, 10), 4)
    g2 <- factor(sample(c("a", "b"), n, TRUE))
    # draws the grid's generator makes for its other classes, kept so the
    # stream matches
    g3 <- factor(sample(c("a", "b", "c"), n, TRUE))
    g3u <- factor(sample(c("a", "b", "c"), n, TRUE, prob = c(0.47, 0.47,
                                                             0.06)))
    data.frame(x = x, x2 = x2, g = g2,
               y = f(x) + 0.3 * cos(x2) + 0.05 * rnorm(n))
  },
  fit = function(d, ...) frm(bf(y ~ g + gp(x, x2, by = g, iso = FALSE)),
                             data = d, ...),
  ref = list(
    # each level's sd at 1 and its two length scales on a grid, the
    # levels apart: the step wants a short scale along x and a long one
    # along x2, which the default box around the fit's basin does not
    # cross to (the grid of dev/reviews/gpjoint-rv-hs.R ref_starts(), per
    # dimension)
    starts = function(keys, p_fit) {
      th <- grep("^theta:", keys)
      gr <- c(0.1, 0.5, 2, 8)
      out <- NULL
      for (a1 in gr) for (a2 in gr) for (b1 in c(0.1, 1, 8)) {
        p <- p_fit
        # theta layout: level a sd, length scales x, x2; level b sd,
        # length scales x, x2
        p[th] <- c(0, log(a1), log(a2), 0, log(b1), log(a2))
        out <- rbind(out, p)
      }
      out
    }
  )
)

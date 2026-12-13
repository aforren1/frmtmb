# gp(x2) beside gp(x, by = g) on a step-shaped curve: three exact length
# scales, a silent short stop.
case <- list(
  id = "d-gp-zby-step",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane gpjoint': MEDIUM 'Gaussian fits with two or more exact gp()",
    "length scales still stop silently short, mostly on a step-shaped",
    "curve' (`zby step 40 3` 6.018). Construction: dev/gpjoint-data.R",
    "gpj_row(\"rv\", \"zby\", \"step\", 40, 3) (seed 91000 + 37 seed + n)."),
  mechanism = "gp length scales",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact + gp exact by 2 levels",
  method = "ML",
  packages = character(0),
  seed = 3L,
  data = function(seed) {
    n <- 40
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
               y = f(x) + 0.5 * cos(x2) + 0.05 * rnorm(n))
  },
  fit = function(d, ...) frm(bf(y ~ gp(x2) + gp(x, by = g)), data = d, ...),
  ref = list(
    # each block's sd at 1 and its length scale on a grid: gp(x2) on a
    # coarse grid, the two levels of gp(x, by = g) crossed, as the step can
    # take a short scale in one level and a long one in the other (the
    # grid of dev/reviews/gpjoint-rv-hs.R ref_starts(), crossed)
    starts = function(keys, p_fit) {
      th <- grep("^theta:", keys)
      gr <- c(0.1, 0.3, 1, 3, 8)
      out <- NULL
      for (r0 in c(0.3, 1, 3)) for (r1 in gr) for (r2 in gr) {
        p <- p_fit
        # theta layout: gp(x2) sd, length scale; then gp(x, by = g) level
        # a sd, length scale; level b sd, length scale
        p[th] <- c(0, log(r0), 0, log(r1), 0, log(r2))
        out <- rbind(out, p)
      }
      out
    }
  )
)

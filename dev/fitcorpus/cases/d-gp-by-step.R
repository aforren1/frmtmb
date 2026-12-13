# gp(x, by = g) on a step-shaped curve with sigma ~ z: two exact length
# scales, a silent short stop.
case <- list(
  id = "d-gp-by-step",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane gpjoint': MEDIUM 'Gaussian fits with two or more exact gp()",
    "length scales still stop silently short, mostly on a step-shaped",
    "curve' (`by step 80 2` 7.303). Construction: dev/gpjoint-data.R",
    "gpj_row(\"lane\", \"by\", \"step\", 80, 2) (seed 74000 + 31 seed + n)."),
  mechanism = "gp length scales",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact by 2 levels",
  method = "ML",
  packages = character(0),
  seed = 2L,
  data = function(seed) {
    n <- 80
    set.seed(74000 + seed * 31 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    f <- function(x) 2 * (x > 5) - 1
    z <- rnorm(n)
    e <- 0.02 * rnorm(n)
    g <- factor(sample(c("a", "b"), n, TRUE))
    data.frame(x = x, z = z, g = g, y = f(x) + e)
  },
  fit = function(d, ...) frm(bf(y ~ g + gp(x, by = g), sigma ~ z), data = d,
                             ...),
  ref = list(
    # each block's sd at 1 and its length scale on a grid, every pair of
    # the two levels' length scales: a step is fitted by a short length
    # scale in one level and a long one in the other, or the reverse, and
    # the default box around the fit's basin does not cross between them
    # (the grid of dev/reviews/gpjoint-rv-hs.R ref_starts(), crossed)
    starts = function(keys, p_fit) {
      th <- grep("^theta:", keys)
      gr <- c(0.1, 0.3, 1, 3, 8)
      out <- NULL
      for (r1 in gr) for (r2 in gr) {
        p <- p_fit
        # theta layout: level a sd, length scale; level b sd, length scale
        p[th] <- c(0, log(r1), 0, log(r2))
        out <- rbind(out, p)
      }
      out
    }
  )
)

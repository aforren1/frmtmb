# An approximate gp() beside an exact one, with a sigma model.
case <- list(
  id = "d-gp-hsgp-sigz",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane gpjoint': MEDIUM. `bf(y ~ gp(x) + gp(x2, k = 10), sigma ~ z)`",
    "stops silently short by 35.5. Construction: dev/reviews/gpjoint-rv-hs.R",
    "class hsigz, curve two, n 80, seed 2 (seed 62000 + 43 seed + n)."),
  mechanism = "gp length scales",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact + gp approximate",
  method = "ML",
  packages = character(0),
  seed = 2L,
  data = function(seed) {
    n <- 80
    set.seed(62000 + 43 * seed + n)
    x <- sort(round(runif(n, 0, 10), 4))
    x2 <- round(runif(n, 0, 10), 4)
    x3 <- round(runif(n, 0, 10), 4)
    z <- rnorm(n)
    g <- factor(sample(c("a", "b"), n, TRUE))
    f <- sin(x) + 0.4 * sin(10 * x)
    e <- rnorm(n)
    h <- 0.5 * cos(x2)
    y <- f + h + 0.05 * exp(0.5 * z) * e
    data.frame(x = x, x2 = x2, z = z, y = y)
  },
  fit = function(d, ...) frm(bf(y ~ gp(x) + gp(x2, k = 10), sigma ~ z),
                             data = d, ...),
  ref = list(
    # the reviewer's starts: each block's sd at 1 and its length scale
    # on a grid (dev/reviews/gpjoint-rv-hs.R ref_starts())
    starts = function(keys, p_fit) {
      th <- grep("^theta:", keys)
      out <- NULL
      for (r1 in c(0.1, 0.3, 1, 3, 8)) for (r2 in c(0.3, 3)) {
        p <- p_fit
        # theta layout: block 1 (exact) sd, ls; block 2 (approximate) sd, ls
        p[th] <- c(0, log(r1), 0, log(r2 * 0.3))
        out <- rbind(out, p)
      }
      out
    }
  )
)

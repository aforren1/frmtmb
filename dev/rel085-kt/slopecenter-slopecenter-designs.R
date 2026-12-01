# rel085 key-table copy (lane slopecenter) of dev/slopecenter-designs.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/reviews/slopetrig-review-designs.R -> dev/rel085-kt/slopecenter-slopetrig-review-designs.R
# ----- original script follows -----
# Lane slopecenter: the review's out-of-sample designs
# (dev/reviews/slopetrig-review-designs.R) plus the structures the
# centering decides per structure. Each entry: data(seed), form, family,
# ref(d) (an affine twin the model absorbs exactly) or NULL where no
# exact twin exists (then short is read against the best arm only).
source("dev/rel085-kt/slopecenter-slopetrig-review-designs.R")
designs$grby3 <- list(
  # dev/reviews/rel084-review-slopetrig.R design A, three unequal levels
  data = function(seed) {
    set.seed(8440 + seed)
    G <- 24
    g <- factor(rep(seq_len(G), times = rep(c(8, 12, 20), each = 8)))
    n <- length(g)
    h <- factor(c("a", "b", "c")[(as.integer(g) - 1) %/% 8 + 1])
    z <- rnorm(n)
    d <- data.frame(g = g, h = h, x = 1990 + 2 * z + as.integer(h))
    d$y <- 1 + rnorm(G, 0, 0.6)[g] + (0.4 + rnorm(G, 0, 0.4)[g]) * z +
      rnorm(n)
    d
  },
  form = y ~ 1 + (1 + x | gr(g, by = h)), family = gaussian(),
  ref = function(d) { d$x <- std(d$x); d })
designs$diag_year <- list(
  data = designs$cs_year$data,
  form = y ~ 1 + (1 + x || g), family = gaussian(), ref = NULL)
designs$cs3_year <- list(
  data = function(seed) {
    b <- base_g(seed)
    z2 <- rnorm(b$n)
    b2 <- rnorm(20, 0, 0.5)
    eta <- 0.5 + b$b0[b$g] + (0.3 + b$b1[b$g]) * b$z + b2[b$g] * z2
    data.frame(g = b$g, x1 = 2000 + 3 * b$z, x2 = z2, y = eta + rnorm(b$n))
  },
  form = y ~ 1 + cs(1 + x1 + x2 | g), family = gaussian(), ref = NULL)
designs$ust_year <- list(
  data = designs$cs_year$data,
  form = y ~ 1 + (1 + x | gr(g, dist = "student")), family = gaussian(),
  ref = function(d) { d$x <- std(d$x); d })
designs$year_x <- list(
  # item 5033's own design, a fixed effect on the same column
  data = designs$cs_year$data,
  form = y ~ x + (1 + x | g), family = gaussian(),
  ref = function(d) { d$x <- std(d$x); d })

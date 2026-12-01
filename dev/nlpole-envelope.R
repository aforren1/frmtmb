# Lane nlpole: the shape of the per-gap profile maxima of y ~ a / (x + b)
# (gaussian, a and sigma profiled out, exact), over every gap between
# adjacent walls -x_i. Pure R, no frmtmb. Prints, per design, the global
# gap, the maxima by gap rank around it, and the coarse-grid behavior.
#   Rscript dev/nlpole-envelope.R
prof1 <- function(x, y, b) {
  vapply(b, function(bb) {
    z <- 1 / (x + bb)
    a <- sum(y * z) / sum(z * z)
    rss <- sum((y - a * z)^2)
    n <- length(y)
    -n / 2 * (log(2 * pi * rss / n) + 1)
  }, 1)
}
gapmax <- function(x, y) {
  w <- sort(unique(-x))
  vapply(seq_len(length(w) - 1L), function(i) {
    o <- optimize(function(bb) prof1(x, y, bb), c(w[i], w[i + 1]),
                  maximum = TRUE, tol = 1e-10)
    o$objective
  }, 1)
}
show <- function(tag, x, y) {
  g <- gapmax(x, y)
  w <- sort(unique(-x))
  k <- which.max(g)
  # beyond the ends
  lo <- optimize(function(bb) prof1(x, y, bb), c(w[1] - 100 * diff(range(w)),
                 w[1]), maximum = TRUE)$objective
  hi <- optimize(function(bb) prof1(x, y, bb), c(w[length(w)],
                 w[length(w)] + 100 * diff(range(w))), maximum = TRUE)$objective
  cat(sprintf("%s | gaps %d | best gap %d at b %.4f ll %.3f | ends %.3f %.3f\n",
              tag, length(g), k, (w[k] + w[k + 1]) / 2, g[k], lo, hi))
  nb <- max(1, k - 6):min(length(g), k + 6)
  cat("   near:", paste(sprintf("%d:%.0f", nb - k, g[nb]), collapse = " "), "\n")
  q <- round(seq(1, length(g), length.out = 17))
  cat("   coarse:", paste(sprintf("%.0f", g[q]), collapse = " "), "\n")
  # rank of gaps by value: how many gaps beat the better end
  cat(sprintf("   gaps above max(ends): %d of %d\n", sum(g > max(lo, hi)),
              length(g)))
}
for (s in 1:3) {
  set.seed(s)
  x <- runif(400, 0, 4)
  show(paste("dense", s), x, 1 / (x - 2) + rnorm(400, 0, 0.2))
}
pole <- 1.3
for (s in 1:4) {
  set.seed(930 + s)
  x <- runif(400, 0, 3)
  x <- x[abs(x - pole) > 0.5][1:50]
  show(paste("loose", s), x, 0.2 / (x - pole) + rnorm(50, 0, 1.5))
}
for (s in 1:2) {
  set.seed(s)
  x <- runif(400, 0, 4)
  show(paste("nopole", s), x, 1 / (x + 0.5) + rnorm(400, 0, 0.2))
}

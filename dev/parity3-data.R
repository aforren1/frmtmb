# Lane parity3: the data the brms and frmtmb arms of the ranef()/coef()
# comparison share. Base R only, so both arms source it.
parity3_data <- function() {
  set.seed(20261122)
  n <- 200
  g <- factor(rep(sprintf("g%02d", 1:20), each = n / 20))
  h <- factor(rep(c("a", "b"), n / 2))
  x <- rnorm(n)
  z <- rnorm(n)
  u <- rnorm(20, 0, 0.8)[g]
  v <- rnorm(20, 0, 0.3)[g]
  w <- rnorm(40, 0, 0.5)[interaction(g, h)]
  y <- 1 + 0.5 * x + u + w + rnorm(n, 0, exp(-0.2 + 0.3 * z + v))
  lat <- 0.8 * x + u + rlogis(n)
  ord <- cut(lat, c(-Inf, -1, 0.5, 2, Inf), labels = FALSE)
  data.frame(y = y, x = x, z = z, g = g, h = h,
             ord = factor(ord, ordered = TRUE))
}

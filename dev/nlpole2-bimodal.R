# Lane nlpole2: search for a gap whose profile log-likelihood in b of
# a / (x + b) has two interior local maxima (a case for nl_wall_rises()
# dropping a run short of a higher interior maximum). Base R only.
prof_z <- function(z, y) {
  a <- sum(y * z) / sum(z * z)
  rss <- sum((y - a * z)^2)
  n <- length(y)
  -n / 2 * (log(2 * pi * rss / n) + 1)
}
for (cfg in list(c(1.9, 2.1, 1, 1), c(1.8, 2.2, 1, 1), c(1.85, 2.15, 1, -1),
                 c(1.8, 2.2, 1, -1), c(1.75, 2.25, 1, 1.5))) {
  for (s in 1:3) {
    set.seed(s)
    x <- runif(400, 0, 4)
    x <- x[abs(x - 2) > 0.3]
    y <- cfg[3] / (x - cfg[1]) + cfg[4] / (x - cfg[2]) + rnorm(length(x), 0, 0.2)
    b <- seq(-max(x[x < 2]) - 1e-4, -min(x[x > 2]) + 1e-4, length.out = 4001)
    b <- b[b < -max(x[x < 2]) & b > -min(x[x > 2])]
    p <- vapply(b, function(bb) prof_z(1 / (x + bb), y), 0)
    k <- which(diff(sign(diff(p))) < 0) + 1
    cat(sprintf("cfg %s seed %d | gap (%.4f, %.4f) | local maxima at %s | values %s\n",
                paste(cfg, collapse = ","), s, min(b), max(b),
                paste(sprintf("%.4f", b[k]), collapse = " "),
                paste(sprintf("%.3f", p[k]), collapse = " ")))
  }
}

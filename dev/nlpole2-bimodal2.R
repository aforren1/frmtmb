# Lane nlpole2: configurations of two opposite poles in one hole of x
# where the profile of a / (x + b) in b has two interior maxima and the
# ascent from the gap's midpoint reaches the lower. Base R only.
prof_z <- function(z, y) {
  a <- sum(y * z) / sum(z * z)
  rss <- sum((y - a * z)^2)
  n <- length(y)
  -n / 2 * (log(2 * pi * rss / n) + 1)
}
for (p1 in c(1.75, 1.8, 1.85, 1.9)) for (p2 in c(2.0, 2.05, 2.1, 2.15, 2.2, 2.25)) {
  for (amp in c(-0.5, -1, -2)) for (s in 1:2) {
    set.seed(s)
    x <- runif(400, 0, 4)
    x <- x[abs(x - 2) > 0.3]
    y <- 1 / (x - p1) + amp / (x - p2) + rnorm(length(x), 0, 0.2)
    lo <- -min(x[x > 2]); hi <- -max(x[x < 2])
    b <- seq(lo, hi, length.out = 2002)[-c(1, 2002)]
    p <- vapply(b, function(bb) prof_z(1 / (x + bb), y), 0)
    k <- which(diff(sign(diff(p))) < 0) + 1
    if (length(k) < 2) next
    mid <- (lo + hi) / 2
    o <- optimize(function(bb) prof_z(1 / (x + bb), y),
                  c(b[max(1, which.min(abs(b - mid)) - 50)],
                    b[min(length(b), which.min(abs(b - mid)) + 50)]),
                  maximum = TRUE)
    # steepest ascent from mid on the grid
    i <- which.min(abs(b - mid))
    repeat {
      j <- if (i > 1 && p[i - 1] > p[i]) i - 1 else
        if (i < length(p) && p[i + 1] > p[i]) i + 1 else i
      if (j == i) break
      i <- j
    }
    best <- k[which.max(p[k])]
    if (i != best) {
      cat(sprintf("p1 %.2f p2 %.2f amp %.1f seed %d | maxima %s values %s | ascent from mid %.4f ends %.4f (%.3f) best %.4f (%.3f)\n",
                  p1, p2, amp, s, paste(sprintf("%.4f", b[k]), collapse = " "),
                  paste(sprintf("%.2f", p[k]), collapse = " "), mid, b[i], p[i],
                  b[best], p[best]))
    }
  }
}
cat("DONE\n")

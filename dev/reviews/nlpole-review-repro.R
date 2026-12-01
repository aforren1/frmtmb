# Review of lane nlpole: 5189 (dense pole) and 5199 (pole 0.003 below a
# row above a hole), own data code and own reference maximum.
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-repro.R
source("dev/reviews/nlpole-review-common.R")
form <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
# profile log-likelihood in b (a and sigma in closed form)
prof <- function(x, y, b) {
  z <- 1 / (x + b)
  a <- sum(y * z) / sum(z^2)
  n <- length(y)
  -n / 2 * (log(2 * pi * sum((y - a * z)^2) / n) + 1)
}
ref <- function(x, y) {
  w <- sort(-x)
  iv <- rbind(cbind(w[-length(w)], w[-1]), c(w[1] - 100, w[1]),
              c(w[length(w)], w[length(w)] + 100))
  best <- c(-Inf, NA)
  for (i in seq_len(nrow(iv))) {
    if (iv[i, 2] - iv[i, 1] <= 0) next
    o <- optimize(function(b) prof(x, y, b), iv[i, ], maximum = TRUE,
                  tol = 1e-13)
    if (o$objective > best[1]) best <- c(o$objective, o$maximum)
  }
  best
}
go <- function(tag, d) {
  g <- ref(d$x, d$y)
  t0 <- proc.time()[[3]]
  r <- tt(frm(form, data = d))
  el <- proc.time()[[3]] - t0
  desc(sprintf("%s ref %.4f at b %.5f short %.4f t %.2f", tag, g[1], g[2],
               g[1] - ll(r), el), r)
  if (!iserr(r)) {
    cat("   opt message:", r$opt$message, "| iterations",
        r$opt$iterations %||% NA, "\n")
  }
}
for (s in 1:3) {
  set.seed(s)
  x <- runif(400, 0, 4)
  go(paste("DENSE", s), data.frame(x = x, y = 1 / (x - 2) +
                                     rnorm(400, 0, 0.2)))
}
for (s in 1:3) {
  set.seed(s)
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  p <- min(x[x > 2]) - 0.003
  set.seed(s + 700)
  go(sprintf("NEAR %d pole %.5f", s, p),
     data.frame(x = x, y = 1 / (x - p) + rnorm(length(x), 0, 0.2)))
}
cat("DONE\n")

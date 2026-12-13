# Reviewer (d089 dcorpus): an item closed by a decision to document, not
# by a fix, where the backlog says the default still stops short in
# silence: lane nlpole's loose design (dev/nlpole-loose.R at c5198119),
# y ~ a / (x + b), n 50, 0.2 / (x - 1.3) + N(0, 1.5), seeds 1 to 12.
# Per seed: frm()'s log-likelihood, its warning and message classes, and
# the exact profile maximum (a and sigma out, b optimized in every gap).
#   Rscript dev/dcorpus-rev-loose.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
prof1 <- function(x, y, b) vapply(b, function(bb) {
  z <- 1 / (x + bb); a <- sum(y * z) / sum(z * z)
  rss <- sum((y - a * z)^2); n <- length(y)
  -n / 2 * (log(2 * pi * rss / n) + 1)
}, 0)
glob1 <- function(x, y) {
  w <- sort(unique(-x)); r <- diff(range(w)); best <- -Inf
  iv <- rbind(cbind(w[-length(w)], w[-1L]),
              c(w[1] - 1e3 * r, w[1]), c(w[length(w)], w[length(w)] + 1e3 * r))
  for (i in seq_len(nrow(iv))) {
    o <- optimize(function(bb) prof1(x, y, bb), iv[i, ], maximum = TRUE,
                  tol = 1e-12)
    best <- max(best, o$objective)
  }
  best
}
n_short <- 0; n_silent <- 0
for (s in 1:12) {
  set.seed(930 + s)
  x <- runif(400, 0, 3)
  x <- x[abs(x - 1.3) > 0.5][1:50]
  d <- data.frame(x = x, y = 0.2 / (x - 1.3) + rnorm(50, 0, 1.5))
  cap <- fc_capture(frm(bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE), data = d))
  ll <- if (inherits(cap$value, "error")) NA else as.numeric(logLik(cap$value))
  g <- glob1(d$x, d$y)
  sh <- g - ll
  if (is.finite(sh) && sh > 1e-3) {
    n_short <- n_short + 1
    if (!length(cap$wcls)) n_silent <- n_silent + 1
  }
  cat(sprintf("loose seed %2d frm %.6f profile max %.6f short %.4f | warnings %s | messages %s\n",
              s, ll, g, sh, paste(unique(cap$wcls), collapse = ";"),
              paste(unique(cap$mcls), collapse = ";")))
}
cat(sprintf("LOOSE: short (> 1e-3) %d of 12, of them with no warning %d\n",
            n_short, n_silent))

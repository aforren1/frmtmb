# Lane nlpole: a screen for a pole between adjacent rows, read from the
# response alone. Rows are taken in the order of their walls (here x, for
# a / (x + b)); rows with one wall are one group, with the mean response.
# A pole between two adjacent groups sends the body to its extremes on
# both sides, so the response jumps there. The statistic of the gap
# between groups k and k + 1 is |ybar_{k+1} - ybar_k| over the running
# median of the 41 jumps around it (or the median of all, 41 or fewer);
# the screen fires where it exceeds log2(1000 m), m jumps, as
# nl_pole_holes() does for gaps of x. Pure R, no frmtmb.
#   Rscript dev/nlpole-jump.R
win <- 20L; odds <- 1000
jumps <- function(x, y) {
  w <- -x
  o <- order(w)
  w <- w[o]; y <- y[o]
  g <- cumsum(c(TRUE, diff(w) > 1e-9 * (w[length(w)] - w[1L])))
  yb <- as.numeric(tapply(y, g, mean))
  wb <- as.numeric(tapply(w, g, `[`, 1L))
  d <- abs(diff(yb))
  m <- length(d)
  if (m < 2L) return(NULL)
  k <- 2L * win + 1L
  loc <- if (m <= k) rep(stats::median(d), m) else
    stats::runmed(d, k, endrule = "constant")
  q <- ifelse(loc > 0, d / loc, 0)
  list(q = q, lo = wb[-length(wb)], hi = wb[-1L], thr = log2(odds * m))
}
# the true pole's gap: the gap of walls that holds -pole
fire <- function(x, y, pole = NULL, top = 2L) {
  j <- jumps(x, y)
  hit <- which(j$q > j$thr)
  hit <- hit[order(-j$q[hit], hit)][seq_len(min(length(hit), top))]
  got <- if (is.null(pole)) NA else
    any(j$lo[hit] < -pole & j$hi[hit] > -pole)
  c(n = length(which(j$q > j$thr)), got = got,
    qmax = max(j$q), thr = j$thr)
}
rep_design <- function(tag, reps, gen, pole = NULL) {
  r <- t(vapply(seq_len(reps), function(s) {
    set.seed(s)
    d <- gen()
    fire(d$x, d$y, pole)
  }, c(n = 0, got = 0, qmax = 0, thr = 0)))
  cat(sprintf("%-34s reps %4d | any %.3f mean %.2f max %d | found %s | qmax med %.1f thr %.1f\n",
              tag, reps, mean(r[, "n"] > 0), mean(r[, "n"]), max(r[, "n"]),
              if (is.null(pole)) "-" else sprintf("%.3f", mean(r[, "got"])),
              median(r[, "qmax"]), median(r[, "thr"])))
}
set.seed(1)
cat("POLE designs (found: the pole's gap among the 2 started)\n")
for (n in c(50, 100, 400, 4000)) for (s in c(0.2, 1)) {
  rep_design(sprintf("dense a/(x-2) n %d sd %.1f", n, s), 200, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = 1 / (x - 2) + rnorm(n, 0, s))
  }, pole = 2)
}
for (n in c(100, 400)) {
  rep_design(sprintf("dense t3 n %d", n), 200, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = 1 / (x - 2) + 0.2 * rt(n, 3))
  }, pole = 2)
  rep_design(sprintf("dense poisson 0.05/(x-2) n %d", n), 200, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = rpois(n, pmin(exp(0.05 / (x - 2)), 1e8)))
  }, pole = 2)
}
rep_design("loose 0.2/(x-1.3) sd 1.5 n 50", 200, function() {
  x <- runif(400, 0, 3)
  x <- x[abs(x - 1.3) > 0.5][1:50]
  data.frame(x = x, y = 0.2 / (x - 1.3) + rnorm(50, 0, 1.5))
}, pole = 1.3)
rep_design("near-row pole (band x, 5199)", 200, function() {
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  p <- min(x[x > 2]) - 0.003
  data.frame(x = x, y = 1 / (x - p) + rnorm(length(x), 0, 0.2))
}, pole = NULL)
cat("NO-POLE designs (every start is a false start)\n")
for (n in c(20, 50, 100, 400, 1000, 10000)) {
  reps <- if (n >= 10000) 50 else 400
  rep_design(sprintf("a/(x+0.5) sd 0.2 n %d", n), reps, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = 1 / (x + 0.5) + rnorm(n, 0, 0.2))
  })
  rep_design(sprintf("MM 2x/(0.5+x) sd 0.2 n %d", n), reps, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = 2 * x / (0.5 + x) + rnorm(n, 0, 0.2))
  })
  rep_design(sprintf("t3 noise n %d", n), reps, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = 1 / (x + 0.5) + 0.2 * rt(n, 3))
  })
  rep_design(sprintf("cauchy noise n %d", n), reps, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = 1 / (x + 0.5) + 0.2 * rcauchy(n))
  })
  rep_design(sprintf("exp growth sd 1 n %d", n), reps, function() {
    x <- runif(n, 0, 6)
    data.frame(x = x, y = exp(x) + rnorm(n, 0, 1))
  })
  rep_design(sprintf("poisson MM n %d", n), reps, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = rpois(n, 20 * x / (0.5 + x)))
  })
  rep_design(sprintf("bernoulli n %d", n), reps, function() {
    x <- runif(n, 0, 4)
    data.frame(x = x, y = rbinom(n, 1, plogis(x - 2)))
  })
  rep_design(sprintf("lnorm x sdlog 1 n %d", n), reps, function() {
    x <- rlnorm(n, 0, 1)
    data.frame(x = x, y = 2 * x / (0.5 + x) + rnorm(n, 0, 0.2))
  })
}
rep_design("replicates 5 doses x 8", 400, function() {
  x <- rep(c(0.1, 0.3, 1, 3, 10), each = 8)
  data.frame(x = x, y = 2 * x / (0.5 + x) + rnorm(40, 0, 0.2))
})
rep_design("jittered 60 x 3 +-0.01", 400, function() {
  x <- rep(1:60, each = 3) + runif(180, -0.01, 0.01)
  data.frame(x = x, y = 5 / (x + 0.5) + rnorm(180, 0, 0.2))
})
rep_design("visits 10 x 40 jit 0.2 no pole", 400, function() {
  x <- rep(1:10, each = 40) + runif(400, -0.2, 0.2)
  data.frame(x = x, y = 5 / (x + 0.5) + rnorm(400, 0, 0.2))
})
rep_design("step at 2 (no pole) sd 0.2 n 400", 400, function() {
  x <- runif(400, 0, 4)
  data.frame(x = x, y = 3 * (x > 2) + rnorm(400, 0, 0.2))
})

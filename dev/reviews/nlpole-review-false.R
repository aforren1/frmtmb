# Review of lane nlpole: designs where the jump trigger can fire with no
# pole in the data's model, before and after.
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-false.R [secs]
args <- commandArgs(trailingOnly = TRUE)
secs <- if (length(args)) strsplit(args[1], ",")[[1]] else
  c("outlier", "t2", "step", "counts", "binom", "logis")
source("dev/reviews/nlpole-review-common.R")
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
# exact profile of y ~ c + a / (x + b) + N(0, s) in b (c, a, s out)
prof_cab <- function(x, y, b) {
  vapply(b, function(bb) {
    X <- cbind(1, 1 / (x + bb))
    rss <- sum(qr.resid(qr(X), y)^2)
    n <- length(y)
    -n / 2 * (log(2 * pi * rss / n) + 1)
  }, 1)
}
ref_cab <- function(x, y) {
  w <- sort(unique(-x))
  iv <- rbind(cbind(w[-length(w)], w[-1]), c(w[1] - 100, w[1]),
              c(w[length(w)], w[length(w)] + 100))
  best <- c(-Inf, NA)
  for (i in seq_len(nrow(iv))) {
    o <- optimize(function(b) prof_cab(x, y, b), iv[i, ], maximum = TRUE,
                  tol = 1e-14)
    if (o$objective > best[1]) best <- c(o$objective, o$maximum)
  }
  best
}
if ("outlier" %in% secs) {
  # smooth hyperbola, pole at x = -0.5 (outside the data), one gross
  # outlier (a data-entry error) at the median row
  for (s in 1:4) {
    set.seed(100 + s)
    x <- runif(400, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
    k <- order(x)[200]
    y[k] <- y[k] + c(8, 8, 4, 15)[s]
    d <- data.frame(x = x, y = y)
    r <- tt(frm(f_cab, data = d))
    g <- ref_cab(x, y)
    desc(sprintf("OUTLIER %d bump %g | x_k %.6f | ref %.4f at b %.7f",
                 s, c(8, 8, 4, 15)[s], x[k], g[1], g[2]), r)
    if (!iserr(r)) {
      b <- r$estimates$beta[3]
      cat(sprintf("   end b %.9f wall -x_k %.9f dist %.3g | opt %s\n",
                  b, -x[k], b + x[k], r$opt$message))
      # the exact profile from the end toward the outlier's wall
      fr <- c(0, 0.5, 0.9, 0.99, 0.999, 1 - 1e-6, 1 - 1e-9)
      pv <- prof_cab(x, y, b + fr * (-x[k] - b))
      cat("   profile toward wall:", sprintf("%.4f", pv), "\n")
      for (m in attr(r, "mt")) cat("   MSG:", substr(m, 1, 400), "\n")
    }
  }
}
if ("t2" %in% secs) {
  # no pole in the span, heavy tails (t with 2 df), gaussian family
  for (s in 1:6) {
    set.seed(200 + s)
    x <- runif(2000, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + 0.2 * rt(2000, 2)
    d <- data.frame(x = x, y = y)
    r <- tt(frm(f_cab, data = d))
    g <- ref_cab(x, y)
    desc(sprintf("T2 cab %d | ref %.4f at b %.6f", s, g[1], g[2]), r)
    r <- tt(frm(f_ab, data = transform(d, y = y - 2)))
    desc(sprintf("T2 ab %d", s), r)
  }
}
if ("step" %in% secs) {
  for (s in 1:4) {
    set.seed(300 + s)
    x <- runif(400, 0, 4)
    y <- 1 + 2 * (x > 2) + rnorm(400, 0, 0.2)
    d <- data.frame(x = x, y = y)
    r <- tt(frm(f_cab, data = d))
    g <- ref_cab(x, y)
    desc(sprintf("STEP cab %d | ref %.4f at b %.6f", s, g[1], g[2]), r)
    r <- tt(frm(f_ab, data = d))
    desc(sprintf("STEP ab %d", s), r)
  }
}
if ("counts" %in% secs) {
  # negative binomial counts with many zeros, Michaelis-Menten mean,
  # poisson identity link and negbinomial log link
  f_mm <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
  f_mml <- bf(y ~ log(Vm * x / (K + x)), Vm + K ~ 1, nl = TRUE)
  for (s in 1:4) {
    set.seed(400 + s)
    x <- runif(400, 0.1, 4)
    mu <- 10 * x / (1 + x)
    y <- rnbinom(400, size = 0.3, mu = mu)
    d <- data.frame(x = x, y = y)
    r <- tt(frm(f_mm, data = d, family = poisson(link = "identity")))
    desc(sprintf("COUNT pois-id %d zeros %d max %d", s, sum(y == 0),
                 max(y)), r)
    r <- tt(frm(f_mml, data = d, family = negbinomial()))
    desc(sprintf("COUNT nb-log %d", s), r)
  }
}
if ("binom" %in% secs) {
  # binomial, varied trials (1 to 40), smooth logit with the pole outside
  f_bl <- bf(y | trials(n) ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
  for (s in 1:4) {
    set.seed(500 + s)
    x <- runif(300, 0, 4)
    n <- sample(c(1, 1, 2, 40), 300, replace = TRUE)
    p <- plogis(-1 + 1 / (x + 0.5))
    d <- data.frame(x = x, n = n, y = rbinom(300, n, p))
    r <- tt(frm(f_bl, data = d, family = binomial()))
    desc(sprintf("BINOM %d", s), r)
  }
}
if ("logis" %in% secs) {
  # a steep logistic written with an affine denominator in a coefficient:
  # top / (1 + exp(-k * (x - x0))) has none; top / (h + exp(-k * (x -
  # 2))) is affine in h, with walls -exp(-k (x - 2)) < 0
  f_lg <- bf(y ~ top / (h + exp(-k * (x - 2))), top + h + k ~ 1,
             nl = TRUE)
  for (s in 1:4) {
    set.seed(600 + s)
    x <- runif(400, 0, 4)
    y <- 3 / (1 + exp(-25 * (x - 2))) + rnorm(400, 0, 0.2)
    d <- data.frame(x = x, y = y)
    r <- tt(frm(f_lg, data = d,
                start = list(beta = c(3, 1, 10))))
    desc(sprintf("LOGIS %d", s), r)
  }
}
cat("DONE\n")

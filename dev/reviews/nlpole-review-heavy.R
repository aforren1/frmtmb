# Review of lane nlpole: y ~ c + a / (x + b), gaussian family, a pole
# outside the data (x = -0.5) and heavy-tailed noise. How often does the
# fit move to a pole that carries one row? REF is the exact profile
# maximum over every gap; ONE says whether the pole term at the row next
# to the pole is more than 100 times its value at the next row (the fit
# spends the pole on one row).
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-heavy.R
source("dev/reviews/nlpole-review-common.R")
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
prof_cab <- function(x, y, b) {
  X <- cbind(1, 1 / (x + b))
  rss <- sum(qr.resid(qr(X), y)^2)
  n <- length(y)
  -n / 2 * (log(2 * pi * rss / n) + 1)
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
designs <- list(t3n400 = list(n = 400, df = 3),
                t2n1000 = list(n = 1000, df = 2))
for (nm in names(designs)) {
  dz <- designs[[nm]]
  for (s in 1:20) {
    set.seed(2000 + s)
    x <- runif(dz$n, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + 0.2 * rt(dz$n, dz$df)
    d <- data.frame(x = x, y = y)
    g <- ref_cab(x, y)
    r <- tt(frm(f_cab, data = d))
    if (iserr(r)) { cat("HV", nm, s, "ERROR", r$msg, "\n"); next }
    b <- r$estimates$beta
    pt <- abs(b[2] / (x + b[3]))
    o <- sort(pt, decreasing = TRUE)
    one <- o[1] > 100 * o[2]
    refone <- {
      z <- abs(1 / (x + g[2])); oo <- sort(z, decreasing = TRUE)
      oo[1] > 100 * oo[2]
    }
    cat(sprintf(paste0("HV %s %d | ll %.6f ref %.6f short %.4f | c %.4f a",
                       " %.3g b %.6f | ONE %s refONE %s | code %s | w %s",
                       " m %s\n"),
                nm, s, ll(r), g[1], g[1] - ll(r), b[1], b[2], b[3], one,
                refone, r$opt$convergence, cls(r, "w"), cls(r, "m")))
  }
}
cat("DONE\n")

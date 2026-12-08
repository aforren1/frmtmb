# Reviewer of lane nlpole2: four poles, seeds 3 to 5, eleven roundings of
# the response each: the default fit's value, code and conditions.
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
poles <- c(0.4, 1.4, 2.6, 3.6)
f <- bf(y ~ a / ((x + b) * (x + c) * (x + e) * (x + f)), a + b + c + e + f ~ 1, nl = TRUE)
for (s in c(4, 3, 5)) {
  set.seed(s)
  x <- runif(500, 0, 4)
  for (p in poles) x <- x[abs(x - p) > 0.2]
  yt <- 1 / Reduce(`*`, lapply(poles, function(p) x - p))
  y0 <- yt + rnorm(length(x), 0, 0.2)
  for (k in 0:10) {
    d <- data.frame(x = x, y = y0 * (1 + 2e-15 * k))
    q <- tt(frm(f, data = d))
    cat(sprintf("P4ULP seed %d k %2d | ll %.6f code %s | warn %s msg %s\n", s, k, llv(q),
                if (iserr(q)) "ERR" else q$opt$convergence, wsum(q), msum(q)))
    flush.console()
  }
}
cat("DONE\n")

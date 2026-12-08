# Lane nlpole2: the two-outlying-rows case of test-fit-restart.R under the
# chained escape: conditions, estimates and logLik per seed
source("dev/nlpole2-common.R")
cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
for (seed in c(7001, 7005)) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
  k <- order(x)[200:201]
  y[k] <- y[k] + 8
  r <- tt(frm(cab, data = data.frame(x = x, y = y)))
  cat(sprintf("SEED %d rows %s | ll %.6f beta %s\n", seed,
              paste(k, collapse = " "), llv(r),
              paste(sprintf("%.6g", r$estimates$beta), collapse = " ")))
  for (m in attr(r, "m")) cat("  MSG", m, "\n")
  for (w in attr(r, "w")) cat("  WARN", w, "\n")
}

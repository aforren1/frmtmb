# Review of lane nlpole: the dense fits that end at code 1. What frm()
# says, and what the same point says when fitted from a start there.
source("dev/reviews/nlpole-review-common.R")
form <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
for (s in c(1, 2, 4, 5)) {
  set.seed(s)
  x <- runif(400, 0, 4)
  d <- data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2))
  r <- tt(frm(form, data = d))
  desc(paste("DENSE", s, "default"), r)
  cat("   opt:", r$opt$message, "| conv_classes:",
      paste(r$cache$conv_classes, collapse = ","), "\n")
  for (m in attr(r, "mt")) cat("   MSG:", m, "\n")
  st <- list(a = r$estimates$beta[1], b = r$estimates$beta[2])
  r2 <- tt(frm(form, data = d, start = list(beta = r$estimates$beta)))
  desc(paste("DENSE", s, "start at end"), r2)
  cat("   opt:", r2$opt$message, "\n")
  for (m in attr(r2, "mt")) cat("   MSG:", m, "\n")
  for (m in attr(r2, "wt")) cat("   WARN:", m, "\n")
}
cat("DONE\n")

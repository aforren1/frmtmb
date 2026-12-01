# Lane nlpole, fix round 1: the text of the carried warning on the
# review's outlier design, seed 1 (row moved by 8, 40 noise sd).
source("dev/nlpole-common.R")
set.seed(101)
x <- runif(400, 0, 4)
y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
k <- order(x)[200]
y[k] <- y[k] + 8
r <- tt(frm(bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE),
            data = data.frame(x = x, y = y)))
cat("moved row:", k, "\n")
for (w in attr(r, "w")) cat("WARN", w, "\n")

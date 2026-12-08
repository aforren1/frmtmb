# Lane nlpole2: the messages of a chained escape (two poles, seed 1), of
# the exp(b) body (seed 1, hole 0.3) and of the ridge fit (past, seed 9001)
source("dev/nlpole2-common.R")
show <- function(r) {
  for (m in attr(r, "m")) cat("MSG", m, "\n")
  for (w in attr(r, "w")) cat("WARN", w, "\n")
}
set.seed(1)
x <- runif(400, 0, 4)
x <- x[abs(x - 1) > 0.25 & abs(x - 3) > 0.25]
d <- data.frame(x = x, y = 1 / ((x - 1) * (x - 3)) + rnorm(length(x), 0, 0.2))
show(tt(frm(bf(y ~ a / ((x + b) * (x + c)), a + b + c ~ 1, nl = TRUE),
            data = d)))
set.seed(1)
x <- runif(400, 0.05, 4)
x <- x[abs(x - 2) > 0.3]
d <- data.frame(x = x, y = 1 / (2 - x) + rnorm(length(x), 0, 0.2))
show(tt(frm(bf(y ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE), data = d)))
set.seed(9001)
xp <- runif(200, 0.1, 5)
d <- data.frame(xp = xp, nt = 10L)
d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
show(tt(frm(bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE),
            family = binomial(), data = d)))

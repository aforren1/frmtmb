# Lane nlpole2: where the "NaNs produced" warnings of logb dense seed 2 come from
source("dev/nlpole2-common.R")
set.seed(as.integer(commandArgs(TRUE)[1]))
x <- runif(400, -1, 2)
d <- data.frame(x = x, y = 1 / (log(2) - x) + rnorm(length(x), 0, 0.2))
fe <- bf(y ~ a / (log(b) - x), a + b ~ 1, nl = TRUE)
n <- 0
r <- withCallingHandlers(frm(fe, data = d), warning = function(w) {
  n <<- n + 1
  if (n <= 2) {
    cat("WARNING", conditionMessage(w), "\n")
    cs <- sys.calls()
    for (k in seq_along(cs)) cat(k, substr(paste(deparse(cs[[k]])[1], collapse = ""), 1, 110), "\n")
  }
  invokeRestart("muffleWarning")
})
cat("n warnings", n, "\n")

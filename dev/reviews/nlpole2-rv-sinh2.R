# Reviewer of lane nlpole2: the sinh rows with the escape's ridge gate
# forced open (nl_escape_ridge() answers TRUE) in this process only: does
# the far start then reach the maximum?
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
suppressMessages(trace("nl_escape_ridge", where = ns, print = FALSE,
                       tracer = quote(env$on <- TRUE)))
ctl <- frmtmb_control(nl_starts = FALSE)
f <- bf(y ~ a / (sinh(b) - x), a + b ~ 1, nl = TRUE)
for (s in 1:5) {
  set.seed(s)
  n <- 200
  d <- data.frame(x = runif(n, 0.1, 5))
  d$y <- 1 / (6 - d$x) + rnorm(n, 0, 0.05)
  q <- tt(frm(f, data = d))
  ref <- tt(frm(f, data = d, control = ctl, start = list(beta = c(1, asinh(6)))))
  cat(sprintf("FORCED sinh s%d | ll %.6f code %s b %.5g warn %s msg %s | ref %.6f | short %.3f\n",
              s, llv(q), q$opt$convergence, q$estimates$beta[2], wsum(q), msum(q),
              llv(ref), llv(ref) - llv(q)))
}
cat("DONE\n")

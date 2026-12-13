# Scratch (lane dcorpus, helper a): the cumulative power case's profile in
# b on the hand-written likelihood, with the body as exp(lc) (xp / xp_0)^b
# (a > 0 branch) so that a large negative b stays representable.
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("d-nl-cumpow-s22")[[1]]
d <- cs$data(cs$seed)
y <- as.integer(d$y); K <- nlevels(d$y)
x0 <- sort(d$xp)[4]
cat("smallest xp:", head(sort(d$xp), 6), "\n")
cat("their y:", y[order(d$xp)][1:6], "\n")
nllb <- function(q, b) {
  th <- c(-Inf, q[2] + c(0, cumsum(exp(q[3:K]))), Inf)
  eta <- exp(q[1] + b * log(d$xp / x0))
  pr <- plogis(th[y + 1] - eta) - plogis(th[y] - eta)
  if (any(!is.finite(pr)) || any(pr <= 0)) return(1e10)
  -sum(log(pr))
}
set.seed(2)
for (b in c(-10, -20, -30, -35, -40, -45, -50, -60, -80, -160, -320, -1000)) {
  best <- Inf; bq <- NULL
  for (i in 1:40) {
    q0 <- c(runif(1, -12, 4), runif(1, -2, 2), runif(K - 2, -2, 1))
    o <- nlminb(q0, nllb, b = b)
    if (o$objective < best) { best <- o$objective; bq <- o$par }
  }
  cat(sprintf("b %6g  nll %.7f  lc %.4f\n", b, best, bq[1]))
}
# the limit b to -Inf: the three rows below x0 at eta +Inf, x0's row at
# eta exp(lc), the rest at eta 0
nlll <- function(q) {
  th <- c(-Inf, q[2] + c(0, cumsum(exp(q[3:K]))), Inf)
  eta <- ifelse(d$xp == x0, exp(q[1]), 0)
  keep <- d$xp >= x0
  pr <- (plogis(th[y + 1] - eta) - plogis(th[y] - eta))[keep]
  if (any(!is.finite(pr)) || any(pr <= 0)) return(1e10)
  -sum(log(pr))
}
best <- Inf
for (i in 1:40) {
  q0 <- c(runif(1, -12, 4), runif(1, -2, 2), runif(K - 2, -2, 1))
  best <- min(best, nlminb(q0, nlll)$objective)
}
cat(sprintf("limit nll %.7f\n", best))

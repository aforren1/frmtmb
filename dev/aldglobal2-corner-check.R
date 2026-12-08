# Lane aldglobal2: check the prototype's corner value on E seed 3 at
# (a, b) = (-215.25, -222) against the limit computed by brute force (the
# lower hull edge that minimizes sum p_i r_i with every r_i >= 0).
lib_arg <- "lane"
source("dev/aldglobal2-common.R")
source("dev/aldglobal2-qsearch.R")
d <- make_E(3)
X <- cbind(1, d$x)
lam <- (d$z - min(d$z)) / diff(range(d$z))
st <- qs_state(X, d$y, rep(1, 200), lam, c(1, 0.5))
for (ab in list(c(-215.25, -222), c(-20, -26.75), c(-10, -16.75))) {
  pv <- qs_prof(st, ab[1], ab[2])
  eta <- (1 - lam) * ab[1] + lam * ab[2]
  lw <- eta - max(eta)
  best <- Inf
  n <- 200
  for (i in 1:(n - 1)) for (j in (i + 1):n) {
    if (d$x[i] == d$x[j]) next
    sl <- (d$y[j] - d$y[i]) / (d$x[j] - d$x[i])
    ic <- d$y[i] - sl * d$x[i]
    r <- d$y - ic - sl * d$x
    if (min(r) < -1e-9) next
    v <- sum(exp(lw) * pmax(r, 0))
    if (v < best) best <- v
  }
  L <- sum(qs_h(eta)) - 200 * (log(best) + max(eta) - log(200)) - 200
  cat(sprintf("a %.2f b %.2f proto %.6f brute-limit %.6f S %.4e\n", ab[1],
              ab[2], pv$value %||% NA, L, pv$S %||% NA))
}

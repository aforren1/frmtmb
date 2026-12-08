# Smoke test of the new COM-Poisson sums, sourced over the base build.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
library(RTMB)
env <- new.env(parent = asNamespace("frmtmb"))
sys.source(file.path(compoisk_wt, "R/families-compois.R"), env)
# long double-precision reference: logZ and moments by brute force
ref <- function(mu, nu, N) {
  j <- 0:N
  lw <- nu * (j * log(mu) - lgamma(j + 1))
  m <- max(lw)
  w <- exp(lw - m)
  s <- sum(w)
  p <- w / s
  E <- sum(p * j)
  t2 <- -lgamma(j + 1)
  E2 <- sum(p * t2)
  V <- sum(p * (j - E)^2)
  C <- sum(p * (j - E) * (t2 - E2))
  c(logZ = m + log(s), E = E, E2 = E2, V = V, C = C)
}
cases <- rbind(c(3, 2), c(3, 0.3), c(0.5, 0.3), c(20, 3), c(100.5, 50),
               c(150, 3), c(700, 0.3), c(1, 0.01), c(3000, 0.05))
for (i in seq_len(nrow(cases))) {
  mu <- cases[i, 1]; nu <- cases[i, 2]
  N <- ceiling(mu + 80 * sqrt((mu + 1) / nu) + 2000)
  if (nu < 0.05) N <- 2e5
  r <- ref(mu, nu, N)
  t0 <- proc.time()[[3]]
  s <- env$cmp_sums(nu * log(mu), nu, 0, -1, 1, 2L)
  t1 <- proc.time()[[3]] - t0
  cat(sprintf("mu %g nu %g: logZ new-ref %.3e (rel %.2e) | RTMB-ref %.3e | E %.3e V %.3e C %.3e | %.3fs\n",
              mu, nu, s$val - r[["logZ"]], (s$val - r[["logZ"]]) / max(1, abs(r[["logZ"]])),
              -RTMB::dcompois(0, mu, nu, log = TRUE) - r[["logZ"]],
              s$der[[1]][1, 1] / r[["E"]] - 1, s$der[[2]][1, 1] / r[["V"]] - 1,
              s$der[[2]][1, 2] / r[["C"]] - 1, t1))
}
# kind 0: log mass and CDF against brute force
mu <- 20; nu <- 3
y <- c(0, 5, 19, 20, 21, 40, 80)
lp <- env$cmp_lpmf(y, nu * log(mu), nu)
r <- ref(mu, nu, 2000)
cat("lpmf err:", format(lp - (nu * (y * log(mu) - lgamma(y + 1)) - r[["logZ"]]), digits = 3), "\n")
cd <- env$cmp_cdf_log(c(-1, 0, 10, 19, 20, 30, 60), nu * log(mu), nu)
print(cd)
# tape: gradient, Hessian, third derivatives against finite differences
f <- function(p) sum(env$cmp_lpmf(c(3, 25, 18), p[1], p[2]))
F <- MakeTape(f, c(nu * log(mu), nu))
p0 <- c(nu * log(mu), nu)
cat("tape value", F(p0), "doubles", f(p0), "\n")
G <- F$jacfun(); H <- G$jacfun(); T3 <- H$jacfun()
h <- 1e-5
fdg <- sapply(1:2, function(k) { e <- c(0, 0); e[k] <- h; (f(p0 + e) - f(p0 - e)) / (2 * h) })
cat("grad", G(p0), "fd", fdg, "\n")
fdh <- sapply(1:2, function(k) { e <- c(0, 0); e[k] <- h; (G(p0 + e) - G(p0 - e)) / (2 * h) })
print(H(p0)); print(fdh)
fd3 <- sapply(1:2, function(k) { e <- c(0, 0); e[k] <- h; (as.vector(H(p0 + e)) - as.vector(H(p0 - e))) / (2 * h) })
print(T3(p0)); print(fd3)
# the mean form
lm <- log(c(0.5, 3, 150, 3000)); nuv <- c(0.3, 2, 3, 0.05)
ll <- env$cmp_solve(lm, nuv)
s <- env$cmp_sums(ll, nuv, numeric(4), rep(-1, 4), rep(1, 4), 1L)
cat("solve: mean/target - 1:", format(s$der[[1]][, 1] / exp(lm) - 1, digits = 3), "\n")
cat("TMB llam - new:", format(RTMB::dcompois2(1, exp(lm), nuv, log = TRUE) - RTMB::dcompois2(0, exp(lm), nuv, log = TRUE) - ll, digits = 3), "\n")
g <- function(p) sum(env$cmp_lpmf(c(3, 140, 160), env$cmp_loglambda(p[1], p[2]), p[2]))
p1 <- c(log(150), 3)
Fg <- MakeTape(g, p1)
cat("mean-form tape", Fg(p1), "doubles", g(p1), "\n")
Gg <- Fg$jacfun(); Hg <- Gg$jacfun()
fdg <- sapply(1:2, function(k) { e <- c(0, 0); e[k] <- h; (g(p1 + e) - g(p1 - e)) / (2 * h) })
cat("grad", Gg(p1), "fd", fdg, "\n")
fdh <- sapply(1:2, function(k) { e <- c(0, 0); e[k] <- h; (Gg(p1 + e) - Gg(p1 - e)) / (2 * h) })
print(Hg(p1)); print(fdh)
T3g <- Hg$jacfun()
fd3 <- sapply(1:2, function(k) { e <- c(0, 0); e[k] <- h; (as.vector(Hg(p1 + e)) - as.vector(Hg(p1 - e))) / (2 * h) })
print(T3g(p1)); print(fd3)

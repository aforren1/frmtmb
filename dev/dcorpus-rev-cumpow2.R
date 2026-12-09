# Reviewer (d089 dcorpus): does cumulative a * xp^b (seed 22002) have a
# maximum? The lane says no: the profile falls as b -> -Inf to 406.5097.
# Here the same likelihood with eta = s * exp(lc + b log(xp / xp_(4))),
# s = +-1, computed in log space, profiled in b over a fine grid and by a
# multi-start that may run b far out.
#   Rscript dev/dcorpus-rev-cumpow2.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_case("dev/fitcorpus/cases/d-nl-cumpow-s22.R")
d <- cs$data(cs$seed)
xp <- d$xp; y <- as.integer(d$y)
x4 <- sort(xp)[4]
lr <- log(xp / x4)
# -log P(y = k) for the cumulative logit, P(y <= k) = plogis(th_k - eta)
nll_eta <- function(eta, th) {
  up <- c(th, Inf)[y]; lo <- c(-Inf, th)[y]
  # log(F(up - eta) - F(lo - eta)) in log space
  a <- plogis(up - eta, log.p = TRUE)
  b <- plogis(lo - eta, log.p = TRUE)
  v <- a + log1p(-exp(pmin(b - a, 0)))
  v[!is.finite(v)] <- -745
  -sum(v)
}
thr <- function(v) cumsum(c(v[1], exp(v[2:3])))
nll <- function(w, b, s) nll_eta(s * exp(pmin(w[1] + b * lr, 700)), thr(w[2:4]))
prof <- function(b, s) {
  best <- Inf
  for (lc in c(-8, -4, -2, -1, 0, 1, 2)) {
    o <- optim(c(lc, 0, 0, 0), nll, b = b, s = s, method = "BFGS",
               control = list(reltol = 1e-15, maxit = 3000))
    best <- min(best, o$value)
  }
  best
}
for (s in c(1, -1)) {
  for (b in c(10, 3, 1, 0.5, 0, -1, -5, -10, -20, -30, -40, -60, -80, -120,
              -160, -240, -320, -640, -1280, -5000)) {
    cat(sprintf("cumpow2 sign %+d profile b %-6g %.7f\n", s, b, prof(b, s)))
  }
}
# the b -> -Inf limit: three lowest rows at eta +Inf, the fourth free,
# the rest at 0 (lane's statement)
set.seed(12)
vals <- numeric(400); bs <- numeric(400)
for (i in 1:400) {
  s <- if (i %% 2) 1 else -1
  w0 <- c(runif(1, -6, 3), runif(1, -2, 2), runif(2, -2, 1))
  b0 <- runif(1, -400, 10)
  o <- optim(c(w0, b0), function(z) nll(z[1:4], z[5], s), method = "BFGS",
             control = list(reltol = 1e-15, maxit = 5000))
  vals[i] <- o$value; bs[i] <- o$par[5]
}
o <- order(vals)[1:10]
cat("cumpow2 multistart (400, b free in [-400, 10] at start): best",
    paste(sprintf("%.7f", vals[o]), collapse = " "), "\n  at b",
    paste(sprintf("%.4g", bs[o]), collapse = " "), "\n")
cat("count below 406.5097161:", sum(vals < 406.5097161 - 1e-7), "\n")
cat("CUMPOW2 DONE\n")

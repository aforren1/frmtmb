# Cost of the Beta() density on the tape, old (RTMB::dbeta()) against
# new (log_dbeta_ad()), and the new gradient against 256 bits.
# Cost: the gradient of sum(lpdf) over n = 1000 rows, mu = plogis(b0 + b1
# x) and log phi, interleaved arms in one process, blocks grown past
# 1.2 s, minimum over 7 rounds, with a control arm (old against old)
# that must read 1.0. Seed 20261205.
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(Rmpfr); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
set.seed(20261205)
n <- 1000
x <- stats::rnorm(n)
mu <- stats::plogis(0.3 + 0.5 * x)
phi <- 50
y <- stats::rbeta(n, mu * phi, (1 - mu) * phi)
fam <- Beta()
dcomp <- ns$dpar_complement
old_lpdf <- function(y, dpars, aterms) {
  mp <- dcomp(dpars, "mu", "logit")
  RTMB::dbeta(y, mp$p * dpars[["phi"]], mp$q * dpars[["phi"]], log = TRUE)
}
# an objective as a fit builds it: MakeADFun() and its gradient, read at
# a point that moves on every call so that nothing is reused
mk <- function(lpdf) {
  RTMB::MakeADFun(function(p) {
    th <- p$th
    e <- th[1] + th[2] * x
    -sum(lpdf(y, list(mu = 1 / (1 + exp(-e)), .eta_mu = e,
                      phi = exp(th[3])), list()))
  }, list(th = c(0.3, 0.5, log(phi))), silent = TRUE)
}
O <- list(old = mk(old_lpdf), new = mk(fam$lpdf), ctl = mk(old_lpdf))
th <- c(0.3, 0.5, log(phi))
cat("value old", O$old$fn(th), "new", O$new$fn(th), "diff",
    O$new$fn(th) - O$old$fn(th), "\n")
cat("gradient old", O$old$gr(th), "\n         new", O$new$gr(th), "\n")
run <- function(k, reps) {
  for (i in seq_len(reps)) O[[k]]$gr(th + i * 1e-9)
}
reps <- 10L
repeat {
  t0 <- proc.time()[["elapsed"]]
  run("old", reps)
  if (proc.time()[["elapsed"]] - t0 > 1.2) break
  reps <- reps * 2L
}
cat("block reps", reps, "\n")
tm <- matrix(NA, 7, 3, dimnames = list(NULL, names(O)))
for (r in 1:7) for (k in sample(names(O))) {
  t0 <- proc.time()[["elapsed"]]
  run(k, reps)
  tm[r, k] <- proc.time()[["elapsed"]] - t0
}
print(tm)
mn <- apply(tm, 2, min)
cat(sprintf("per gradient: old %.1f us, new %.1f us, control %.1f us\n",
            1e6 * mn[["old"]] / reps, 1e6 * mn[["new"]] / reps,
            1e6 * mn[["ctl"]] / reps))
cat(sprintf("ratio new/old %.3f, control/old %.3f\n", mn[["new"]] / mn[["old"]],
            mn[["ctl"]] / mn[["old"]]))

# gradient accuracy: d/dp with q = 1 - p, and d/dphi, of the beta log
# density, against 256 bits, at phi 1 to 1e8
prec <- 256
gref <- function(z, p, phi) {
  Z <- mpfr(z, prec); P <- mpfr(p, prec); PHI <- mpfr(phi, prec)
  A <- P * PHI; B <- (1 - P) * PHI
  c(dp = as.numeric(PHI * (log(Z) - log(1 - Z) - digamma(A) + digamma(B))),
    dphi = as.numeric(P * (log(Z) - digamma(A)) + (1 - P) * (log(1 - Z) -
                        digamma(B)) + digamma(PHI)))
}
rows <- list()
for (lphi in 0:8) for (p in c(0.1, 0.5, 0.9)) {
  ph <- 10^lphi
  for (z in stats::rbeta(5, p * ph, (1 - p) * ph)) {
    if (!(z > 0 && z < 1)) next
    f_new <- RTMB::MakeTape(function(t) {
      ns$log_dbeta_ad(z, 1 - z, t[1], 1 - t[1], t[2])
    }, c(p, ph))
    f_old <- RTMB::MakeTape(function(t) {
      RTMB::dbeta(z, t[1] * t[2], (1 - t[1]) * t[2], log = TRUE)
    }, c(p, ph))
    r <- gref(z, p, ph)
    gn <- f_new$jacfun()(c(p, ph))
    go <- f_old$jacfun()(c(p, ph))
    sc <- pmax(1, abs(r))
    rows[[length(rows) + 1L]] <- data.frame(
      phi = ph, p = p, new_dp = abs(gn[1] - r[1]) / sc[1],
      old_dp = abs(go[1] - r[1]) / sc[1], new_dphi = abs(gn[2] - r[2]) / sc[2],
      old_dphi = abs(go[2] - r[2]) / sc[2])
  }
}
g <- do.call(rbind, rows)
print(format(aggregate(g[, -(1:2)], list(phi = g$phi), max), digits = 2),
      row.names = FALSE)
cat("DONE\n")

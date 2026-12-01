# rel085 key-table copy (lane cumse) of dev/reviews/cumse-review-ref4915.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - lane arm library: rellib-r24 (was wt-cumse-lib); .libPaths drops the second rellib-r23 entry: lane = c(rellib-r24, user lib), base = c(rellib-r23, user lib)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Review of lane cumse: item 4915 against an independent RTMB reference.
# The reference is a cumulative logit REML (Laplace over the coefficients,
# flat prior) WITHOUT the group term, written in RTMB on an orthonormal
# basis of the design (beta = Rx^-1 gamma, a linear map of the inner
# parameters only, so the REML marginal changes by a constant and the
# delta-method SE of every fitted probability is unchanged). Its joint
# covariance is solve() of sdreport()'s joint precision on that basis.
#   Rscript cumse-review-ref4915.R <base|lane> <seed> [ulp k]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seed <- as.integer(a[2])
k <- if (length(a) > 2) as.integer(a[3]) else 0L
lib <- if (arm == "lane") "C:/Users/adf44/source/r/rellib-r24" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "seed", seed,
    "k", k, "\n")
set.seed(seed)
ng <- 30L
n <- 300L
# the data of item 4915 (dev/sparsese-cumlost.R), same draws in order
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)),
                f = factor(rep(c("a", "b"), length.out = n)))
d$u <- stats::rnorm(ng, 0, 0.5)[d$g]
d$e <- stats::rnorm(n, 0, 0.3)
d$z <- stats::rlogis(n)
eta0 <- sin(3 * d$x) + d$u + 0.3 * (d$f == "b")
d$yc <- factor(cut(0.8 * eta0 + d$z, c(-Inf, 0, 0.8, Inf),
                   labels = c("lo", "mid", "hi")), ordered = TRUE)
d$x <- d$x * (1 + 2e-15 * k)
for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
ws <- character(0)
fit <- withCallingHandlers(
  frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
      family = cumulative(), REML = TRUE),
  warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  })
sdr <- frmtmb:::sdr_of(fit)
cat("lost:", paste(names(sdr$se_lost), sdr$se_lost), "\n")
cat("fit warnings:", length(ws), "\n")
for (w in ws) cat("  W:", substr(w, 1, 400), "\n")
cat("theta:", format(fit$estimates$theta, digits = 6), "\n")

# reference
X <- as.matrix(d[, paste0("x", 1:5)])
qx <- qr(X)
Qx <- qr.Q(qx)
y <- as.integer(d$yc)
I1 <- as.numeric(y == 1); I2 <- as.numeric(y == 2); I3 <- as.numeric(y == 3)
nll <- function(p) {
  getAll(p)
  eta <- drop(Qx %*% gamma)
  t1 <- a1
  t2 <- a1 + exp(a2)
  F1 <- 1 / (1 + exp(-(t1 - eta)))
  F2 <- 1 / (1 + exp(-(t2 - eta)))
  -sum(I1 * log(F1) + I2 * log(F2 - F1) + I3 * log(1 - F2))
}
obj <- MakeADFun(nll, list(a1 = 0, a2 = 0, gamma = rep(0, 5)),
                 random = "gamma", silent = TRUE)
opt <- nlminb(obj$par, obj$fn, obj$gr)
rep <- sdreport(obj, getJointPrecision = TRUE)
Q <- rep$jointPrecision
V <- as.matrix(solve(Q))
pr <- obj$env$last.par.best
nm <- names(pr)
stopifnot(identical(nm, rownames(Q)))
gam <- pr[nm == "gamma"]
a1 <- pr[nm == "a1"]; a2 <- pr[nm == "a2"]
eta <- drop(Qx %*% gam)
t1 <- a1; t2 <- a1 + exp(a2)
Fz <- function(z) 1 / (1 + exp(-z))
fz <- function(z) Fz(z) * (1 - Fz(z))
P <- cbind(Fz(t1 - eta), Fz(t2 - eta) - Fz(t1 - eta), 1 - Fz(t2 - eta))
cat("ref opt:", opt$convergence, "grad max", max(abs(obj$gr(opt$par))), "\n")
ig <- which(nm == "gamma"); i1 <- which(nm == "a1"); i2 <- which(nm == "a2")
se_ref <- matrix(NA_real_, n, 3)
for (cat_ in 1:3) {
  G <- matrix(0, n, length(nm))
  # derivative of P[, cat_] w.r.t. eta, t1, t2
  de <- switch(cat_, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
  dt1 <- switch(cat_, fz(t1 - eta), -fz(t1 - eta), 0)
  dt2 <- switch(cat_, 0, fz(t2 - eta), -fz(t2 - eta))
  G[, ig] <- de * Qx
  G[, i1] <- dt1 + dt2
  G[, i2] <- dt2 * exp(a2)
  se_ref[, cat_] <- sqrt(rowSums((G %*% V) * G))
}
cat("ref max SE:", format(max(se_ref), digits = 6), "\n")

fw <- character(0)
fi <- withCallingHandlers(fitted(fit), warning = function(w) {
  fw <<- c(fw, conditionMessage(w)); invokeRestart("muffleWarning")
})
cat("fitted warnings:", length(fw), "\n")
for (w in fw) cat("  W:", substr(w, 1, 300), "\n")
est <- fi[, "Estimate", ]
se <- fi[, "Est.Error", ]
cat("dims:", dim(fi), "\n")
cat("max |Estimate - ref P|:", format(max(abs(est - P)), digits = 4), "\n")
rel <- abs(se / se_ref - 1)
cat("RESULT arm", arm, "seed", seed, "k", k,
    "max pkg SE", format(max(se, na.rm = TRUE), digits = 5),
    "max ref SE", format(max(se_ref), digits = 5),
    "max rel", format(max(rel, na.rm = TRUE), digits = 4),
    "n rel>1e-3", sum(rel > 1e-3, na.rm = TRUE),
    "n NaN", sum(is.na(se)), "of", length(se), "\n")
# summary() SEs of the coefficients against the reference's beta = Rx^-1 gamma
Rx <- qr.R(qx)
Ri <- backsolve(Rx, diag(5))
piv <- qx$pivot
Vg <- V[ig, ig]
Vb <- matrix(0, 5, 5)
Vb[piv, piv] <- Ri %*% Vg %*% t(Ri)
seb_ref <- sqrt(diag(Vb))
sm <- withCallingHandlers(summary(fit), warning = function(w) {
  invokeRestart("muffleWarning")
})
fx <- sm$fixed
seb <- fx[paste0("x", 1:5), "Est.Error"]
cat("summary x1..x5 SE:", format(seb, digits = 6), "\n")
cat("ref     x1..x5 SE:", format(seb_ref, digits = 6), "\n")
cat("RESULT summary rel", format(max(abs(seb / seb_ref - 1)), digits = 4), "\n")
vb <- withCallingHandlers(vcov(fit), warning = function(w) {
  cat("  vcov W:", substr(conditionMessage(w), 1, 200), "\n")
  invokeRestart("muffleWarning")
})
vbx <- sqrt(diag(vb))[paste0("x", 1:5)]
cat("RESULT vcov rel", format(max(abs(vbx / seb_ref - 1)), digits = 4), "\n")

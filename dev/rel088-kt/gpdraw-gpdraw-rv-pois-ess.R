# Review of lane gpdraw: the poisson field's draw at FIXED parameters (the
# ML estimates) against a long elliptical slice sampler of the exact
# conditional law of (f, u) given the parameters, written here (no package
# helper: the kernel is built from x, checked against the frame's aux_D2).
# Fixture of dev/gpdraw-pois.R: set.seed(5480), m distinct x, 10 groups,
# y ~ Poisson(exp(1 + sin(x) + u)), y ~ gp(x) + (1 | g).
# The drawer: predict_b_drawer() with delta = 0 (parameters at the
# estimates), N draws, set.seed(5). mu at rows 10 and m / 2.
# Args: arm m N iters
args <- commandArgs(TRUE)
arm <- args[1]
m <- as.integer(args[2])
N <- as.integer(args[3])
iters <- as.integer(args[4])
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/rellib-r28", libs[-1])
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(5480)
d <- data.frame(x = sort(stats::runif(m, 0, 10)))
d$g <- factor(sample(rep(1:10, length.out = m)))
u <- stats::rnorm(10, 0, 0.4)
d$y <- stats::rpois(m, exp(1 + sin(d$x) + u[d$g]))
rows <- c(10L, m %/% 2L)
fit <- quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d, family = poisson()))
bks <- fit$frame$re_blocks
kf <- which(vapply(bks, function(b) identical(b$covstruct, "gp"), NA))
bkf <- bks[[kf]]
bkg <- bks[[setdiff(seq_along(bks), kf)]]
est <- fit$estimates
d2raw <- outer(d$x, d$x, "-")^2
off <- d2raw > 0
cat(sprintf("SCALE aux/raw max rel dev from 1: %.2e\n",
            max(abs(bkf$aux_D2[[1]][off] / d2raw[off] - 1))))
thf <- est$theta[bkf$theta_idx]
sdf <- exp(thf[1])
rho <- exp(thf[2])
sdg <- exp(est$theta[bkg$theta_idx][1])
b0 <- est$beta[1]
C <- sdf^2 * (exp(-d2raw / (2 * rho^2)) + diag(1e-12, m))
Lc <- t(chol(C))
G <- nlevels(d$g)
gi <- as.integer(d$g)
mu0 <- as.numeric(ns$eval_dpars(fit)[[1]]$mu)
# the fit's (f, u) at the mode, from mu0 and the fit's u (checks the frame)
uhat <- est$b[bkg$b_idx]
fhat <- log(mu0) - b0 - uhat[gi]
cat(sprintf("CHECK sdf %.4f rho %.4f sdg %.4f b0 %.4f\n", sdf, rho, sdg, b0))
ll <- function(f, uu) {
  e <- b0 + f + uu[gi]
  sum(d$y * e - exp(e))
}
# elliptical slice sampling on (f, u) with prior N(0, blockdiag(C, sdg^2))
set.seed(42)
f <- fhat
uu <- uhat
cur <- ll(f, uu)
thin <- 10L
keep <- floor(iters / thin)
S <- matrix(NA_real_, keep, length(rows))
t0 <- proc.time()[[3]]
k <- 0L
for (it in seq_len(iters)) {
  nf <- as.vector(Lc %*% stats::rnorm(m))
  nu <- sdg * stats::rnorm(G)
  lyy <- cur + log(stats::runif(1))
  th <- stats::runif(1, 0, 2 * pi)
  lo <- th - 2 * pi
  hi <- th
  repeat {
    f1 <- f * cos(th) + nf * sin(th)
    u1 <- uu * cos(th) + nu * sin(th)
    l1 <- ll(f1, u1)
    if (l1 > lyy) break
    if (th < 0) lo <- th else hi <- th
    th <- stats::runif(1, lo, hi)
  }
  f <- f1
  uu <- u1
  cur <- l1
  if (it %% thin == 0L) {
    k <- k + 1L
    S[k, ] <- exp(b0 + f[rows] + uu[gi[rows]])
  }
}
cat(sprintf("ESS sampler %d iterations in %.1fs\n", iters,
            proc.time()[[3]] - t0))
burn <- seq_len(floor(keep / 10))
S <- S[-burn, , drop = FALSE]
bm_se <- function(v, nb = 50L) {
  b <- split(v, cut(seq_along(v), nb, labels = FALSE))
  stats::sd(vapply(b, mean, 0)) / sqrt(nb)
}
# the drawer at the estimates
set.seed(5)
p0 <- length(ns$fit_outer_vector(fit, ns$fit_draw_space(fit)$map))
bdraw <- ns$predict_b_drawer(fit, NULL, function(s) numeric(p0), N, TRUE)
D <- t(vapply(seq_len(N), function(s) {
  fb <- bdraw(fit, s)
  as.numeric(ns$eval_dpars(fb)[[1]]$mu)[rows]
}, numeric(2)))
for (j in seq_along(rows)) {
  cat(sprintf(paste0("POISFIX %s m %d row %d | drawer mean %.4f sd %.4f | ",
                     "exact mean %.4f (se %.4f) sd %.4f | mode mu %.4f | ",
                     "mean diff %.4f = %.1f se, rel %.4f | sd ratio %.3f\n"),
              arm, m, rows[j], mean(D[, j]), stats::sd(D[, j]),
              mean(S[, j]), bm_se(S[, j]), stats::sd(S[, j]), mu0[rows[j]],
              mean(D[, j]) - mean(S[, j]),
              (mean(D[, j]) - mean(S[, j])) /
                sqrt(bm_se(S[, j])^2 + stats::var(D[, j]) / N),
              mean(D[, j]) / mean(S[, j]) - 1,
              stats::sd(D[, j]) / stats::sd(S[, j])))
}
cat("DONE\n")

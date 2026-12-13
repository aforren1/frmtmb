# Reviewer re-check 1 (d089 dcond): the version 2 instrument
# (dev/dcond-measure-lib.R) on the review's known-curvature cases, with
# the reviewer's own truth, and one new adversarial case.
#
# 1. Part A, reduced: quadratic, eigenvalues 1 and lam2, rotated 30 deg,
#    gradient noise sd 1e-9 (new draw per evaluation), 200 seeds,
#    lam2 in {0, 1e-6, 1e-4}, natural and exact-white systems.
# 2. Parts B and C fits (dev/dcond-rev-instrument.R): dcond_measure(),
#    each direction of each system against the reviewer's truth: AD
#    Hessian along T v (no RE), else the mean of 20 jittered central
#    differences of the gradient at a natural move of 1e-5 along T v
#    (sd reported). Wrong = verdict "resolved" with |lambda - truth| >
#    25 % |truth|, or "below" with lambda within 10 % and the truth's sd
#    under 1 % of it.
# 3. Adversarial: a curvature confined to a core NARROWER than the quick
#    path's steps whose gradient decays to 0 outside it:
#      g(x) = c_out x + K x exp(-(x / w)^2)    (x along direction 1)
#    curvature at the optimum c_out + K, at steps >> w just c_out.
#    c_out = 1, K = 1e4, w in {1e-7, 1e-5, 1e-4, 3e-4}; second
#    direction a plain curvature 2. Run through dcond_system() (quick
#    path allowed) and through dcond_dir() with lambda = NA (full path
#    forced), to see whether the two paths read the same scale.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
source("dev/dcond-measure-lib.R")

## 1
hashnoise <- function(p, seed, n) {
  s <- sum(p * c(12.9898, 78.233)[seq_along(p)]) * 43758.5453 + seed * 0.618
  vapply(seq_len(n), function(i) { x <- sin(s * (i + 0.37)) * 43758.5453
    (x - floor(x) - 0.5) * sqrt(12) }, 0)
}
rot <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
cat("BEGIN part1\n")
for (lam2 in c(0, 1e-6, 1e-4)) {
  H <- rot(pi / 6) %*% diag(c(1, lam2)) %*% t(rot(pi / 6))
  es <- eigen(H, symmetric = TRUE)
  Tw <- es$vectors %*% diag(1 / sqrt(pmax(es$values, 1e-12)))
  for (nm in c("natural", "white")) {
    T <- if (nm == "natural") diag(2) else Tw
    tab <- c(resolved = 0, flat = 0, below = 0, unmeasured = 0); wrong_res <- 0
    for (sd in 1:200) {
      ctr <- 0
      gr <- function(p) { ctr <<- ctr + 1
        drop(H %*% p) + 1e-9 * hashnoise(p, sd * 991 + ctr, 2) }
      m <- dcond_system(gr, c(0, 0), T)
      dd <- m$dirs[2, ]
      tab[dd$verdict] <- tab[dd$verdict] + 1
      v <- attr(m$dirs, "V")[, 2]
      ct <- sum((T %*% v) * (H %*% (T %*% v)))
      if (dd$verdict == "resolved" && abs(dd$lambda - ct) > 0.25 * abs(ct)) wrong_res <- wrong_res + 1
    }
    cat(sprintf("lam2 %.0e %-7s smallest direction: %s | resolved but lambda >25%% off the truth: %d\n",
                lam2, nm, paste(names(tab), tab, sep = "=", collapse = " "), wrong_res))
  }
}
cat("END part1\n")

## 2
truth_dir <- function(gr, p0, tv, Had) {
  if (!is.null(Had)) return(c(sum(tv * (Had %*% tv)), 0))
  s <- 1e-5 / sqrt(sum(tv^2))
  cs <- vapply(1:20, function(j) { h <- s * (1 + 0.01 * j)
    sum(tv * (gr(p0 + h * tv) - gr(p0 - h * tv))) / (2 * h) / sum(tv^2) * sum(tv^2) }, 0)
  c(mean(cs), stats::sd(cs))
}
check_fit <- function(fit, label) {
  m <- dcond_measure(fit, label)
  det <- attr(m, "detail")
  obj <- fit$obj; p0 <- fit$opt$par
  gr <- function(p) as.numeric(obj$gr(p))
  Had <- if (!length(obj$env$random)) obj$he(p0)
  out <- list()
  for (nm in names(det)) {
    d <- det[[nm]]; if (is.null(d)) next
    T <- attr(d, "T"); V <- attr(d, "V")
    for (k in seq_len(nrow(d))) {
      tv <- drop(T %*% V[, k])
      tr <- truth_dir(gr, p0, tv, Had)
      out[[length(out) + 1]] <- data.frame(fit = label, system = nm, k = k,
        lambda = signif(d$lambda[k], 3), c = signif(d$c[k], 3), truth = signif(tr[1], 3),
        truth_sd = signif(tr[2], 2), verdict = d$verdict[k], path = d$path[k])
    }
  }
  o <- do.call(rbind, out)
  o$wrong <- (o$verdict == "resolved" & abs(o$lambda - o$truth) > 0.25 * abs(o$truth)) |
    (o$verdict == "below" & abs(o$lambda - o$truth) <= 0.10 * abs(o$truth) & o$truth_sd < 0.01 * abs(o$truth))
  o
}
set.seed(11); n <- 200
dB <- data.frame(z = rnorm(n)); dB$x <- 1e6 + dB$z; dB$y <- 1 + 0.5 * dB$z + rnorm(n)
fB <- frm(y ~ x, family = gaussian(), data = dB)
res <- list(check_fit(fB, "B noRE x=1e6+z"))
set.seed(12)
dC <- data.frame(g = factor(rep(1:30, each = 10)), z = rnorm(300))
dC$y <- 1 + 0.5 * dC$z + rnorm(30, 0, 0.7)[dC$g] + rnorm(300)
for (sh in c(0, 1e4, 1e6)) {
  dC$x <- sh + dC$z
  fC <- frm(y ~ x + (1 | g), family = gaussian(), data = dC)
  res[[length(res) + 1]] <- check_fit(fC, sprintf("C LMM x=%g+z", sh))
}
R2 <- do.call(rbind, res)
cat("BEGIN part2\n")
print(R2[R2$wrong | R2$verdict != "resolved", ], row.names = FALSE)
cat(sprintf("directions %d; verdicts %s; wrong against the reviewer's truth %d\n", nrow(R2),
            paste(names(table(R2$verdict)), table(R2$verdict), sep = "=", collapse = " "), sum(R2$wrong)))
cat("END part2\n")

## 3
cat("BEGIN part3\n")
for (w in c(1e-7, 1e-5, 1e-4, 3e-4)) {
  K <- 1e4
  Q <- rot(pi / 5)
  gr <- function(p) {
    y <- drop(crossprod(Q, p))       # y1 the cored direction, y2 plain
    gy <- c(y[1] + K * y[1] * exp(-(y[1] / w)^2), 2 * y[2])
    drop(Q %*% gy)
  }
  m <- dcond_system(gr, c(0, 0), diag(2))
  d <- m$dirs
  V <- attr(d, "V")
  # which measured direction carries the core
  kc <- which.max(abs(crossprod(V, Q[, 1])))
  grT <- function(r) gr(r)
  full <- dcond_dir(grT, V[, kc], 1, lambda = NA_real_, R = d$R[1])
  cat(sprintf(paste("w %.0e: core direction k=%d lambda %.4g c %.4g path %s verdict %s",
                    "| forced full path c %.4g at step %.2e | truth at the optimum %.4g\n"),
              w, kc, d$lambda[kc], d$c[kc], d$path[kc], d$verdict[kc], full$c, full$s, 1 + K))
}
cat("END part3\n")
cat("DONE\n")

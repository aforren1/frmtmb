# Lane dcond (design round d089), punch round 1: the controls of the
# rebuilt instrument (dev/dcond-measure-lib.R, version 2), run before it
# is used. Positive and negative controls with KNOWN curvature.
#
# Part A (the reviewer's construction, dev/dcond-rev-instrument.R part
#   A): a quadratic in 2 parameters with eigenvalues 1 and lam2, rotated
#   30 degrees, whose gradient carries injected noise of sd 1e-9 (a hash
#   of the evaluation point and a counter, so every evaluation draws anew,
#   as rounding does). Systems natural (I), jacobi (exact unit diagonal),
#   white (exact H^-1/2, eigenvalues floored at 1e-12). 400 noise seeds
#   per lam2. lam2 = 0 is the negative control (zero curvature); lam2 from
#   1e-7 to 1e-4 straddles the noise of the package-rule matrix (curvature
#   noise sd 7.1e-7 at h = 1e-3 in natural coordinates).
#   Truth, per seed, along the MEASURED eigenvector v of the smallest
#   eigenvalue: c_true = v' T' H T v from the known H; the matrix has the
#   direction right when |lambda - c_true| <= 0.25 |c_true|.
#   Reported: the share of seeds the instrument calls resolved, flat and
#   below; its misclassification against that truth; and the error of its
#   directional curvature c against c_true.
# Part B (the reviewer's known-curvature fits): gaussian y ~ x,
#   x = 1e6 + z (no random effects, truth from the AD Hessian), and the
#   gaussian LMM y ~ x + (1 | g) with x = z, 1e4 + z, 1e6 + z (truth from
#   second differences of the OBJECTIVE along T v at the largest step
#   where three halvings agree to 2 percent: an estimator the instrument
#   does not use). Every direction of every system: the instrument's
#   verdict against the truth.
#
# Run: Rscript dev/dcond-instrument-check.R > dev/dcond-out/instrument-check.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
source("dev/dcond-measure-lib.R")

## ---------------- Part A ----------------
hashnoise <- function(p, seed, n) {
  s <- sum(p * c(12.9898, 78.233)[seq_along(p)]) * 43758.5453 + seed * 0.618
  vapply(seq_len(n), function(i) {
    x <- sin(s * (i + 0.37)) * 43758.5453
    (x - floor(x) - 0.5) * sqrt(12)
  }, 0)
}
rot <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
sigma <- 1e-9
nseed <- 400L
resA <- list()
allA <- list()
for (lam2 in c(0, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 1e-4)) {
  Q <- rot(pi / 6)
  H <- Q %*% diag(c(1, lam2)) %*% t(Q)
  es <- eigen(H, symmetric = TRUE)
  Tw <- es$vectors %*% diag(1 / sqrt(pmax(es$values, 1e-12)))
  Tj <- diag(1 / sqrt(diag(H)))
  for (nm in c("natural", "jacobi", "white")) {
    T <- switch(nm, natural = diag(2), jacobi = Tj, white = Tw)
    vd <- character(nseed)
    tr <- logical(nseed)
    relc <- numeric(nseed)
    snr <- numeric(nseed)
    for (sd in seq_len(nseed)) {
      ctr <- 0
      gr <- function(p) {
        ctr <<- ctr + 1
        drop(H %*% p) + sigma * hashnoise(p, sd * 1000 + ctr, 2)
      }
      m <- dcond_system(gr, c(0, 0), T)
      d <- m$dirs
      k <- 2L
      v <- attr(d, "V")[, k]
      w <- drop(T %*% v)
      ct <- sum(w * (H %*% w))
      vd[sd] <- d$verdict[k]
      tr[sd] <- abs(d$lambda[k] - ct) <= 0.25 * abs(ct)
      relc[sd] <- abs(d$c[k] - ct) / max(abs(ct), 1e-300)
      # the noise sd of the package-rule eigenvalue along v
      snr[sd] <- abs(ct) / (sigma * sqrt(sum(w^2)) / (sqrt(2) * 1e-3))
    }
    allA[[length(allA) + 1L]] <- data.frame(lam2 = lam2, system = nm,
                                            snr = snr, verdict = vd)
    resA[[length(resA) + 1L]] <- data.frame(
      lam2 = lam2, system = nm,
      median_snr = signif(stats::median(snr), 3),
      resolved = mean(vd == "resolved"), flat = mean(vd == "flat"),
      below = mean(vd == "below"), unmeas = mean(vd == "unmeasured"),
      truth_resolved = mean(tr),
      false_resolved = mean(vd == "resolved" & !tr),
      missed_resolved = mean(vd != "resolved" & tr),
      c_relerr_med = signif(stats::median(relc), 3),
      c_relerr_p95 = signif(stats::quantile(relc, 0.95), 3))
  }
}
A <- do.call(rbind, resA)
cat("BEGIN partA\n")
print(A, row.names = FALSE)
cat(sprintf(paste("zero curvature (lam2 = 0), %d seeds x 3 systems: called",
                  "resolved %d (%.2f%%), flat %d, below %d\n"),
            nseed, sum(round(A$resolved[A$lam2 == 0] * nseed)),
            100 * mean(A$resolved[A$lam2 == 0]),
            sum(round(A$flat[A$lam2 == 0] * nseed)),
            sum(round(A$below[A$lam2 == 0] * nseed))))
cat(sprintf(paste("all lam2 x systems (%d verdicts): misclassified against",
                  "the truth %d (%.2f%%): false resolved %d, missed",
                  "resolved %d\n"),
            nrow(A) * nseed,
            sum(round((A$false_resolved + A$missed_resolved) * nseed)),
            100 * mean(A$false_resolved + A$missed_resolved),
            sum(round(A$false_resolved * nseed)),
            sum(round(A$missed_resolved * nseed))))
aa <- do.call(rbind, allA)
hi <- aa$snr >= 5
lo <- aa$snr <= 1 & aa$lam2 > 0
mid <- !hi & !(aa$snr <= 1)
cat(sprintf(paste("against the signal to noise of the package-rule",
                  "eigenvalue along v (SNR): SNR >= 5: %d verdicts, not",
                  "resolved %d (%.2f%%); SNR <= 1 and lam2 > 0: %d, resolved",
                  "%d (%.2f%%); 1 < SNR < 5: %d, resolved %d\n"),
            sum(hi), sum(hi & aa$verdict != "resolved"),
            100 * mean(aa$verdict[hi] != "resolved"),
            sum(lo), sum(lo & aa$verdict == "resolved"),
            100 * mean(aa$verdict[lo] == "resolved"),
            sum(mid), sum(mid & aa$verdict == "resolved")))
cat("END partA\n\n")

## ---------------- Part B ----------------
truth_obj <- function(fn, p0, w) {
  f0 <- fn(p0)
  d2 <- function(s) (fn(p0 + s * w) + fn(p0 - s * w) - 2 * f0) / s^2
  nw <- sqrt(sum(w^2))
  for (s in 10^seq(4, -8, by = -0.5) / nw) {
    a <- d2(s); b <- d2(s / 2); c4 <- d2(s / 4)
    if (all(is.finite(c(a, b, c4))) && b != 0 &&
          abs(a - b) <= 0.02 * abs(b) && abs(b - c4) <= 0.02 * abs(b)) {
      return(b)
    }
  }
  NA_real_
}
check_fit <- function(fit, label) {
  obj <- fit$obj
  p0 <- fit$opt$par
  fn <- function(p) as.numeric(obj$fn(p))
  Had <- if (!length(obj$env$random)) obj$he(p0)
  m <- dcond_measure(fit, label)
  det <- attr(m, "detail")
  rows <- list()
  for (nm in names(det)) {
    d <- det[[nm]]
    V <- attr(d, "V")
    T <- attr(d, "T")
    for (k in seq_len(nrow(d))) {
      w <- drop(T %*% V[, k])
      ct <- if (!is.null(Had)) sum(w * (Had %*% w)) else truth_obj(fn, p0, w)
      tv <- if (!is.finite(ct)) "unknown" else
        if (abs(d$lambda[k] - ct) <= 0.25 * abs(ct)) "resolved" else
          "not resolved"
      rows[[length(rows) + 1L]] <- data.frame(
        fit = label, system = nm, k = k, lambda = signif(d$lambda[k], 3),
        c = signif(d$c[k], 3), truth = signif(ct, 3),
        c_relerr = signif(abs(d$c[k] - ct) / abs(ct), 2),
        path = d$path[k], verdict = d$verdict[k], truth_verdict = tv)
    }
  }
  obj$fn(p0)
  do.call(rbind, rows)
}
set.seed(11)
n <- 200
dB <- data.frame(z = rnorm(n))
dB$x <- 1e6 + dB$z
dB$y <- 1 + 0.5 * dB$z + rnorm(n)
fB <- frm(y ~ x, family = gaussian(), data = dB)
outB <- list(check_fit(fB, "B noRE x=1e6+z"))
set.seed(12)
dC <- data.frame(g = factor(rep(1:30, each = 10)), z = rnorm(300))
dC$y <- 1 + 0.5 * dC$z + rnorm(30, 0, 0.7)[dC$g] + rnorm(300)
for (sh in c(0, 1e4, 1e6)) {
  dC$x <- sh + dC$z
  fC <- frm(y ~ x + (1 | g), family = gaussian(), data = dC)
  outB[[length(outB) + 1L]] <- check_fit(fC, sprintf("C LMM x=%g+z", sh))
}
B <- do.call(rbind, outB)
utils::write.table(B, "dev/dcond-out/instrument-check-B.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("BEGIN partB\n")
print(B, row.names = FALSE)
kn <- B$truth_verdict != "unknown"
mis <- kn & ((B$verdict == "resolved") != (B$truth_verdict == "resolved"))
cat(sprintf(paste("directions %d, truth known %d; misclassified %d (false",
                  "resolved %d, missed resolved %d); c within 1%% of the",
                  "truth on %d of %d; verdicts: %s\n"),
            nrow(B), sum(kn), sum(mis),
            sum(mis & B$verdict == "resolved"),
            sum(mis & B$verdict != "resolved"),
            sum(kn & B$c_relerr <= 0.01, na.rm = TRUE), sum(kn),
            paste(names(table(B$verdict)), table(B$verdict), sep = "=",
                  collapse = " ")))
cat("END partB\n")

## ---------------- Part C ----------------
# A curvature confined to a narrow core: f = A log cosh(b x1) + c2 x1^2 / 2
# + x2^2 / 2 with A b^2 = 5.6e7, b = 4e6, c2 = 1.3. The curvature at 0
# along x1 is 5.6e7 + 1.3; at steps beyond 1/b the directional curvature
# reads c2 + A b / s, so steps far out agree with each other on about
# 1.3 (the plateau that fooled the first version 2 scan on
# test-ranef-centered's fits). The instrument must read c near 5.6e7 and
# call the package-rule eigenvalue (about 15.3 at h = 1e-3) below, not
# flat. Then the same with the plateau's slope c2 = 0.
cat("BEGIN partC\n")
for (c2 in c(1.3, 0)) {
  A <- 5.6e7 / 4e6^2
  b <- 4e6
  grC <- function(p) c(A * b * tanh(b * p[1]) + c2 * p[1], p[2])
  m <- dcond_system(grC, c(0, 0), diag(2))
  d <- m$dirs
  print(d[, c("k", "lambda", "c", "u", "s", "path", "verdict")],
        row.names = FALSE)
  k <- which.max(abs(d$c))
  cat(sprintf(paste("c2 = %g: the core direction reads c = %.4g against",
                    "%.4g, verdict %s\n"), c2, d$c[k], 5.6e7 + c2,
              d$verdict[k]))
}
cat("END partC\n")

# Reviewer (d089 dcond): test the noise-floor instrument
# (dev/dcond-measure-lib.R, dcond_system()) on cases with a KNOWN
# curvature and a KNOWN noise.
#
# Part A: a quadratic objective whose gradient carries injected noise of
#   known sd sigma (a hash of the evaluation point, so each evaluation
#   draws a new value, like rounding). Along a unit direction v, the
#   central-difference curvature at step h has noise sd sigma/(sqrt(2) h).
#   Eigenvalues 1 and lam2 in natural coordinates, rotated 30 degrees.
#   Systems: natural (T = I), jacobi (exact unit diagonal), white
#   (T = H^-1/2 exact). 400 noise seeds per lam2.
# Part B: a real fit with exact AD gradients: gaussian y ~ x, x = 1e6 + z
#   (no random effects). True Hessian from obj$he() (and from X'X in
#   closed form for the betas); empirical FD noise along each measured
#   eigenvector from 40 step jitters. Systems as the instrument builds
#   them (natural, units, optimizer basis, jacobi_opt, white at the opt).
# Part C: a Laplace fit (inner-solver noise): gaussian y ~ x + (1 | g),
#   x = 1e4 + z, and the same with x = 1e6 + z. Empirical noise as in B.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
source("dev/dcond-measure-lib.R")
h <- 1e-3

## ---------------- Part A ----------------
hashnoise <- function(p, seed, n) {
  # deterministic, point-dependent pseudo-noise, sd 1 per component
  s <- sum(p * c(12.9898, 78.233)[seq_along(p)]) * 43758.5453 + seed * 0.618
  vapply(seq_len(n), function(i) {
    x <- sin(s * (i + 0.37)) * 43758.5453
    (x - floor(x) - 0.5) * sqrt(12)
  }, 0)
}
rot <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
sigma <- 1e-9
sig_c <- sigma / (sqrt(2) * h)
cat(sprintf("Part A: sigma %.1e, curvature noise sd at h: %.3e\n", sigma, sig_c))
resA <- list()
for (lam2 in c(0, 1e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 1e-4)) {
  Q <- rot(pi / 6)
  H <- Q %*% diag(c(1, lam2)) %*% t(Q)
  es <- eigen(H, symmetric = TRUE)
  Tw <- es$vectors %*% diag(1 / sqrt(pmax(es$values, 1e-12)))
  Tj <- diag(1 / sqrt(diag(H)))
  cnt <- c(natural = 0, jacobi = 0, white = 0)
  for (sd in 1:400) {
    ctr <- 0
    gr <- function(p) {
      ctr <<- ctr + 1
      drop(H %*% p) + sigma * hashnoise(p, sd * 1000 + ctr, 2)
    }
    for (nm in names(cnt)) {
      T <- switch(nm, natural = diag(2), jacobi = Tj, white = Tw)
      m <- dcond_system(gr, c(0, 0), T)
      cnt[nm] <- cnt[nm] + (m$nbelow > 0)
    }
  }
  # truth: the smallest eigenvalue in each system against that system's noise
  truth <- sapply(c("natural", "jacobi", "white"), function(nm) {
    T <- switch(nm, natural = diag(2), jacobi = Tj, white = Tw)
    Hs <- t(T) %*% H %*% T
    e <- eigen(Hs, symmetric = TRUE)
    v <- e$vectors[, 2]
    # noise sd of v'T'g: sigma * |T v|
    lmin <- abs(e$values[2])
    nsd <- sigma * sqrt(sum((T %*% v)^2)) / (sqrt(2) * h)
    lmin / nsd
  })
  resA[[length(resA) + 1]] <- data.frame(
    lam2 = lam2, lam2_over_noise = lam2 / sig_c,
    frac_below_natural = cnt[["natural"]] / 400,
    frac_below_jacobi = cnt[["jacobi"]] / 400,
    frac_below_white = cnt[["white"]] / 400,
    true_snr_natural = signif(truth[["natural"]], 3),
    true_snr_jacobi = signif(truth[["jacobi"]], 3),
    true_snr_white = signif(truth[["white"]], 3))
}
cat("BEGIN partA\n")
print(do.call(rbind, resA), row.names = FALSE)
cat("END partA\n")
# pure rounding direction, false 'resolved' rate, and floor/true-noise ratio
cat("Part A: floor over true noise sd for lam2 = 0, natural, 400 seeds\n")
rat <- numeric(0)
H <- rot(pi / 6) %*% diag(c(1, 0)) %*% t(rot(pi / 6))
for (sd in 1:400) {
  ctr <- 0
  gr <- function(p) {
    ctr <<- ctr + 1
    drop(H %*% p) + sigma * hashnoise(p, sd * 7777 + ctr, 2)
  }
  m <- dcond_system(gr, c(0, 0), diag(2))
  rat <- c(rat, m$floor[2] / sig_c)
}
print(quantile(rat, c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95)))

## ---------------- Part B and C ----------------
emp_noise <- function(gr, p0, T, V, h = 1e-3, K = 40) {
  # curvature along each column of V at steps h (1 + j 1e-3), j = 1..K:
  # the sd over j is the rounding noise; the truncation moves by
  # 2e-3 relative at most over the jitters
  grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
  t(apply(V, 2, function(v) {
    cs <- vapply(seq_len(K), function(j) {
      s <- h * (1 + j * 1e-3)
      sum(v * (grT(s * v) - grT(-s * v))) / (2 * s)
    }, 0)
    c(mean = mean(cs), sd = stats::sd(cs))
  }))
}
probe_fit <- function(fit, label, H_true = NULL) {
  obj <- fit$obj
  p0 <- fit$opt$par
  np <- length(p0)
  gr <- function(p) as.numeric(obj$gr(p))
  saved <- get("obj_state_save", asNamespace("frmtmb"))(obj)
  on.exit(get("obj_state_restore", asNamespace("frmtmb"))(obj, saved))
  m <- dcond_measure(fit, label)
  det <- attr(m, "detail")
  cat("\n==", label, "== np", np, "\n")
  print(m[, c("system", "kappa", "kappa_ref", "nbelow", "minratio", "same_as",
              "note", "href")], digits = 3)
  # rebuild the systems as the instrument does
  u <- rep_len(fit$par_units %||% 1, np)
  cs <- get("opt_coords", asNamespace("frmtmb"))(
    obj, fit$control$optimizer %||% "nlminb",
    fit$cache$bounds %||% list(lower = -Inf, upper = Inf), fit$par_units)
  T_opt <- if (!is.null(cs$basis)) cs$basis$M %*% diag(rep_len(cs$units %||% 1, np), np) else diag(u, np)
  Href <- H_true %||% dcond_href(fit, gr, p0)$H
  T_jo <- diag(1 / sqrt(abs(diag(Href))), np)
  eh <- eigen(Href, symmetric = TRUE)
  T_wo <- eh$vectors %*% diag(1 / sqrt(pmax(abs(eh$values), 1e-300)), np)
  systems <- list(natural = diag(1, np), units = diag(u, np), optimizer = T_opt,
                  jacobi_opt = T_jo, white_opt_exact = T_wo)
  out <- list()
  for (nm in names(systems)) {
    T <- systems[[nm]]
    ms <- dcond_system(gr, p0, T)
    if (is.null(ms$values)) {
      cat(nm, ": measured Hessian not finite\n"); next
    }
    # eigenvectors of the measured matrix again (dcond_system does not
    # return them); same matrix, same eigen()
    grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
    Hm <- dcond_fdH(grT, np, h)$H
    V <- eigen(Hm, symmetric = TRUE)$vectors
    en <- emp_noise(gr, p0, T, V)
    tru <- diag(t(V) %*% t(T) %*% Href %*% T %*% V)
    out[[nm]] <- data.frame(system = nm, k = seq_len(np),
                            lambda = signif(ms$values, 3),
                            true_curv = signif(tru, 3),
                            floor = signif(ms$floor, 3),
                            emp_noise_sd = signif(en[, "sd"], 3),
                            floor_over_noise = signif(ms$floor / en[, "sd"], 3),
                            verdict = ifelse(abs(ms$values) > ms$floor, "resolved", "below"),
                            truth_2sd = ifelse(abs(tru) > 2 * en[, "sd"], "resolved", "below"))
  }
  o <- do.call(rbind, out)
  print(o, row.names = FALSE)
  cat("verdict != truth (2 sd):", sum(o$verdict != o$truth_2sd), "of", nrow(o), "\n")
  invisible(o)
}

set.seed(11)
n <- 200
dB <- data.frame(z = rnorm(n))
dB$x <- 1e6 + dB$z
dB$y <- 1 + 0.5 * dB$z + rnorm(n)
fB <- frm(y ~ x, family = gaussian(), data = dB)
HB <- fB$obj$he(fB$opt$par)
cat("Part B AD Hessian eigenvalues:", signif(eigen(HB)$values, 4), "\n")
X <- cbind(1, dB$x); s2 <- exp(2 * fB$opt$par[length(fB$opt$par)])
XtX <- crossprod(X) / s2
trc <- sum(diag(XtX)); dt <- n * sum((dB$x - mean(dB$x))^2) / s2^2
cat(sprintf("closed form betas: lambda_min %.6e (AD Hessian beta block: %.6e)\n",
            2 * dt / (trc + sqrt(trc^2 - 4 * dt)),
            min(eigen(HB[1:2, 1:2], symmetric = TRUE)$values)))
cat("BEGIN partB\n")
oB <- probe_fit(fB, "B gaussian x=1e6+z noRE", H_true = HB)
cat("END partB\n")

set.seed(12)
dC <- data.frame(g = factor(rep(1:30, each = 10)), z = rnorm(300))
dC$y <- 1 + 0.5 * dC$z + rnorm(30, 0, 0.7)[dC$g] + rnorm(300)
cat("BEGIN partC\n")
for (sh in c(0, 1e4, 1e6)) {
  dC$x <- sh + dC$z
  fC <- frm(y ~ x + (1 | g), family = gaussian(), data = dC)
  probe_fit(fC, sprintf("C gaussian LMM x = %g + z", sh))
}
cat("END partC\n")
cat("DONE\n")

# Copy of dev/rel089-flatfix/review/probe8.R with the withdrawn cert_flat_confirm() call guarded.
# Review of the flat-fix punch list: the ridge fits that probe7 (b)
# certified. d-nl-ridge-weakprior's construction (data seed 77 or 81,
# the stop moved along the ridge to k = kt). Per fit: the readings, the
# directions the objective route probes, the objective along the exact
# ridge, the before-fix function, the SEs shown.
#   Rscript dev/rel089-flatfix/review/probe8.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
old <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-before.R", envir = old)
source("dev/fitcorpus/lib.R")
q <- function(x) suppressWarnings(suppressMessages(x))
cs <- fc_load_cases("d-nl-ridge-weakprior")[[1]]
form <- bf(y ~ c0 + exp(a)^k, c0 ~ 1 + x, a ~ 1 + (1 | g), k ~ 1, nl = TRUE)
pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
fit_kt <- function(d, kt) {
  opt <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000,
                                                   eval.max = 2000))
    p <- o$par
    ia <- 3L; ik <- 4L; it <- length(p)
    s <- p[ik] / kt
    p[ia] <- p[ia] * s; p[ik] <- kt; p[it] <- p[it] + log(abs(s))
    list(par = p, objective = fn(p), convergence = 0L,
         message = "relative convergence (4)")
  }
  f0 <- q(frm(form, data = d, prior = pr,
              control = frmtmb_control(optimizer = opt, restarts = 0)))
  est <- f0$estimates[c("beta", "betad", "theta")]
  frm(form, data = d, prior = pr, start = est,
      control = frmtmb_control(restarts = 0))
}
detail <- function(fit, lab) {
  p <- fit$opt$par
  np <- length(p)
  on <- ns$outer_par_names(fit)
  H <- ns$cert_flat_hessian(fit$obj, p)$H
  free <- setdiff(seq_len(np), ns$cert_flat_explained(fit))
  rd <- ns$cert_flat_read(H[free, free, drop = FALSE])
  cat(sprintf("== %s: level %s, flat coords %s ratio %.3g; natural ratio %.3g, %d flat; free %s\n",
              lab, fit$cert$level, fit$cert$evidence$flat$coords,
              fit$cert$evidence$flat$ratio, rd$ratio, NCOL(rd$vec),
              paste(on[free], collapse = ",")))
  Hs <- (H + t(H)) / 2
  Dn <- sqrt(abs(diag(Hs)))
  bigN <- max(abs(eigen(Hs / outer(Dn, Dn), symmetric = TRUE, only.values = TRUE)$values))
  if (!rd$flat) return(invisible())
  N <- matrix(0, np, NCOL(rd$vec)); N[free, ] <- rd$vec / rd$scale
  B <- qr.Q(qr(N * Dn))
  dz <- ns$cert_flat_design(fit, free)
  if (is.null(dz)) { cat("   no design reading\n"); return(invisible()) }
  r2 <- ns$cert_flat_read(dz$H, dz$E)
  cat(sprintf("   design reading: run %s asym %.3g ratio %.3g\n", r2$run, r2$asym, r2$ratio))
  Hd <- (dz$H + t(dz$H)) / 2; D <- sqrt(abs(diag(Hd)))
  e <- eigen(Hd / outer(D, D), symmetric = TRUE)
  k <- length(e$values)
  cat("   design eigenvalues / largest:", signif(e$values / max(abs(e$values)), 3), "\n")
  for (j in seq(k, max(1L, k - NCOL(rd$vec) + 1L))) {
    w <- drop(dz$M %*% (e$vectors[, j] / D))
    ws <- w * Dn; ws <- ws / sqrt(sum(ws^2))
    cosang <- sqrt(sum((t(B) %*% ws)^2))
    cat(sprintf("   probed direction %d: share in the natural flat subspace %.4f (angle %.1f deg); natural Rayleigh / largest %.3g\n",
                j, cosang, acos(min(1, cosang)) * 180 / pi,
                sum(ws * ((Hs / outer(Dn, Dn)) %*% ws)) / bigN))
    cat("     loadings:", paste(on, signif(ws, 3), collapse = " "), "\n")
  }
  # cert_flat_confirm() was withdrawn (V1); skipped where absent
  ck <- if (exists("cert_flat_confirm", envir = ns, inherits = FALSE)) ns$cert_flat_confirm(fit, dz, NCOL(rd$vec)) else list(ok = NA, ratio = NA_real_, evals = NA_integer_)
  cat(sprintf("   cert_flat_confirm: ok %s ratio %.4g evals %d\n", ck$ok, ck$ratio, ck$evals))
  # the exact ridge path, and its tangent as a straight step
  ia <- which(on == "a_(Intercept)"); ik <- which(on == "k_(Intercept)")
  it <- which(on == "theta_1")
  f0 <- as.numeric(fit$obj$fn(p))
  path <- function(s) { x <- p; x[ia] <- p[ia] * s; x[ik] <- p[ik] / s; x[it] <- p[it] + log(s); x }
  dfp <- vapply(c(0.5, 0.9, 0.99, 1.01, 1.1, 2), function(s) as.numeric(fit$obj$fn(path(s))) - f0, 0)
  cat("   objective along the exact ridge, s = 0.5 0.9 0.99 1.01 1.1 2, minus the fit's:",
      signif(dfp, 3), "\n")
  v <- rep(0, np); v[ia] <- p[ia]; v[ik] <- -p[ik]; v[it] <- 1
  vs <- v * Dn; vs <- vs / sqrt(sum(vs^2))
  cat(sprintf("   ridge tangent: share in the natural flat subspace %.4f; natural Rayleigh / largest %.3g\n",
              sqrt(sum((t(B) %*% vs)^2)), sum(vs * ((Hs / outer(Dn, Dn)) %*% vs)) / bigN))
  # the route's test along the tangent itself (unit length at the
  # natural unit diagonal), at the route's own steps
  for (s in c(1e-2, 1e-3, 1e-4)) {
    w <- vs / Dn
    up <- as.numeric(fit$obj$fn(p + s * w)) - f0
    dn <- as.numeric(fit$obj$fn(p - s * w)) - f0
    cat(sprintf("     tangent step %.0e: second difference / largest %.3g\n", s, (up + dn) / s^2 / bigN))
  }
}
for (cfg in list(c(77, 20), c(77, 160), c(81, 20), c(81, 40))) {
  d <- cs$data(cfg[1])
  cap <- fc_capture(fit_kt(d, cfg[2]))
  fit <- cap$value
  an <- fit$cache$se_fit_an
  ro <- old$cert_flat_check(fit)
  cat(sprintf("\n######## seed %d kt %d: level %s, warnings %d, messages %d; SE check tier %s ev ratio %s\n",
              cfg[1], cfg[2], fit$cert$level, length(cap$wmsg), length(cap$mmsg),
              an$tier %||% NA,
              if (length(an$ev)) signif(min(an$ev) / max(abs(an$ev)), 3) else NA))
  cat("   before-fix function: flat", ro$flat, "ratio", signif(ro$ratio, 3),
      "pars", paste(ro$pars, collapse = "+"), "\n")
  cat("   est:", paste(ns$outer_par_names(fit), signif(fit$opt$par, 5), collapse = "  "), "\n")
  se <- q(sqrt(diag(vcov(fit, full = TRUE))))
  cat("   SE shown:", paste(names(se), signif(se, 4), collapse = "  "), "\n")
  detail(fit, paste("seed", cfg[1], "kt", cfg[2]))
}
cat("PROBE8 DONE\n")

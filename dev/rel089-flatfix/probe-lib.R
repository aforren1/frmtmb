# rel089 flat fix, tier findings: what a fit's flat verdict read and
# whether the objective is level along it. Sourced by tier-probe2.R and
# ob-probe.R.
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
p0 <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-punch0.R", envir = p0)
p1 <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-punch1.R", envir = p1)
cat("BLAS:", extSoftVersion()[["BLAS"]], " La:", La_library(),
    " OPENBLAS_CORETYPE:", Sys.getenv("OPENBLAS_CORETYPE"),
    " threads:", Sys.getenv("OPENBLAS_NUM_THREADS"), "\n")

catch <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr,
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(x) invokeRestart("muffleMessage"))
  list(fit = v, warn = w)
}

# the objective at t along v (unit diagonal) minus at the estimate
along <- function(fit, v, ts) {
  p <- fit$opt$par
  f0 <- as.numeric(fit$obj$fn(p))
  vapply(ts, function(t) {
    tryCatch(as.numeric(fit$obj$fn(p + t * v)) - f0, error = function(e) NA_real_)
  }, 0)
}

report <- function(label, fit, warn, steps = c(-10, -3, -1, -0.1, 0.1, 1, 3, 10)) {
  cat("\n=====", label, "\n")
  for (x in warn) cat("  WARN:", substr(gsub("\n", " ", x), 1, 300), "\n")
  ce <- fit$cert
  cat("  code", fit$opt$convergence, fit$opt$message, " objective", format(fit$opt$objective, digits = 12), "\n")
  cat("  level:", ce$level, "\n")
  for (r in names(ce$reasons)) {
    cat("    record", r, ce$reasons[[r]]$level, "pars:",
        paste(ce$reasons[[r]]$pars, collapse = ", "), "\n")
  }
  an <- fit$cache$se_fit_an %||% fit$cache$se_analysis
  cat("  SE check: tier", an$tier %||% "-", " lost:", paste(names(an$lost), collapse = ", "),
      " its spectrum min/max:", if (length(an$ev)) signif(min(an$ev) / max(abs(an$ev)), 3) else NA, "\n")
  cat("  sdr se_lost:", paste(sprintf("%s(%s)", names(fit$cache$sdr$se_lost),
                                       unlist(fit$cache$sdr$se_lost)), collapse = ", "), "\n")
  on <- ns$outer_par_names(fit)
  nm <- ns$cert_flat_names(fit)
  fl <- ce$evidence$flat
  cat("  flat verdict:", fl$flat, " ratio", signif(fl$ratio, 3), " coords", fl$coords,
      " pars:", paste(fl$pars, collapse = ", "), "\n")
  ex <- ns$cert_flat_explained(fit)
  cat("  held out:", paste(nm[ex], collapse = ", "), "\n")
  free <- setdiff(seq_along(on), ex)
  H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
  if (!length(free) || !all(is.finite(H))) return(invisible())
  rd <- ns$cert_flat_read(H[free, free, drop = FALSE])
  cat("  natural reading:", signif(rd$ratio, 3), "\n")
  dz <- tryCatch(ns$cert_flat_design(fit, free), error = function(e) NULL)
  if (!is.null(dz)) {
    r2 <- ns$cert_flat_read(dz$H, dz$E)
    cat("  design re-read: run", r2$run, " ratio", signif(r2$ratio, 3), " asym",
        signif(r2$asym %||% NA, 3), "\n")
  } else cat("  design re-read: none\n")
  o0 <- tryCatch(p0$cert_flat_check(fit), error = function(e) list(flat = conditionMessage(e)))
  o1 <- tryCatch(p1$cert_flat_check(fit), error = function(e) list(flat = conditionMessage(e)))
  cat("  rule before the punch list:", o0$flat, signif(o0$ratio %||% NA, 3), o0$coords,
      "| punch-list rule (before V2):", o1$flat, signif(o1$ratio %||% NA, 3), o1$coords, "\n")
  se <- tryCatch(sqrt(diag(vcov(fit))), error = function(e) rep(NA, length(on)))
  sdr <- tryCatch(TMB::sdreport(fit$obj, fit$opt$par), error = function(e) NULL)
  se0 <- if (!is.null(sdr)) sqrt(pmax(diag(sdr$cov.fixed), 0)) else rep(NA, length(on))
  cat(sprintf("    %-42s %12s %12s %12s\n", "parameter", "estimate", "SE shown", "plain sdreport"))
  for (i in seq_along(on)) {
    cat(sprintf("    %-42s %12.5g %12.5g %12.5g\n", nm[i], fit$opt$par[i],
                if (i <= length(se)) se[i] else NA, se0[i]))
  }
  # the objective along the flat directions and along the most curved
  # one, in unit-diagonal steps (one step: each parameter's conditional SE)
  Hs <- (H[free, free] + t(H[free, free])) / 2
  D <- sqrt(abs(diag(Hs)))
  S <- Hs / outer(D, D)
  e <- eigen(S, symmetric = TRUE)
  k <- length(free)
  dirs <- list(top = e$vectors[, 1])
  for (j in which(abs(e$values) < 1e-6 * max(abs(e$values)))) dirs[[paste0("flat", j)]] <- e$vectors[, j]
  cat("  steps (unit diagonal):", paste(steps, collapse = " "), "\n")
  for (dn in names(dirs)) {
    u <- dirs[[dn]]
    v <- numeric(length(on))
    v[free] <- u / D
    lam <- as.numeric(t(u) %*% S %*% u)
    ld <- which(abs(u) > 0.05)
    cat(sprintf("  %s: eigenvalue %.3g (ratio %.3g); loadings %s\n", dn, lam,
                lam / max(abs(e$values)),
                paste(sprintf("%s %.3f", nm[free][ld], u[ld]), collapse = "; ")))
    ch <- along(fit, v, steps)
    cat("    objective change:", paste(signif(ch, 3), collapse = " "), "\n")
    cat("    quadratic       :", paste(signif(0.5 * lam * steps^2, 3), collapse = " "), "\n")
  }
  invisible(list(H = H, free = free, dirs = dirs, D = D))
}

# the top-level function definitions of a test file, without its tests
defs <- function(file, env = globalenv()) {
  for (e in parse(file)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) eval(e, env)
  }
}
suppressPackageStartupMessages(library(testthat))
tt <- "tests/testthat"
for (h in list.files(tt, "^helper.*[.]R$", full.names = TRUE)) sys.source(h, envir = globalenv())

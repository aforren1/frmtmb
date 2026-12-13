# rel089 flat fix, tier findings item 1: the flat verdicts that escape in
# test-gp-by.R (lines 296 and 510), test-nl-starts-control.R (101, 104)
# and test-nonfinite-gradient.R (69) on the V1-V3 build. For each fit: the
# certificate's records, what the flat test held out, its readings
# (natural, SE tier 4, design re-read), what the punch-1 rule (before V2)
# would say, the objective along the flat direction, and the standard
# errors the fit had before the flat verdict took them.
#   Rscript dev/rel089-flatfix/tier-probe.R [case ...] > dev/rel089-flatfix/tier-probe.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
p1 <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-punch1.R", envir = p1)
args <- commandArgs(TRUE)
blas <- tryCatch(extSoftVersion()[["BLAS"]], error = function(e) "?")
cat("BLAS:", blas, " OPENBLAS_CORETYPE:", Sys.getenv("OPENBLAS_CORETYPE"), "\n")

catch <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr,
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(x) invokeRestart("muffleMessage"))
  list(fit = v, warn = w)
}

report <- function(label, fit, warn) {
  cat("\n=====", label, "\n")
  for (x in warn) cat("  WARN:", substr(gsub("\n", " ", x), 1, 260), "\n")
  ce <- fit$cert
  cat("  level:", ce$level, " reasons:", paste(names(ce$reasons), collapse = " "), "\n")
  recs <- fit$cache$cert_records %||% ce$records
  cat("  cert_named:", paste(fit$cache$cert_named, collapse = ", "), "\n")
  an <- fit$cache$se_fit_an %||% fit$cache$se_analysis
  cat("  se analysis: tier", an$tier, " lost:", paste(names(an$lost), collapse = ", "),
      " ev ratio:", if (length(an$ev)) signif(min(an$ev) / max(abs(an$ev)), 3) else NA, "\n")
  on <- ns$outer_par_names(fit)
  nm <- ns$cert_flat_names(fit)
  fl <- ce$evidence$flat
  cat("  flat verdict:", fl$flat, " ratio", signif(fl$ratio, 3), " coords", fl$coords,
      " pars:", paste(fl$pars, collapse = ", "), "\n")
  # readings, with the flat verdict's own names put back
  own <- fit$cache$se_flat_named
  fit$cache$se_flat_named <- NULL
  ex <- ns$cert_flat_explained(fit)
  fit$cache$se_flat_named <- own
  cat("  held out:", paste(nm[ex], collapse = ", "), "\n")
  free <- setdiff(seq_along(on), ex)
  h <- ns$cert_flat_hessian(fit$obj, fit$opt$par)
  H <- h$H
  rd <- ns$cert_flat_read(H[free, free, drop = FALSE])
  cat("  natural:", signif(rd$ratio, 3), " asym", signif(rd$asym %||% NA, 3), "\n")
  dz <- tryCatch(ns$cert_flat_design(fit, free), error = function(e) NULL)
  if (!is.null(dz)) {
    r2 <- ns$cert_flat_read(dz$H, dz$E)
    cat("  design re-read: run", r2$run, " ratio", signif(r2$ratio, 3), " asym",
        signif(r2$asym %||% NA, 3), "\n")
  } else cat("  design re-read: none\n")
  o1 <- tryCatch(p1$cert_flat_check(fit), error = function(e) list(flat = NA, coords = conditionMessage(e)))
  cat("  punch-1 rule (before V2):", o1$flat, signif(o1$ratio %||% NA, 3), o1$coords, "\n")
  # standard errors before the flat verdict took them
  sdr <- tryCatch(TMB::sdreport(fit$obj, fit$opt$par), error = function(e) NULL)
  if (!is.null(sdr)) {
    se <- sqrt(pmax(diag(sdr$cov.fixed), 0))
    cat("  sdreport pdHess", sdr$pdHess, "\n")
    for (i in seq_along(on)) cat(sprintf("    %-40s est %12.5g  se %12.5g  diagH %10.3g\n",
                                         nm[i], fit$opt$par[i], se[i], H[i, i]))
  }
  if (!isTRUE(fl$flat)) return(invisible())
  Q <- attr(fl$pars, "null")
  Hs <- (H + t(H)) / 2
  f0 <- as.numeric(fit$obj$fn(fit$opt$par))
  for (j in seq_len(NCOL(Q))) {
    v <- Q[, j]
    cv <- as.numeric(t(v) %*% Hs %*% v)
    D <- sqrt(abs(diag(Hs)))
    tscaled <- sqrt(sum((v * D)^2))
    th <- if (cv > 0) sqrt(1 / cv) else NA
    cat(sprintf("  direction %d: curvature %.3g; predicted rise 0.5 at t = %.3g, %.3g conditional SEs\n",
                j, cv, th, th * tscaled))
    cat("    loadings (unit diag):", paste(sprintf("%s %.3f", nm, v * D / tscaled)[abs(v * D / tscaled) > 0.05], collapse = "; "), "\n")
    for (m in c(-16, -4, -1, -0.25, 0.25, 1, 4, 16)) {
      t <- m * (if (is.na(th)) 1 else th)
      fv <- tryCatch(as.numeric(fit$obj$fn(fit$opt$par + t * v)), error = function(e) NA)
      cat(sprintf("    t %+6g x t_half: objective change %.4g (quadratic %.4g)\n",
                  m, fv - f0, 0.5 * cv * t^2))
    }
  }
}

cases <- if (length(args)) args else c("gpby296", "gpby510", "nlstarts", "nonfinite")

if ("gpby296" %in% cases || "gpby510" %in% cases) {
  gpby_data <- function(n = 60, seed = 5) {
    set.seed(seed)
    d <- data.frame(x = round(stats::runif(n, 0, 6), 1),
                    f = factor(rep(c("a", "b", "c"), length.out = n)),
                    w = stats::runif(n, 0.5, 2))
    d$y <- 0.5 + ifelse(d$f == "a", sin(d$x),
                        ifelse(d$f == "b", cos(d$x), 0.2 * d$x)) +
      stats::rnorm(n, 0, 0.3)
    d
  }
}
if ("gpby296" %in% cases) {
  # the test: d <- gpby_data(); fit <- frm(...); ... ; d$z <- runif(...)
  d <- gpby_data()
  fit <- frm(bf(y ~ gp(x, by = f)), data = d)
  e <- NULL
  d$z <- stats::runif(nrow(d), 0, 3)
  r <- catch(frm(bf(y ~ gp(x, z, by = f, iso = FALSE, k = 5)), data = d))
  report("gp-by 296: gp(x, z, by = f, iso = FALSE, k = 5)", r$fit, r$warn)
}
if ("gpby510" %in% cases) {
  d <- gpby_data()
  set.seed(31)
  d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(nrow(d), 0, 0.4)
  d$ysig <- 0.5 + sin(d$x) +
    stats::rnorm(nrow(d), 0, exp(-1 + 0.3 * (d$f == "b") * sin(d$x)))
  r <- catch(frm(bf(ysig ~ x, sigma ~ gp(x, by = f, k = 6)), data = d))
  report("gp-by 510 fs: sigma ~ gp(x, by = f, k = 6)", r$fit, r$warn)
  r <- catch(frm(mvbf(bf(y ~ gp(x, by = f, k = 8)), bf(y2 ~ gp(x, k = 6))) +
                   set_rescor(FALSE), data = d, family = gaussian()))
  report("gp-by 510 fm: mvbf(y ~ gp(x, by = f, k = 8), y2 ~ gp(x, k = 6))", r$fit, r$warn)
  fm <- r$fit
  # the y2 response alone, the same sub-model, as a reference
  r <- catch(frm(bf(y2 ~ gp(x, k = 6)), data = d))
  report("reference: y2 ~ gp(x, k = 6) alone", r$fit, r$warn)
  r <- catch(frm(mvbf(bf(y ~ gp(x, by = f, k = 8)), bf(y2 ~ gp(x, by = f, k = 6))) +
                   set_rescor(FALSE), data = d, family = gaussian()))
  report("gp-by 510 fb: mvbf(..., y2 ~ gp(x, by = f, k = 6))", r$fit, r$warn)
}
if ("nlstarts" %in% cases) {
  set.seed(101)
  n <- 300
  d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3))
  d$y <- 1.5 * exp(0.6 * d$x) + 0.3 * d$z + rnorm(n, 0, 0.5)
  body <- bf(y ~ b1 * (1 - exp(-b2 * x)), b1 + b2 ~ 1, nl = TRUE)
  r <- catch(frm(body, data = d))
  report("nl-starts on (probe): the reference maximum", r$fit, r$warn)
  on <- r$fit
  r <- catch(frm(body, data = d, control = frmtmb_control(nl_starts = FALSE)))
  report("nl-starts off (line 101)", r$fit, r$warn)
  off <- r$fit
  cat(sprintf("\n  logLik on %.6f off %.6f; off b1*b2 %.6g\n", as.numeric(logLik(on)),
              as.numeric(logLik(off)), prod(off$opt$par[1:2])))
  cat("  off opt message:", off$opt$message, " convergence", off$opt$convergence, "\n")
  cat("  off gradient:", signif(off$obj$gr(off$opt$par), 3), "\n")
  # the linear limit b2 -> 0 with b1 * b2 held: the objective along it
  p <- off$opt$par
  f0 <- as.numeric(off$obj$fn(p))
  for (s in c(0.5, 0.25, 0.1, 0.01, 1e-3)) {
    q <- p; q[2] <- p[2] * s; q[1] <- p[1] / s
    cat(sprintf("  b2 x %g, b1*b2 held: objective change %.5g\n", s, as.numeric(off$obj$fn(q)) - f0))
  }
}
if ("nonfinite" %in% cases) {
  set.seed(20261005 + 31)
  n <- 400
  x <- rnorm(n)
  rnorm(n)
  sample(c("a", "b"), n, TRUE)
  rbinom(n, 1, 0.4)
  rlogis(n)
  runif(n)
  runif(n, 0.5, 2)
  cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
  lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
  d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
  r <- catch(frm(bf(y ~ x), family = mixture(cumulative("probit"),
                                            sratio("cloglog"), acat()), data = d))
  report("nonfinite-gradient: three-component mixture", r$fit, r$warn)
  f <- r$fit
  cat("  theta (mixing):", signif(f$opt$par[grepl("theta", names(f$opt$par))], 4), "\n")
  print(tryCatch(summary(f)$fixed, error = function(e) conditionMessage(e)))
}
cat("\nTIER PROBE DONE\n")

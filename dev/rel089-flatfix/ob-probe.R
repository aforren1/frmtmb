# rel089 flat fix, tier findings item 2: the fits behind the OpenBLAS
# failures and warnings, read on whichever BLAS runs this script.
#   Rscript dev/rel089-flatfix/ob-probe.R [reparam] [bend] [band] [codes] > log
source("dev/rel089-flatfix/probe-lib.R")
args <- commandArgs(TRUE)
cases <- if (length(args)) args else c("reparam", "bend", "band", "codes")

if ("reparam" %in% cases) {
  defs(file.path(tt, "test-se-reparam.R"))
  r <- reparam_edge_fit(8, 1)
  rep <- report("test-se-reparam.R:386: reparam_edge_fit(8, 1)", r$value, r$warnings,
                steps = c(-1, -0.1, -0.01, 0.01, 0.1, 1))
  f <- r$value
  se <- suppressWarnings(sqrt(diag(vcov(f))))
  cat("  vcov SE / lm SE - 1 (coefficients):",
      signif(se[-length(se)][seq_along(coef(r$lm))] / reparam_lm_se(r) - 1, 3), "\n")
  cat("  lm SE:", signif(reparam_lm_se(r), 4), "\n")
  an <- f$cache$se_fit_an
  if (length(an$ev)) cat("  SE check spectrum:", signif(an$ev, 4), "\n")
}
if ("bend" %in% cases) {
  set.seed(2)
  d <- data.frame(x = runif(1000, 0, 3))
  d$y <- 2 * d$x + rnorm(1000, 0, 0.5)
  r <- catch(frm(bf(y ~ a * (exp(b * x) - 1), a + b ~ 1, nl = TRUE),
                 data = d, start = list(beta = c(2, 0.5))))
  report("test-fit-restart.R:248: a * (exp(b * x) - 1)", r$fit, r$warn)
  p <- r$fit$opt$par
  f0 <- as.numeric(r$fit$obj$fn(p))
  cat(sprintf("  a*b %.6g; gradient %s\n", p[1] * p[2],
              paste(signif(r$fit$obj$gr(p), 3), collapse = " ")))
  for (s in c(10, 100, 1000)) {
    q <- p; q[1] <- p[1] * s; q[2] <- p[2] / s
    cat(sprintf("  a x %g, b / %g (a*b held): objective change %.5g\n", s, s,
                as.numeric(r$fit$obj$fn(q)) - f0))
  }
}
if ("band" %in% cases) {
  fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  for (seed in c(9001, 9002)) {
    set.seed(seed)
    xp <- runif(200, 0.1, 5)
    d <- data.frame(xp = xp, nt = 10L)
    d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
    ctl <- frmtmb_control(nl_starts = FALSE)
    r <- catch(frm(fm, family = binomial(), data = d, control = ctl))
    report(paste("test-fit-restart.R:1152: off fit, seed", seed), r$fit, r$warn)
    p <- r$fit$opt$par
    f0 <- as.numeric(r$fit$obj$fn(p))
    cat(sprintf("  Vm/K %.6g\n", p[1] / p[2]))
    for (s in c(10, 100, 1000)) {
      q <- p; q[1] <- p[1] * s; q[2] <- p[2] * s
      cat(sprintf("  Vm, K x %g (Vm/K held): objective change %.5g\n", s,
                  as.numeric(r$fit$obj$fn(q)) - f0))
    }
  }
}
if ("codes" %in% cases) {
  set.seed(21)
  n <- 2000
  X <- matrix(stats::rnorm(n * 120), n, 120)
  colnames(X) <- paste0("x", 1:120)
  dd <- data.frame(X, g = factor(rep(1:20, 100)))
  y0 <- stats::rnorm(n, 1 + X[, 1])
  fo <- stats::as.formula(paste("y ~", paste(colnames(X), collapse = " + "),
                                "+ (1 | g)"))
  cat("\n===== test-cert.R:159: nlminb codes by draw\n")
  for (k in 0:19) {
    dd$y <- y0 * (1 + 2e-15 * k)
    t0 <- Sys.time()
    r <- catch(frm(fo, data = dd))
    f <- r$fit
    cat(sprintf("  draw %2d: code %d (%s) iterations %s evaluations %s level %s at_max %s gain %.3g warnings %d  %.1f s\n",
                k, f$opt$convergence, f$opt$message, f$opt$iterations %||% NA,
                paste(f$opt$evaluations, collapse = "/"), f$cert$level,
                f$cert$evidence$at_max %||% NA, f$cert$evidence$newton_gain %||% NA,
                length(r$warn), as.numeric(Sys.time() - t0, units = "secs")))
  }
}
cat("\nOB PROBE DONE\n")

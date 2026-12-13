# Lane dstarts, punch round 1: does a nested-quadrature fit that
# escape_stationary() moves report a log-likelihood the model does not
# have? skew_normal over (1 | ga/gb), quadrature = TRUE (the nested
# route), from a start with alpha = 0 (the family's declared stationary
# point) and from the default start.
#
# The reference is independent of frmtmb's rules: the marginal
# log-likelihood of the nested model by adaptive integration
# (stats::integrate) over each ga's effect and, inside it, each ga:gb
# cell's effect, with brms's skew-normal density (mu the mean, sigma the
# sd, alpha the shape). dev/dstarts-nest-probe.R shows that density gives
# frmtmb's logLik to 0 on a fit without random effects.
#
# Arms: 5 data seeds x {alpha = 0 start, default start}; then 20 ulp
# draws (y * (1 + 2e-15 k)) of the alpha = 0 arm for two seeds.
# Run: Rscript dev/dstarts-nest.R  (log dev/dstarts-nest.log)
#
# Lane nestq copy of C:/Users/adf44/source/r/frmtmb-wt-dstarts/dev/dstarts-nest.R,
# changed only here: the library comes from NESTQ_LIB ("" = the base
# build alone), so the same script runs on both builds.
nestq_lib <- Sys.getenv("NESTQ_LIB")
.libPaths(c(if (nzchar(nestq_lib)) nestq_lib,
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("lib:", .libPaths()[1], "\n")
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")

sim <- function(seed) {
  set.seed(seed)
  ng <- 12; nt <- 8; n <- ng * nt
  d <- data.frame(ga = factor(rep(seq_len(ng), each = nt)),
                  gb = factor(rep(c("i", "ii"), length.out = n)),
                  x = rnorm(n))
  ab <- interaction(d$ga, d$gb, drop = TRUE)
  d$y <- 0.2 + 0.5 * d$x + rnorm(ng, 0, 0.7)[d$ga] +
    rnorm(nlevels(ab), 0, 0.6)[ab] + RTMBdist::rskewnorm2(n, 0, 1, 5)
  d
}
dsn <- function(y, mu, sigma, alpha) {
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - 2 * delta^2 / pi)
  z <- (y - (mu - omega * delta * sqrt(2 / pi))) / omega
  exp(log(2) - log(omega) + dnorm(z, log = TRUE) + pnorm(alpha * z, log.p = TRUE))
}
# -log L by nested integration, effects in standard-normal units t
true_nll <- function(p, d) {
  stopifnot(identical(unname(names(p)),
                      c("beta", "beta", "betad", "betad", "theta", "theta")))
  eta <- p[[1]] + p[[2]] * d$x
  sg <- exp(p[[3]]); al <- p[[4]]; s1 <- exp(p[[5]]); s2 <- exp(p[[6]])
  tot <- 0
  for (g in levels(d$ga)) {
    rows <- which(d$ga == g)
    cells <- split(rows, droplevels(d$gb[rows]))
    inner <- function(u, r) {
      vapply(u, function(uu) stats::integrate(function(t) {
        vapply(t, function(tt) prod(dsn(d$y[r], eta[r] + s1 * uu + s2 * tt,
                                        sg, al)), 0) * dnorm(t)
      }, -9, 9, subdivisions = 500L, rel.tol = 1e-9)$value, 0)
    }
    outer <- stats::integrate(function(u) {
      v <- dnorm(u)
      for (r in cells) v <- v * inner(u, r)
      v
    }, -9, 9, subdivisions = 500L, rel.tol = 1e-9)$value
    tot <- tot - log(outer)
  }
  tot
}
fo <- bf(y ~ x + (1 | ga / gb))
start0 <- function(d) {
  st <- unclass(par_template(fo, data = d, family = skew_normal()))
  for (cp in names(st)) {
    nm <- names(st[[cp]])
    if (!is.null(nm)) st[[cp]][grepl("alpha", nm)] <- 0
  }
  st
}
run <- function(d, start) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  fit <- withCallingHandlers(
    frm(fo, data = d, family = skew_normal(), quadrature = TRUE,
        start = start),
    warning = function(c) {
      w <<- c(w, paste0("[", class(c)[1], "] ",
                        substr(gsub("\\s+", " ", conditionMessage(c)), 1, 170)))
      invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = fit, warn = w, sec = proc.time()[[3]] - t0)
}
row <- function(lab, r, d) {
  f <- r$fit; p <- f$opt$par
  tv <- tryCatch(true_nll(p, d), error = function(e) NA_real_)
  list(lab = lab, nested = !is.null(f$quad_nested),
       rounds = f$quad_nested$rounds %||% NA, alpha = p[[4]],
       obj = f$opt$objective, ll = as.numeric(logLik(f)), code = f$opt$convergence,
       esc_gain = f$opt$stationary_escape[["gain"]] %||% NA,
       true = tv, warn = r$warn, sec = r$sec)
}
show <- function(x, ref_true) {
  cat(sprintf(paste0("  %-8s nested=%s rounds=%s code=%d alpha=%.4g esc_gain=%.4g %.1fs\n",
                     "           reported objective %.6f (logLik %.6f)\n",
                     "           true -logL at that point %.6f  (true - reported %.4g)\n",
                     "           reported - best true optimum %.4g\n"),
              x$lab, x$nested, x$rounds, x$code, x$alpha, x$esc_gain, x$sec,
              x$obj, x$ll, x$true, x$true - x$obj, x$obj - ref_true))
  for (w in x$warn) cat("           warning", w, "\n")
}

cat("\n== 5 data seeds, alpha = 0 start and default start ==\n")
summ <- NULL
for (seed in 20261209:20261213) {
  d <- sim(seed)
  a <- row("alpha0", run(d, start0(d)), d)
  b <- row("default", run(d, NULL), d)
  best <- min(a$true, b$true, na.rm = TRUE)
  cat("seed", seed, "\n"); show(a, best); show(b, best)
  summ <- rbind(summ, data.frame(seed = seed, arm = c("alpha0", "default"),
    alpha = c(a$alpha, b$alpha), reported = c(a$obj, b$obj),
    true_at = c(a$true, b$true), above_max = c(best - a$obj, best - b$obj),
    code = c(a$code, b$code)))
}
cat("\nSUMMARY (objective = -logLik; above_max = best true optimum - reported,",
    "positive means the reported logLik is above the true maximum)\n")
print(summ, digits = 8, row.names = FALSE)

cat("\n== ulp draws of the alpha = 0 arm: y * (1 + 2e-15 k), k = 1..20 ==\n")
for (seed in c(20261209, 20261212)) {
  d0 <- sim(seed)
  bt <- true_nll(run(d0, NULL)$fit$opt$par, d0)
  out <- NULL
  for (k in 1:20) {
    d <- d0; d$y <- d0$y * (1 + 2e-15 * k)
    a <- row("alpha0", run(d, start0(d)), d)
    out <- rbind(out, data.frame(k = k, alpha = a$alpha, code = a$code,
                                 reported = a$obj, true_at = a$true,
                                 above_max = bt - a$obj))
  }
  cat("seed", seed, " true optimum (default start, unperturbed):",
      format(bt, digits = 10), "\n")
  print(out, digits = 8, row.names = FALSE)
  cat(sprintf("seed %d: draws with |alpha| > 1e3: %d of 20; reported logLik above the true maximum by > 0.01: %d of 20\n",
              seed, sum(abs(out$alpha) > 1e3), sum(out$above_max > 0.01)))
}
cat("done\n")

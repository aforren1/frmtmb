# Reviewer of lane gp, 4991, part 2: where the white certificate fires, is
# the fit's likelihood the highest along the length scale's whole profile,
# or only inside the gate? The designs of gp-rv-white.R (same seeds) plus
#   few_lin:  6 positions on 0..10, 5 rows each, y = x / 5 + N(0, 0.3)
#   few_slow: 6 positions on 0..10, 5 rows each, y = sin(x / 3) + N(0, 0.3)
#   few8_slow: 8 positions on 0..10, 3 rows each, y = sin(x / 3) + N(0, 0.3)
# For each fit the certificate fires on: the profile of the log length scale
# (others optimized by nlminb, warm from the step before) on steps of
# log(1.25) from the fit up to twice the positions' range. FALSECERT where
# the profile rises above the fit by more than 1e-3; the best point is then
# refit from start = its theta, reported with its conditions.
# Args: designs (comma) seeds (R expr)
args <- commandArgs(TRUE)
designs <- strsplit(args[1], ",")[[1]]
seeds <- eval(parse(text = args[2]))
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) { w <<- c(w, paste0("M:", class(c)[1])); invokeRestart("muffleMessage") })
  list(fit = f, warn = w)
}
field <- function(xs, L) {
  K <- exp(-outer(xs, xs, "-")^2 / (2 * L^2)) + diag(1e-8, length(xs))
  as.vector(t(chol(K)) %*% rnorm(length(xs)))
}
mkd <- function(des, seed) {
  set.seed(4991000 + seed)
  switch(des,
    grid30 = , grid35 = , grid40 = , grid45 = , grid50 = {
      L <- as.numeric(sub("grid", "", des)) / 100
      xs <- 0:29
      u <- field(xs, L)
      data.frame(x = rep(xs, each = 3), y = rep(u, each = 3) + 0.3 * rnorm(90))
    },
    few_iid = {
      xs <- seq(0, 10, length.out = 6); u <- rnorm(6)
      data.frame(x = rep(xs, each = 5), y = rep(u, each = 5) + 0.3 * rnorm(30))
    },
    few_sin = {
      xs <- seq(0, 10, length.out = 6)
      data.frame(x = rep(xs, each = 5), y = rep(sin(xs), each = 5) + 0.3 * rnorm(30))
    },
    few_lin = {
      xs <- seq(0, 10, length.out = 6)
      data.frame(x = rep(xs, each = 5), y = rep(xs / 5, each = 5) + 0.3 * rnorm(30))
    },
    few_slow = {
      xs <- seq(0, 10, length.out = 6)
      data.frame(x = rep(xs, each = 5), y = rep(sin(xs / 3), each = 5) + 0.3 * rnorm(30))
    },
    few8_slow = {
      xs <- seq(0, 10, length.out = 8)
      data.frame(x = rep(xs, each = 3), y = rep(sin(xs / 3), each = 3) + 0.3 * rnorm(24))
    })
}
for (des in designs) for (seed in seeds) {
  d <- mkd(des, seed)
  r <- fitq(bf(y ~ gp(x)), data = d, family = gaussian())
  f <- r$fit
  if (inherits(f, "error")) { cat("W2", des, seed, "ERROR", conditionMessage(f), "\n"); next }
  bk <- Filter(function(b) identical(b$covstruct, "gp"), f$frame$re_blocks)[[1]]
  th <- f$estimates$theta[bk$theta_idx]
  cert <- isTRUE(ns$gp_exact_white(f, bk))
  ll0 <- as.numeric(logLik(f))
  cat(sprintf("W2 %s %d | ll %.6f | ls %.4g | cert %d | cond [%s]\n", des, seed, ll0,
              exp(th[2]), cert, paste(r$warn, collapse = ",")))
  if (!cert) next
  om <- ns$outer_par_map(f); thpos <- which(om$comp == "theta")
  j <- thpos[bk$theta_idx[2]]
  p <- f$opt$par; obj <- f$obj; f0 <- obj$fn(p)
  rng <- diff(range(d$x))
  best <- 0; bq <- NULL; q <- p; t <- 0
  while (exp(th[2] + t) < 2 * rng) {
    t <- t + log(1.25)
    q[j] <- p[j] + t
    fn <- function(v) { qq <- q; qq[-j] <- v; r <- tryCatch(obj$fn(qq), error = function(e) NaN); if (is.finite(r)) r else NaN }
    gr <- function(v) { qq <- q; qq[-j] <- v; g <- tryCatch(obj$gr(qq), error = function(e) NULL); if (is.null(g)) rep(NaN, length(v)) else as.numeric(g)[-j] }
    o <- tryCatch(nlminb(q[-j], fn, gr), error = function(e) NULL)
    if (!is.null(o) && is.finite(o$objective)) {
      q[-j] <- o$par
      if (f0 - o$objective > best) { best <- f0 - o$objective; bq <- q }
    }
  }
  if (best > 1e-3) {
    thb <- obj$env$parList(bq)$theta
    r2 <- fitq(bf(y ~ gp(x)), data = d, family = gaussian(), start = list(theta = as.numeric(thb)))
    l2 <- if (inherits(r2$fit, "error")) NA else as.numeric(logLik(r2$fit))
    cat(sprintf("  FALSECERT %s %d | profile gain %.4f at ls %.4g | refit from there ll %.6f (+%.4f) ls %.4g code %s cond [%s]\n",
                des, seed, best, exp(as.numeric(thb)[bk$theta_idx[2]]), l2, l2 - ll0,
                if (inherits(r2$fit, "error")) NA else exp(r2$fit$estimates$theta[bk$theta_idx[2]]),
                if (inherits(r2$fit, "error")) NA else r2$fit$opt$convergence,
                paste(r2$warn, collapse = ",")))
  } else {
    cat(sprintf("  CERTOK %s %d | profile max gain %.3e up to ls %.4g\n", des, seed, best,
                exp(th[2] + t)))
  }
  flush.console()
}
cat("DONE\n")

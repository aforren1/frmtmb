# Lane gpby (round of 2026-12-03), item 2, backlog "gp(by = g) fits stop
# silently short": the mechanism, on rows of dev/reviews/gp-rv-scope2.R
# (class byc: bf(y ~ g + gp(x, by = g)); class by: the same with
# sigma ~ z). Per row: the default fit, the best of 10 theta starts (as
# the scope script), and the marginal start (gp_marginal_max()) with its
# value beside the marginal's value at the best fit.
#   Rscript dev/gpby-r87-short.R <arm> <class> <rows>
#   rows: curve:n:seed,curve:n:seed,...
args <- commandArgs(TRUE)
arm <- args[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25"),
  before = c("C:/Users/adf44/source/r/uplib-r87",
             "C:/Users/adf44/source/r/rellib-r25"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
cl <- args[2]
rows <- strsplit(strsplit(args[3], ",")[[1]], ":")
ns <- asNamespace("frmtmb")
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
for (r in rows) {
  cn <- r[1]; n <- as.integer(r[2]); seed <- as.integer(r[3])
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n)
  e <- 0.02 * rnorm(n)
  g <- factor(sample(c("a", "b"), n, TRUE))
  d <- data.frame(x = x, z = z, g = g, y = curves[[cn]](x) + e)
  fo <- if (cl == "byc") bf(y ~ g + gp(x, by = g)) else
    bf(y ~ g + gp(x, by = g), sigma ~ z)
  t0 <- proc.time()[[3]]
  rl <- fitq(fo, data = d, family = gaussian())
  el <- proc.time()[[3]] - t0
  fit <- rl$fit
  fr <- fit$frame
  ll_l <- as.numeric(logLik(fit))
  th0 <- fit$estimates$theta
  ref <- -Inf
  best <- NULL
  for (rho0 in c(0.1, 0.3, 1, 3, 8)) for (sd0 in c(0.3, 3)) {
    th <- th0
    for (b in fr$re_blocks) if (b$covstruct %in% c("gp", "hsgp")) {
      th[b$theta_idx[1]] <- log(sd0); th[b$theta_idx[-1]] <- log(rho0)
    }
    r2 <- fitq(fo, data = d, family = gaussian(), start = list(theta = th))
    if (inherits(r2$fit, "error")) next
    v <- as.numeric(logLik(r2$fit))
    if (is.finite(v) && v > ref) { ref <- v; best <- r2$fit }
  }
  cat(sprintf("ROW %s %s %d %d | lane %.6f conv %d w [%s] | best %.6f | gap %.4f | %.1fs\n",
              cl, cn, n, seed, ll_l, fit$opt$convergence,
              paste(rl$warn, collapse = ","), ref, ll_l - max(ref, ll_l), el))
  cat("  lane theta", format(fit$estimates$theta, digits = 5), "| betad",
      format(fit$estimates$betad, digits = 5), "\n")
  if (!is.null(best)) {
    cat("  best theta", format(best$estimates$theta, digits = 5), "| betad",
        format(best$estimates$betad, digits = 5), "\n")
  }
  m <- ns$gp_marginal_max(fr)
  if (is.null(m)) {
    cat("  marginal: NULL (gate refused)\n")
  } else {
    cat("  marginal start value", format(-m$value, digits = 10), "theta",
        format(m$theta, digits = 5), "| alts", length(m$alts), "\n")
    s <- ns$gp_marginal_setup(fr)
    nll <- ns$gp_marginal_nll(s)
    at <- function(f) {
      p <- list(theta = f$estimates$theta,
                beta = f$estimates$beta[s$idx])
      if (s$has_sigma) p$betad <- f$estimates$betad
      -nll(p)
    }
    cat("  marginal at lane", format(at(fit), digits = 10),
        "| at best", if (!is.null(best)) format(at(best), digits = 10), "\n")
  }
  flush.console()
}
cat("DONE\n")

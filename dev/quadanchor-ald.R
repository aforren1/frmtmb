# Lane quadanchor, item 5128: why quadrature = TRUE breaks down on
# asym_laplace() with (1 | g) in mu. The review's g4 design of
# dev/alapse-quad.R (80 rows, groups of 4, seeds 1 to 10). Per seed:
# - the quadrature fit's outcome;
# - the Laplace warm start quad_fit() anchors at (the log sd it stops at);
# - at that anchor, the rule TMB calibrates (debug output: mode and
#   sigma per group, counted) and its value against the exact integral
#   (one-dimensional integrals between the rows' kinks, stats::integrate);
# - the same rule at a log sd of the exact marginal's maximum (found by
#   a profile of the exact marginal), and its gradient there.
#   Rscript dev/quadanchor-ald.R <lib|base> [seeds]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
seeds <- if (length(a) > 1) eval(parse(text = a[2])) else 1:10
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "\n")
mk <- function(seed) {
  set.seed(seed)
  d <- data.frame(x = rnorm(80), g = factor(rep(1:20, each = 4)))
  d$y <- 1 + 0.5 * d$x + rnorm(20, 0, 0.7)[as.integer(d$g)] + rnorm(80)
  d
}
# the asymmetric Laplace log density of frmtmb's asym_laplace() (mu, sigma,
# quantile p): log(p (1 - p) / sigma) - rho_p((y - mu) / sigma)
ald <- function(y, mu, s, p) {
  r <- (y - mu) / s
  log(p) + log1p(-p) - log(s) - r * (p - (r < 0))
}
# exact marginal log-likelihood at an outer vector
exact_ll <- function(par, d) {
  b <- par[names(par) == "beta"]
  bd <- par[names(par) == "betad"]
  sdg <- exp(par[names(par) == "theta"][1])
  mu <- b[1] + b[2] * d$x
  s <- exp(bd[1])
  p <- if (length(bd) >= 2) stats::plogis(bd[2]) else 0.5
  tot <- 0
  for (g in levels(d$g)) {
    i <- which(d$g == g)
    lf <- function(u) {
      l <- stats::dnorm(u, 0, sdg, log = TRUE)
      for (j in i) l <- l + ald(d$y[j], mu[j] + u, s, p)
      l
    }
    kinks <- sort(d$y[i] - mu[i])
    lo <- min(-12 * sdg, kinks[1] - 40 * s)
    hi <- max(12 * sdg, kinks[length(kinks)] + 40 * s)
    br <- c(lo, kinks[kinks > lo & kinks < hi], hi)
    mx <- max(lf(c(br, seq(lo, hi, length.out = 2001))))
    v <- 0
    for (w in seq_len(length(br) - 1L)) {
      v <- v + stats::integrate(function(u) exp(lf(u) - mx), br[w],
                                br[w + 1L], rel.tol = 1e-10,
                                subdivisions = 1000L)$value
    }
    tot <- tot + mx + log(v)
  }
  tot
}
for (s in seeds) {
  d <- mk(s)
  w <- character()
  r <- withCallingHandlers(
    tryCatch(frm(y ~ x + (1 | g), family = asym_laplace(), data = d,
                 quadrature = TRUE), error = function(e) e),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  out <- if (inherits(r, "error")) {
    paste("ERROR", substr(gsub("\\s+", " ", conditionMessage(r)), 1, 90))
  } else {
    sprintf("fit ll %.4f exact %.4f logsd %.3f warns %s",
            as.numeric(logLik(r)), exact_ll(r$opt$par, d),
            r$opt$par[names(r$opt$par) == "theta"][1],
            paste(unique(w), collapse = ","))
  }
  cat(sprintf("seed %2d quad: %s\n", s, out))
  # the warm start quad_fit() anchors at
  ob <- suppressWarnings(suppressMessages(
    frm(y ~ x + (1 | g), family = asym_laplace(), data = d,
        quadrature = TRUE, dry_run = "frame")))
  frame <- ob
  nll <- ns$build_objective(frame)
  tpl <- ns$make_start(frame, NULL)
  lap <- RTMB::MakeADFun(nll, tpl, random = "b", map = frame$map,
                         silent = TRUE)
  lo <- tryCatch(ns$optimize_obj(lap, frmtmb_control(),
                                 list(lower = -Inf, upper = Inf)),
                 error = function(e) NULL)
  if (is.null(lo)) {
    cat("  laplace warm start failed\n")
    next
  }
  it <- which(names(lo$par) == "theta")[1]
  cat(sprintf("  laplace stop: logsd %.3f code %d exact %.4f\n",
              lo$par[it], lo$convergence, exact_ll(lo$par, d)))
  # profile the exact marginal over log sd, the rest at the Laplace stop
  # re-optimized exactly is too slow; hold them and report the curve
  grid <- seq(-3, 1.5, by = 0.25)
  ex <- vapply(grid, function(t) {
    p <- lo$par
    p[it] <- t
    exact_ll(p, d)
  }, 0)
  tb <- grid[which.max(ex)]
  cat(sprintf("  exact along log sd (rest held): max at %.2f (%.4f); at the stop %.4f\n",
              tb, max(ex), exact_ll(lo$par, d)))
  for (t in unique(c(lo$par[it], tb))) {
    p <- lo$par
    p[it] <- t
    tp <- lap$env$parList(p)
    lap$fn(p)
    tp <- lap$env$parList(p)
    dbg <- utils::capture.output({
      q <- tryCatch(RTMB::MakeADFun(nll, tp, random = "b", map = frame$map,
                                    integrate = list(b = structure(
                                      list(dim = 1, adaptive = FALSE,
                                           debug = TRUE,
                                           method = "marginal_gk"),
                                      class = "GK")),
                                    silent = TRUE), error = function(e) e)
      v <- if (inherits(q, "error")) NA else
        tryCatch(q$fn(q$par), error = function(e) NA)
      g <- if (inherits(q, "error")) NA else
        tryCatch(q$gr(q$par), error = function(e) NA)
    })
    sig <- as.numeric(sub(".*sigma=([^ ]+).*", "\\1",
                          grep("==>", dbg, value = TRUE)))
    md <- as.numeric(sub(".*mu=([^ ]+) f_mu.*", "\\1",
                         grep("==>", dbg, value = TRUE)))
    cat(sprintf(paste0("  rule at logsd %.2f: value %s exact %.4f grad %s;",
                       " sigma per group %s; modes vs Laplace modes max",
                       " diff %s\n"),
                t, format(-v, digits = 8), exact_ll(p, d),
                paste(format(as.numeric(g), digits = 3), collapse = " "),
                if (length(sig)) paste(format(range(sig), digits = 3),
                                       collapse = "..") else "none",
                if (length(md) == length(tp$b)) format(max(abs(md - tp$b)),
                                                       digits = 3) else "-"))
  }
}
cat("DONE\n")

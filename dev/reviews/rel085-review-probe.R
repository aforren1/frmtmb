# Release review of 0.85.0: probes where two lanes' features meet.
#   Rscript dev/reviews/rel085-review-probe.R <part> [lib]
# part A: ranef()/coef() Est.Error on a centered year slope against the
#   standardized twin, x = 2000 + s z (the NEWS design), s = 3, 1, 0.1,
#   0.01; with the route re_cov_ctx() takes.
# part B: the dense limit of route "jc" on a centered fit
#   (options(frmtmb.ranef_dense_max = 500)): the centered fit and its
#   standardized twin, same model.
# part C: smoothsd's refit after slopecenter's route (b) at year ratios
#   2000 / s, s = 1, 0.1, 0.03, a wiggly and a flat smooth, refit on/off.
# part D: cost of route "jc" against the forced sparse route on a
#   centered fit of 3000 groups.
args <- commandArgs(trailingOnly = TRUE)
part <- args[1]
LIB <- if (length(args) > 1) args[2] else "C:/Users/adf44/source/r/rellib-r24"
.libPaths(c(LIB, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
ns <- asNamespace("frmtmb")
warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, class(cnd)[1L])
    invokeRestart("muffleWarning")
  }, message = function(cnd) invokeRestart("muffleMessage"))
  list(value = v, warnings = w)
}
year <- function(seed, s, n_g = 20, per = 15) {
  set.seed(seed)
  g <- factor(rep(seq_len(n_g), each = per))
  n <- n_g * per
  z <- stats::rnorm(n)
  eta <- 0.5 + stats::rnorm(n_g, 0, 0.5)[g] +
    stats::rnorm(n_g, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + stats::rnorm(n))
}
twin <- function(d) {
  m <- mean(d$x); sx <- stats::sd(d$x)
  dz <- d; dz$x <- (d$x - m) / sx
  list(dz = dz, m = m, sx = sx)
}
twin_ref <- function(fz, m, sx, nlev) {
  jc <- ns$get_joint_cov(fz)
  bj <- which(jc$names == "b"); fb <- which(jc$names == "beta")
  A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  re <- t(vapply(seq_len(nlev), function(l)
    sqrt(diag(ns$jc_quad(jc, A, bj[2 * l - 1:0]))), numeric(2)))
  co <- t(vapply(seq_len(nlev), function(l)
    sqrt(diag(ns$jc_quad(jc, cbind(A, A), c(fb, bj[2 * l - 1:0])))),
    numeric(2)))
  list(re = re, co = co)
}
ee <- function(r) unname(r$g[, "Est.Error", ])
rel <- function(a, b) max(abs(a / b - 1))
if (part == "A") {
  cat(sprintf("%-6s %-4s %-6s %-6s %-10s %-10s %-10s %s\n", "s", "seed",
              "route", "cfroot", "ranef", "coef", "fitted", "warnings"))
  for (s in c(3, 1, 0.1, 0.01)) for (seed in 1:2) {
    d <- year(seed, s); tw <- twin(d)
    got <- warns(frm(y ~ x + (1 + x | g), data = d))
    fd <- got$value
    fz <- frm(y ~ x + (1 + x | g), data = tw$dz)
    ctx <- warns(ns$re_cov_ctx(fd))
    rd <- warns(list(re = ee(ranef(fd)), co = ee(coef(fd)),
                     ft = fitted(fd)[, "Est.Error"]))
    ref <- twin_ref(fz, tw$m, tw$sx, nlevels(d$g))
    cat(sprintf("%-6g %-4d %-6s %-6s %-10.2e %-10.2e %-10.2e %s | %s\n", s,
                seed, ctx$value$route,
                !is.null(ns$sdr_joint_of(fd)$cov_fixed_root),
                rel(rd$value$re, ref$re), rel(rd$value$co, ref$co),
                rel(rd$value$ft, fitted(fz)[, "Est.Error"]),
                paste(got$warnings, collapse = ","),
                paste(unique(c(ctx$warnings, rd$warnings)), collapse = ",")))
  }
}
if (part == "B") {
  options(frmtmb.ranef_dense_max = 500L)
  d <- year(1, 1, n_g = 300, per = 6); tw <- twin(d)
  fd <- frm(y ~ x + (1 + x | g), data = d)
  fz <- frm(y ~ x + (1 + x | g), data = tw$dz)
  cat("joint parameters:", length(fd$obj$env$par), "\n")
  for (nm in c("centered year", "standardized twin")) {
    f <- if (nm == "centered year") fd else fz
    r <- warns(ranef(f))
    e <- ee(r$value)
    cat(sprintf("%-18s route %-6s Est.Error NA %d of %d; warnings: %s\n", nm,
                ns$re_cov_ctx(f)$route %||% "NULL", sum(is.na(e)), length(e),
                paste(unique(r$warnings), collapse = ",")))
  }
}
if (part == "C") {
  cat(sprintf("%-5s %-6s %-4s %-5s %-4s %-11s %-6s %-6s %-9s %s\n", "s",
              "smooth", "seed", "refit", "code", "dlogLik", "prefit", "kept",
              "slopeSE", "warnings"))
  for (s in c(1, 0.1, 0.03)) for (sm in c("wiggly", "flat")) for (seed in 1:4) {
    d <- year(seed, s)
    set.seed(100 + seed)
    d$w <- stats::runif(nrow(d))
    if (sm == "wiggly") d$y <- d$y + sin(2 * pi * d$w)
    tw <- twin(d)
    for (on in c(TRUE, FALSE)) {
      ctl <- frmtmb_control(smooth_sd_refit = on)
      got <- warns(frm(y ~ s(w) + x + (1 + x | g), data = d, control = ctl))
      fd <- got$value
      fz <- frm(y ~ s(w) + x + (1 + x | g), data = tw$dz, control = ctl)
      sd_d <- sqrt(diag(vcov(fd))); sd_z <- sqrt(diag(vcov(fz)))
      i <- grep("^x$", names(sd_d))
      cat(sprintf("%-5g %-6s %-4d %-5s %-4s %-11.3e %-6s %-6s %-9.2e %s\n", s,
                  sm, seed, on, fd$opt$convergence,
                  as.numeric(logLik(fd)) - as.numeric(logLik(fz)),
                  !is.null(fd$opt$prefit_point),
                  !is.null(fd$opt$smooth_sd_refit),
                  abs(sd_d[i] * tw$sx / sd_z[i] - 1),
                  paste(unique(got$warnings), collapse = ",")))
    }
  }
}
if (part == "D") {
  d <- year(1, 1, n_g = 3000, per = 4)
  fd <- frm(y ~ x + (1 + x | g), data = d)
  cat("joint parameters:", length(fd$obj$env$par), "\n")
  gc(reset = TRUE)
  t1 <- system.time(r1 <- warns(ranef(fd)))[["elapsed"]]
  m1 <- sum(gc()[, 6])
  cat(sprintf("default: route %s, %.2f s, max used %.0f MB, NA %d, warn %s\n",
              ns$re_cov_ctx(fd)$route, t1, m1, sum(is.na(ee(r1$value))),
              paste(unique(r1$warnings), collapse = ",")))
}
# part E: the same 3000-group centered fit: its twin's ranef() and the
#   forced sparse route (cov_fixed_root and joint_root dropped from a
#   copy of the centered sdreport, as dev/rel085-joint-probe.R part C)
#   against route "jc".
if (part == "E") {
  d <- year(1, 1, n_g = 3000, per = 4); tw <- twin(d)
  fd <- frm(y ~ x + (1 + x | g), data = d)
  fz <- frm(y ~ x + (1 + x | g), data = tw$dz)
  gc(reset = TRUE)
  tz <- system.time(rz <- ranef(fz))[["elapsed"]]
  cat(sprintf("twin: route %s, %.2f s, max used %.0f MB\n",
              ns$re_cov_ctx(fz)$route, tz, sum(gc()[, 6])))
  fc <- fd
  fc$cache <- new.env(parent = emptyenv())
  sdr <- ns$sdr_joint_of(fd)
  sdr$cov_fixed_root <- NULL
  sdr$joint_root <- NULL
  fc$cache$sdr <- sdr
  gc(reset = TRUE)
  ts <- system.time(rs <- ranef(fc))[["elapsed"]]
  cat(sprintf("forced sparse: route %s, %.2f s, max used %.0f MB\n",
              ns$re_cov_ctx(fc)$route, ts, sum(gc()[, 6])))
  rj <- ranef(fd)
  cat(sprintf("sparse vs jc Est.Error max rel %.2e; Estimate identical %s\n",
              rel(ee(rs), ee(rj)),
              identical(rs$g[, "Estimate", ], rj$g[, "Estimate", ])))
}
# part F: first fitted() at 6000 rows on the year design (slopecenter's
#   cost script, that design only), median of 3, for the library given.
if (part == "F") {
  set.seed(1)
  g <- factor(rep(seq_len(400), each = 15)); z <- rnorm(length(g))
  eta <- 0.5 + rnorm(400, 0, 0.5)[g] + rnorm(400, 0, 0.5)[g] * z + 0.3 * z
  d <- data.frame(g = g, x = 2000 + 3 * z, y = eta + rnorm(length(g)))
  el <- function(expr) { t0 <- proc.time()[["elapsed"]]; force(expr)
    proc.time()[["elapsed"]] - t0 }
  for (au in list(NULL, FALSE)) {
    tt <- replicate(3, {
      ctl <- frmtmb_control(autoscale = au)
      f <- NULL
      a <- el(f <- suppressWarnings(frm(y ~ x + (1 + x | g), data = d,
                                         control = ctl)))
      b <- el(suppressWarnings(summary(f)))
      cc <- el(suppressWarnings(fitted(f)))
      c(a, b, cc)
    })
    m <- apply(tt, 1, median)
    cat(sprintf("year n6000 autoscale %-5s frm %.2f | summary %.2f | fitted %.2f\n",
                format(au %||% "NULL"), m[1], m[2], m[3]))
  }
}
cat("PROBE END\n")
# part G: the 3000-group centered fit, split: the centered joint itself
#   (sdr_joint_of()), then ranef() on route "jc", then ranef() with the
#   sparse route forced on the same cache.
if (part == "G") {
  d <- year(1, 1, n_g = 3000, per = 4)
  fd <- frm(y ~ x + (1 + x | g), data = d)
  mb <- function() sum(gc()[, 6])
  gc(reset = TRUE)
  t0 <- system.time(sdr <- ns$sdr_joint_of(fd))[["elapsed"]]
  cat(sprintf("sdr_joint_of(): %.2f s, max used %.0f MB\n", t0, mb()))
  gc(reset = TRUE)
  t1 <- system.time(rj <- ranef(fd))[["elapsed"]]
  cat(sprintf("ranef() route %s: %.2f s, max used %.0f MB\n",
              ns$re_cov_ctx(fd)$route, t1, mb()))
  sdr$cov_fixed_root <- NULL
  sdr$joint_root <- NULL
  fd$cache$sdr <- sdr
  gc(reset = TRUE)
  t2 <- system.time(rs <- ranef(fd))[["elapsed"]]
  cat(sprintf("ranef() route %s: %.2f s, max used %.0f MB; Est.Error rel %.2e\n",
              ns$re_cov_ctx(fd)$route, t2, mb(), rel(ee(rs), ee(rj))))
}
cat("PROBE END\n")
# part H: emmeans() on the 3000-group centered fit: its first call, and
#   on a second fit whose centered joint was formed first.
if (part == "H") {
  d <- year(1, 1, n_g = 3000, per = 4)
  f1 <- frm(y ~ x + (1 + x | g), data = d)
  f2 <- frm(y ~ x + (1 + x | g), data = d)
  te1 <- system.time(e1 <- summary(emmeans::emmeans(f1, ~ x)))[["elapsed"]]
  tj <- system.time(ns$sdr_joint_of(f2))[["elapsed"]]
  te2 <- system.time(e2 <- summary(emmeans::emmeans(f2, ~ x)))[["elapsed"]]
  cat(sprintf("emmeans first %.2f s; sdr_joint_of %.2f s, then emmeans %.2f s; SE equal %s; cov_fixed_root in sdr_of %s\n",
              te1, tj, te2, identical(e1$SE, e2$SE),
              !is.null(ns$sdr_of(f1)$cov_fixed_root)))
}
cat("PROBE END\n")

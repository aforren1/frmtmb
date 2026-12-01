# Merge steps 2 and 3 of the 0.85.0 consolidation, on the merged build
# (rellib-r24): the joint covariance readers of lane parity3's ranef() and
# coef() on a fit with a centered random slope (lane slopecenter), and a
# fit that takes both slopecenter's route (b) and smoothsd's smooth-sd
# refit.
#
#   Rscript dev/rel085-joint-probe.R [part ...]   (A B C D E; default all)
#
# A. ranef() and coef() Est.Error on an autoscaled year slope (ratio 7 and
#    70, seeds 1 to 3) against a standardized twin, mapped exactly
#    (b = A b'), with the route re_cov_ctx() takes.
# B. The same fits above joint_root_limit() (options(frmtmb.joint_root_max
#    = 10)): route, warnings, and Est.Error against the twin.
# C. The sparse route on a centered fit, forced (cov_fixed_root and
#    joint_root removed from a copy's sdreport): the centered solves
#    (V = K Qc^-1 K', the consolidation's route) against the mapped Q's
#    Cholesky (parity3's own), both against the twin.
# D. An s() smooth beside an autoscaled random slope: the fit's code,
#    logLik, fixed-effect SEs and fitted() SEs against the standardized
#    twin, with smooth_sd_refit on and off, and whether route (b)'s
#    prefit_point survives the refit.
# E. emmeans() on a centered fit before and after another reader filled
#    the centered joint: the same SE either way.
LIB <- "C:/Users/adf44/source/r/rellib-r24"
.libPaths(c(LIB, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "\n")
parts <- commandArgs(trailingOnly = TRUE)
if (!length(parts)) parts <- c("A", "B", "C", "D", "E")
ns <- asNamespace("frmtmb")
year <- function(seed, ratio, n_g = 20, per = 15) {
  set.seed(seed)
  g <- factor(rep(seq_len(n_g), each = per))
  n <- n_g * per
  z <- stats::rnorm(n)
  eta <- 0.5 + stats::rnorm(n_g, 0, 0.5)[g] +
    stats::rnorm(n_g, 0, 0.5)[g] * z + 0.3 * z
  s <- 1
  data.frame(g = g, x = ratio * s + s * z, z0 = z, y = eta + stats::rnorm(n))
}
warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, class(cnd)[1L])
    invokeRestart("muffleWarning")
  }, message = function(cnd) invokeRestart("muffleMessage"))
  list(value = v, warnings = w)
}
# the twin's Est.Error of ranef() (b) and coef() (beta + b), in x's units
twin_ref <- function(fz, m, sx, nlev) {
  jc <- ns$get_joint_cov(fz)
  bj <- which(jc$names == "b")
  fb <- which(jc$names == "beta")
  A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  re <- t(vapply(seq_len(nlev), function(l) {
    sqrt(diag(ns$jc_quad(jc, A, bj[2 * l - 1:0])))
  }, numeric(2)))
  co <- t(vapply(seq_len(nlev), function(l) {
    sqrt(diag(ns$jc_quad(jc, cbind(A, A), c(fb, bj[2 * l - 1:0]))))
  }, numeric(2)))
  list(re = re, co = co)
}
ee <- function(fit, what = c("ranef", "coef")) {
  what <- match.arg(what)
  r <- if (what == "ranef") ranef(fit)$g else coef(fit)$g
  unname(r[, "Est.Error", ])
}
fit_pair <- function(d) {
  m <- mean(d$x)
  sx <- stats::sd(d$x)
  dz <- d
  dz$x <- (d$x - m) / sx
  got <- warns(frm(y ~ x + (1 + x | g), data = d))
  fz <- frm(y ~ x + (1 + x | g), data = dz)
  list(fd = got$value, fit_warn = got$warnings, fz = fz, m = m, sx = sx,
       d = d, nlev = nlevels(d$g))
}
rel <- function(a, b) max(abs(a / b - 1))
if ("A" %in% parts || "B" %in% parts) {
  for (part in intersect(c("A", "B"), parts)) {
    cat("\n== part", part, if (part == "B") "(joint_root_max = 10)", "\n")
    cat(sprintf("%-6s %-5s %-6s %-9s %-9s %-10s %-10s %s\n", "ratio", "seed",
                "route", "centered", "cfroot", "ranef rel", "coef rel",
                "warnings (fit | read)"))
    for (ratio in c(7, 70, 700, 7000)) for (seed in 1:3) {
      if (part == "B") old <- options(frmtmb.joint_root_max = 10)
      p <- fit_pair(year(seed, ratio))
      ctx <- warns(ns$re_cov_ctx(p$fd))
      sdr <- ns$sdr_of(p$fd)
      rd <- warns(list(re = ee(p$fd, "ranef"), co = ee(p$fd, "coef")))
      if (part == "B") options(old)
      tw <- twin_ref(p$fz, p$m, p$sx, p$nlev)
      cat(sprintf("%-6g %-5d %-6s %-9s %-9s %-10.2e %-10.2e %s | %s\n", ratio,
                  seed, ctx$value$route, !is.null(sdr$joint_center),
                  !is.null(sdr$cov_fixed_root), rel(rd$value$re, tw$re),
                  rel(rd$value$co, tw$co),
                  paste(p$fit_warn, collapse = ","),
                  paste(unique(c(ctx$warnings, rd$warnings)), collapse = ",")))
    }
  }
}
if ("C" %in% parts) {
  cat("\n== part C: the sparse route forced on a centered fit\n")
  cat(sprintf("%-6s %-5s %-12s %-12s %-12s\n", "ratio", "seed",
              "centered K", "mapped Q", "jc route"))
  for (ratio in c(7, 70, 700, 7000)) for (seed in 1:3) {
    p <- fit_pair(year(seed, ratio))
    tw <- twin_ref(p$fz, p$m, p$sx, p$nlev)
    jcr <- ee(p$fd, "ranef")
    sdr <- ns$sdr_joint_of(p$fd)
    stopifnot(!is.null(sdr$joint_center))
    sdr$cov_fixed_root <- NULL
    sdr$joint_root <- NULL
    p$fd$cache$sdr <- sdr
    ctx <- ns$re_cov_ctx(p$fd)
    stopifnot(identical(ctx$route, "sparse"), !is.null(ctx$K))
    # every mode on its own: the Est.Error of ranef()
    nb <- sum(ctx$names == "b")
    G <- Matrix::sparseMatrix(i = seq_len(nb), j = which(ctx$names == "b"),
                              x = 1, dims = c(nb, length(ctx$names)))
    vk <- ns$re_sparse_rowvar(ctx, G)
    ctx0 <- ctx
    ctx0$K <- NULL
    Q <- methods::as(ns$joint_precision(p$fd), "CsparseMatrix")
    ctx0$L <- Matrix::Cholesky(Q, LDL = FALSE)
    vq <- ns$re_sparse_rowvar(ctx0, G)
    # the order of the modes is level-major, (Intercept, x) per level
    ref <- as.vector(t(tw$re))
    cat(sprintf("%-6g %-5d %-12.2e %-12.2e %-12.2e\n", ratio, seed,
                rel(sqrt(vk), ref), rel(sqrt(vq), ref),
                rel(as.vector(t(jcr)), ref)))
  }
}
if ("D" %in% parts) {
  cat("\n== part D: s() beside an autoscaled random slope\n")
  cat(sprintf("%-6s %-5s %-5s %-5s %-12s %-10s %-10s %-6s %s\n", "ratio",
              "seed", "sdr", "code", "dlogLik", "fixef SE", "fitted SE",
              "prefit", "warnings"))
  for (ratio in c(7, 70)) for (seed in 1:3) for (on in c(TRUE, FALSE)) {
    d <- year(seed, ratio)
    set.seed(100 + seed)
    d$w <- stats::runif(nrow(d))
    d$y <- d$y + sin(2 * pi * d$w)
    m <- mean(d$x)
    sx <- stats::sd(d$x)
    dz <- d
    dz$x <- (d$x - m) / sx
    ctl <- frmtmb_control(smooth_sd_refit = on)
    got <- warns(frm(y ~ s(w) + x + (1 + x | g), data = d, control = ctl))
    fd <- got$value
    fz <- frm(y ~ s(w) + x + (1 + x | g), data = dz, control = ctl)
    sd_d <- sqrt(diag(vcov(fd)))
    sd_z <- sqrt(diag(vcov(fz)))
    i <- grep("^x$", names(sd_d))
    fs <- fitted(fd)[, "Est.Error"] / fitted(fz)[, "Est.Error"]
    cat(sprintf("%-6g %-5d %-5s %-5s %-12.3e %-10.2e %-10.2e %-6s %s\n",
                ratio, seed, on, fd$opt$convergence,
                as.numeric(logLik(fd)) - as.numeric(logLik(fz)),
                abs(sd_d[i] * sx / sd_z[i] - 1), max(abs(fs - 1)),
                !is.null(fd$opt$prefit_point),
                paste(got$warnings, collapse = ",")))
  }
}
if ("E" %in% parts) {
  cat("\n== part E: emmeans() before and after another joint reader\n")
  for (ratio in c(7, 70)) {
    d <- year(1, ratio)
    f1 <- frm(y ~ x + (1 + x | g), data = d)
    f2 <- frm(y ~ x + (1 + x | g), data = d)
    e1 <- summary(emmeans::emmeans(f1, ~ x))$SE
    invisible(fitted(f2))
    e2 <- summary(emmeans::emmeans(f2, ~ x))$SE
    cat(sprintf("ratio %g: emmeans SE first %.10g, after fitted() %.10g, identical %s\n",
                ratio, e1, e2, identical(e1, e2)))
  }
}
cat("PROBE END\n")

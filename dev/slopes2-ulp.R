# Lane slopes2: the new assertions over roundings, y * (1 + 2e-15 k),
# k = 0..20. (a) test-autoscale.R's starts test: the default at the best
# of three fits, quiet, with the starts message; the absent case with no
# message and identical to autoscale = FALSE.
# (b) test-slope-center.R's route above the dense limit
# (joint_root_max = 10, seed 12, s = 0.03 and 3): sparse, quiet, fitted()
# SEs within 1e-6 of the twin's as a ratio.
# Usage: Rscript dev/slopes2-ulp.R <lib|base> [label]
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("label", if (length(a) > 1) a[2] else "", "lib:",
    dirname(find.package("frmtmb")), "BLAS:", extSoftVersion()[["BLAS"]],
    "LAPACK:", La_library(), "\n")
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
bulk_data <- function(seed, kind) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.5)
  b1 <- stats::rnorm(20, 0, 0.5)
  y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + stats::rnorm(300)
  x <- if (kind == "dose") 5 + 0.1 * z else 2000 + 3 * z
  if (kind == "dose") x[c(7, 150, 290)] <- 50 else x[seq_len(300) %% 10 < 3] <- 0
  data.frame(g = g, x = x, y = y)
}
cond <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, substr(conditionMessage(x), 1, 70))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
ks <- 0:20
# fix round: test-autoscale.R's "a random slope's fit is the best of its
# starts", over roundings: the plain fit short of the best of three fits,
# the default within 1e-8 of that best as a ratio, quiet, with the
# frmtmb_autoscale_starts message; the absent case identical to FALSE
best_of <- function(form, d) {
  tw <- list(d, d, d)
  tw[[2]]$x <- (d$x - mean(d$x)) / stats::sd(d$x)
  tw[[3]]$x <- (d$x - stats::median(d$x)) / stats::mad(d$x)
  vapply(seq_along(tw), function(k) {
    ctl <- frmtmb_control(autoscale = if (k == 1L) FALSE)
    as.numeric(logLik(suppressWarnings(suppressMessages(
      frm(form, data = tw[[k]], control = ctl)))))
  }, 0)
}
for (case in list(list("dose", 2, y ~ x + (1 + x | g), 0),
                  list("year", 20, y ~ 1 + (1 + x | g), 0),
                  list("dose", 1, y ~ x + (1 + x | g), 5))) {
  ok <- c(short = 0, quiet = 0, msg = 0, best = 0)
  worst <- 0
  for (k in ks) {
    d <- bulk_data(case[[2]], case[[1]])
    d$x <- d$x - case[[4]]
    d$y <- d$y * (1 + 2e-15 * k)
    ll <- best_of(case[[3]], d)
    m <- 0L
    w <- character(0)
    fd <- withCallingHandlers(frm(case[[3]], data = d),
      warning = function(x) {
        w <<- c(w, conditionMessage(x))
        invokeRestart("muffleWarning")
      }, message = function(x) {
        if (inherits(x, "frmtmb_autoscale_starts")) m <<- m + 1L
        invokeRestart("muffleMessage")
      })
    r <- (max(ll) - as.numeric(logLik(fd))) / abs(max(ll))
    worst <- max(worst, r)
    ok <- ok + c((max(ll) - ll[1]) / abs(max(ll)) > 1e-6, !length(w),
                 m == 1L, r < 1e-8)
  }
  cat(sprintf("starts %-4s seed %2d shift %g: plain short %d, quiet %d, message %d, at the best %d of %d; largest %.2e\n",
              case[[1]], case[[2]], case[[4]], ok[1], ok[2], ok[3], ok[4],
              length(ks), worst))
}
ok <- c(nomsg = 0, same = 0)
for (k in ks) {
  d <- bulk_data(1, "dose")
  d$x <- (d$x - 5) * 10
  d$x[c(7, 150, 290)] <- c(-0.626, 0.184, -0.836)
  d$y <- d$y * (1 + 2e-15 * k)
  m <- 0L
  fd <- withCallingHandlers(frm(y ~ x + (1 + x | g), data = d),
    message = function(x) {
      if (inherits(x, "frmtmb_autoscale_starts")) m <<- m + 1L
      invokeRestart("muffleMessage")
    })
  ff <- suppressMessages(frm(y ~ x + (1 + x | g), data = d,
                             control = frmtmb_control(autoscale = FALSE)))
  ok <- ok + c(m == 0L, identical(fd$opt$par, ff$opt$par))
}
cat(sprintf("absent case: no message %d, identical to FALSE %d of %d\n",
            ok[1], ok[2], length(ks)))
for (s in c(0.03, 3)) {
  ok <- c(sparse = 0, quiet = 0, se = 0)
  worst <- 0
  for (k in ks) {
    d <- year_data(12, s)
    d$y <- d$y * (1 + 2e-15 * k)
    dz <- d
    dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
    fz <- suppressMessages(frm(y ~ x + (1 + x | g), data = dz))
    old <- options(frmtmb.joint_root_max = 10L)
    f3 <- suppressMessages(frm(y ~ x + (1 + x | g), data = d))
    e3 <- cond(fitted(f3)[, "Est.Error"])
    sp <- ns$jc_is_sparse(ns$get_joint_cov(f3))
    options(old)
    r <- max(abs(e3$v / fitted(fz)[, "Est.Error"] - 1))
    worst <- max(worst, r)
    ok <- ok + c(sp, !length(e3$w), r < 1e-6)
  }
  cat(sprintf("above the limit s %-4g: sparse %d, quiet %d, SE within 1e-6 %d of %d; largest %.2e\n",
              s, ok[1], ok[2], ok[3], length(ks), worst))
}
cat("END\n")

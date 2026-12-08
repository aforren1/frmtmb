# smooth_sd_start() with the objective NaN at the far run-down start only,
# on y ~ exp(B), B ~ s(x1) + s(x2) at y * 1000 (the F11 data), where the
# far start is 10 below log(scale) and the retries at 2 and 5 below it
# lie above the stop: clamped to the stop, a retry read a tie and sent
# the run up.
#   Rscript dev/silent3-ssr.R <before|after> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
for (seed in seeds) {
  set.seed(seed)
  d <- NULL
  utils::capture.output(d <- suppressMessages(
    mgcv::gamSim(eg = 6, n = 200, verbose = FALSE)))
  d$z <- stats::runif(nrow(d))
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  d$g8 <- factor(sample(letters[1:8], nrow(d), TRUE))
  d$gr <- factor(rep(1:20, length.out = nrow(d)))
  d$y <- d$y + 0.6 * stats::rnorm(20)[d$gr]
  d$y <- 1000 * exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
    exp(stats::rnorm(nrow(d), 0, 0.05))
  fit <- suppressWarnings(frm(bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE),
                              data = d,
                              control = frmtmb_control(smooth_sd_refit = FALSE)))
  p <- fit$opt$par
  ks <- ns$smooth_sd_theta(fit)
  thpos <- which(ns$outer_par_map(fit)$comp == "theta")
  for (k in ks) {
    j <- thpos[k]
    sc <- ns$se_sd_scale(fit, k)
    far <- max(log(sc) - ns$se_sd_far, -Inf)
    if (far >= p[j]) next
    nan_far <- list(fn = function(x) {
      if (isTRUE(abs(x[j] - far) < 1e-12)) NaN else fit$obj$fn(x)
    })
    tol <- fit$control$grad_tol
    lo <- rep_len(-Inf, length(p))
    hi <- rep_len(Inf, length(p))
    sv <- ns$obj_state_save(fit$obj)
    q <- ns$smooth_sd_start(nan_far, p, j, sc, fit$opt$objective, lo, hi,
                            tol)
    ns$obj_state_restore(fit$obj, sv)
    o <- ns$optimize_obj(fit$obj, fit$control, fit$cache$bounds,
                         fit$par_units, start_par = q)
    ns$obj_state_restore(fit$obj, sv)
    cat(sprintf(paste("RESULT %s seed %d theta %d: stop %.3f log(scale)",
                      "%.3f far %.3f | start %.3f (%s) | run ends %.6g",
                      "below the stop\n"),
                arm, seed, k, p[j], log(sc), far, q[j],
                if (q[j] < p[j]) "down" else "up",
                fit$opt$objective - o$objective))
  }
}

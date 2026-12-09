# Scratch (lane dcorpus, helper a): the huber g4 design of
# dev/reviews/wcheck2-review-al.R (c5198119), seeds 1 to 10: code,
# warnings, logLik and a fresh object's value at the fit's parameters.
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
mk <- function(seed) {
  set.seed(seed)
  n <- 80
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / 4), each = 4)))
  u <- rnorm(n / 4, 0, 0.7)[as.integer(d$g)]
  d$y <- 1 + 0.5 * d$x + u + rnorm(n)
  d
}
for (s in 1:10) {
  d <- mk(20261113 + s)
  cap <- fc_capture(frm(y ~ x + (1 | g), family = huber(), data = d))
  fit <- cap$value
  ob <- suppressWarnings(suppressMessages(frm(y ~ x + (1 | g),
    family = huber(), data = d, dry_run = "objective")))
  obj <- if (!is.null(ob$obj)) ob$obj else ob
  fresh <- -obj$fn(fit$opt$par)
  cat(sprintf("seed %2d conv %d logLik %.6f fresh %.6f own %.6f | %s\n", s,
              fit$opt$convergence, as.numeric(logLik(fit)), fresh,
              -fit$obj$fn(fit$opt$par), paste(unique(cap$wcls),
                                               collapse = ";")))
}

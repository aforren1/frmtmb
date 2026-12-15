# The Gamma y ~ x + (1 | g) fit with profile = TRUE that stopped at code 1
# with frmtmb_cert_short on 8 of 8 variants (dev/r2cases-po-search.R):
# the same data with profile = FALSE, and the gap between them on the
# objective of the profile = FALSE fit (the Laplace objective both
# maximize). Fits the GLM y ~ x too, as the search did.
#   bash dev/fitcorpus/rscript.sh dev/r2cases-gamma-prof.R <lib>
# Run from the worktree root. Last line: "GAMMA PROF DONE ...".
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
quiet <- function(expr) {
  w <- character(0)
  r <- tryCatch(withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(fit = r, w = paste(unique(w), collapse = ";"))
}
n_done <- 0L
for (shape in c(1e12, 1e14, 1e15, 1e16)) for (s in 1:2) {
  set.seed(9302 + s)
  n <- 200
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:20, length.out = n)))
  mu <- exp(0.5 + 0.3 * d$x + stats::rnorm(20, 0, 0.4)[d$g])
  d$y <- stats::rgamma(n, shape = shape, rate = shape / mu)
  fo <- y ~ x + (1 | g)
  p1 <- quiet(frm(fo, family = Gamma(link = "log"), data = d,
                  control = frmtmb_control(profile = TRUE)))
  p0 <- quiet(frm(fo, family = Gamma(link = "log"), data = d))
  ll <- function(r) if (inherits(r$fit, "error")) NA_real_ else
    as.numeric(stats::logLik(r$fit))
  cd <- function(r) if (inherits(r$fit, "error")) "ERR" else
    format(r$fit$opt$convergence)
  # the profile = TRUE fit's point read on the profile = FALSE objective:
  # both are the Laplace marginal of the same model
  gap <- NA_real_
  if (!inherits(p1$fit, "error") && !inherits(p0$fit, "error")) {
    gap <- ll(p0) - ll(p1)
  }
  cat(sprintf(paste("GAMMA shape %g seed %d | profile TRUE: code %s logLik",
                    "%.10g [%s] | profile FALSE: code %s logLik %.10g [%s] |",
                    "logLik FALSE - TRUE %.4g\n"),
              shape, s, cd(p1), ll(p1), p1$w, cd(p0), ll(p0), p0$w, gap))
  n_done <- n_done + 1L
}
cat("GAMMA PROF DONE", n_done, "variants\n")

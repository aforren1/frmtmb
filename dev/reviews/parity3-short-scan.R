# Short check of lane parity3, fix round 1, (2b): fits whose covariance
# differs from Q^-1 without a lost SE or a held factor. re_cov_ctx()
# sends a fit to the sparse route when se_lost is empty and
# cov_fixed_root is NULL; get_joint_cov() repairs whenever
# cov_fixed_prop is set (joint_cov_repair()) and reads joint_root when
# sdr_unwhiten() kept one. This scans fits for those flags and, on each
# fit that takes the sparse route with either flag, compares the sparse
# route with the dense one (same replacement of re_cov_ctx() as
# parity3-short-route.R). Also the REML whitened design at degrees 7 to 9.
#   Rscript dev/reviews/parity3-short-scan.R > \
#     dev/reviews/parity3-short-scan.txt 2>&1
src <- readLines(
  "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews/parity3-short-route.R")
eval(parse(text = src[1:(grep("^data\\(\"sleepstudy", src) - 1)]))
scan_one <- function(label, fit) {
  if (inherits(fit, "error")) {
    cat(sprintf("%-26s FIT ERROR %s\n", label,
                substr(conditionMessage(fit), 1, 90)))
    return(invisible())
  }
  sdr <- get("sdr_of", ns)(fit)
  route <- tryCatch(orig_ctx(fit)$route %||% "NULL",
                    error = function(e) paste("ERROR", conditionMessage(e)))
  odd <- identical(route, "sparse") &&
    (!is.null(sdr$cov_fixed_prop) || !is.null(sdr$joint_root))
  if (odd) compare(paste(label, "*"), fit) else
    cat(sprintf("%-26s route %-6s %s\n", label, route, flags(fit)))
}
set.seed(77)
for (deg in 5:8) for (rng in c(1, 10, 30)) {
  n <- 200
  g <- factor(rep(1:20, each = 10))
  x <- runif(n, 0, rng)
  y <- 1 + 0.3 * x / rng - 0.2 * (x / rng)^2 + rnorm(20, 0, 0.5)[g] +
    rnorm(n, 0, 0.4)
  d <- data.frame(x, y, g, yb = rbinom(n, 1, plogis(y - 1)))
  f <- bf(y ~ poly(x, deg, raw = TRUE) + (1 | g))
  environment(f$formula) <- environment()
  scan_one(sprintf("ML  deg %d x in [0,%d]", deg, rng),
           fitq(bf(stats::as.formula(sprintf(
             "y ~ poly(x, %d, raw = TRUE) + (1 | g)", deg))),
             family = gaussian(), data = d))
  scan_one(sprintf("REML deg %d x in [0,%d]", deg, rng),
           fitq(bf(stats::as.formula(sprintf(
             "y ~ poly(x, %d, raw = TRUE) + (1 | g)", deg))),
             family = gaussian(), data = d, REML = TRUE))
  if (deg <= 6) {
    scan_one(sprintf("bern deg %d x in [0,%d]", deg, rng),
             fitq(bf(stats::as.formula(sprintf(
               "yb ~ poly(x, %d, raw = TRUE) + (1 | g)", deg))),
               family = bernoulli(), data = d))
  }
}
# mixed scales and a few other designs
set.seed(78)
n <- 300
g <- factor(rep(1:30, each = 10))
d2 <- data.frame(g, x1 = rnorm(n) * 1e4, x2 = rnorm(n) * 1e-3,
                 x3 = rnorm(n))
d2$y <- 1 + 2e-4 * d2$x1 + 300 * d2$x2 + 0.3 * d2$x3 +
  rnorm(30, 0, 0.6)[g] + rnorm(n)
d2$cnt <- rpois(n, exp(0.5 + 0.3 * d2$x3 + rnorm(30, 0, 0.4)[g]))
scan_one("gaussian mixed scales", fitq(bf(y ~ x1 + x2 + x3 + (1 + x3 | g)),
                                       family = gaussian(), data = d2))
scan_one("poisson mixed scales", fitq(bf(cnt ~ x1 + x2 + x3 + (1 | g)),
                                      family = poisson(), data = d2))
scan_one("negbin (1|g)", fitq(bf(cnt ~ x3 + (1 | g)),
                              family = negbinomial(), data = d2))
scan_one("student (1|g)", fitq(bf(y ~ x3 + (1 | g)), family = student(),
                               data = d2))
cat("done\n")

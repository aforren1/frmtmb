# Merge step 2 of the 0.88.0 consolidation: a latent ar(cov = TRUE)
# block at its limit (held there, se_null_drop_held()) beside a random
# slope on a column far from zero (yr = 2000 + 3 z, centered exactly, the
# multi-start's case, held sparse in centered coordinates). Per fit: the
# joint covariance's route, whether the outer covariance was repaired
# (cov_fixed_prop), the lost parameters and reasons, and the in-sample
# fitted() SEs against the twin fitted on the standardized column (the
# same model; its predictions do not depend on the column's affine map),
# whose fit takes no centering.
#   Rscript dev/rel088-ms2-heldcenter.R <lib> [seeds]
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
seeds <- if (length(args) > 1) eval(parse(text = args[2])) else 1:3
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), " brms",
    format(packageVersion("brms")), " mice", format(packageVersion("mice")),
    "\n")
ns <- asNamespace("frmtmb")
q <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr,
    warning = function(c) {
      w <<- c(w, class(c)[1])
      invokeRestart("muffleWarning")
    }, message = function(c) invokeRestart("muffleMessage"))
  list(v = v, w = unique(w))
}
dat <- function(seed, design) {
  set.seed(seed)
  if (design == "osa") {
    d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, each = 10)))
    d$t <- rep(1:10, 20)
    z <- stats::rnorm(200)
    d$yr <- 2000 + 3 * z
    d$bin <- stats::rbinom(200, 1, stats::plogis(
      0.2 + 0.4 * d$x + stats::rnorm(20, 0, 0.6)[d$g] +
        stats::rnorm(20, 0, 0.3)[d$g] * z))
  } else {
    d <- expand.grid(t = 1:5, g = factor(1:30))
    d <- d[order(d$g, d$t), ]
    n <- nrow(d)
    d$x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    d$yr <- 2000 + 3 * z
    e <- as.vector(replicate(30, stats::arima.sim(list(ar = 0.5), 5,
                                                  sd = 0.5)))
    d$bin <- stats::rbinom(n, 1, stats::plogis(
      0.4 * d$x + e + stats::rnorm(30, 0, 0.3)[d$g] * z))
  }
  d
}
fm <- bin ~ x + (1 + yr | g) + ar(t, g, cov = TRUE)
for (design in c("osa", "lrb")) {
  for (seed in seeds) {
    d <- dat(seed, design)
    dz <- d
    dz$yr <- (d$yr - mean(d$yr)) / stats::sd(d$yr)
    a <- tryCatch(q(frm(fm, family = bernoulli(), data = d)),
                  error = function(e) list(err = conditionMessage(e)))
    b <- tryCatch(q(frm(fm, family = bernoulli(), data = dz)),
                  error = function(e) list(err = conditionMessage(e)))
    if (!is.null(a$err) || !is.null(b$err)) {
      cat(sprintf("%s seed %d ERROR raw [%s] std [%s]\n", design, seed,
                  a$err %||% "", b$err %||% ""))
      next
    }
    fa <- a$v
    fb <- b$v
    sa <- ns$sdr_of(fa)
    sb <- ns$sdr_of(fb)
    jc <- ns$get_joint_cov(fa)
    pa <- q(fitted(fa))
    pb <- q(fitted(fb))
    ea <- pa$v[, "Est.Error"]
    eb <- pb$v[, "Est.Error"]
    r <- ea / eb
    cat(sprintf(
      "%s seed %d raw: logLik %.6f center %s V %s repaired %s held-null %d lost [%s] fitwarn [%s]\n",
      design, seed, as.numeric(logLik(fa)),
      tryCatch(ns$jcs_center_wanted(fa), error = function(e) NA),
      class(jc$V)[1], !is.null(sa$cov_fixed_prop), NCOL(jc$null),
      paste(names(sa$se_lost), sa$se_lost, collapse = " "),
      paste(a$w, collapse = ",")))
    cat(sprintf(
      "%s seed %d std: logLik %.6f lost [%s] fitwarn [%s]\n",
      design, seed, as.numeric(logLik(fb)),
      paste(names(sb$se_lost), sb$se_lost, collapse = " "),
      paste(b$w, collapse = ",")))
    cat(sprintf(
      "   fitted SE raw/std: NaN %d vs %d of %d; ratio range %s; warn raw [%s] std [%s]\n",
      sum(is.nan(ea)), sum(is.nan(eb)), length(ea),
      paste(sprintf("%.6f", range(r, na.rm = TRUE)), collapse = " to "),
      paste(pa$w, collapse = ","), paste(pb$w, collapse = ",")))
  }
}
cat("MS2 DONE\n")

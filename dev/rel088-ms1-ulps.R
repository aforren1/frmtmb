# Merge step 1: the centered-slope alias test's assertions over 20
# roundings of the response, y * (1 + 2e-15 k), k = 0..19, seeds 1 and 2,
# with autoscale = FALSE (held sparse in centered coordinates). Prints
# per draw the route, the one-term and both-term SE verdicts, and every
# fit warning's text.
#   Rscript dev/rel088-ms1-ulps.R <lib> [seeds]
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
seeds <- if (length(args) > 1) eval(parse(text = args[2])) else 1:2
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), " brms",
    format(packageVersion("brms")), " mice", format(packageVersion("mice")),
    "\n")
ns <- asNamespace("frmtmb")
dat <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, g2 = factor(paste0("h", as.integer(g))),
             x = 2000 + 3 * z, y = eta + stats::rnorm(300))
}
lost <- function(expr) {
  n <- 0L
  o <- 0L
  val <- withCallingHandlers(expr,
    frmtmb_se_lost_prediction = function(c) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    },
    warning = function(c) {
      o <<- o + 1L
      invokeRestart("muffleWarning")
    })
  list(value = val, n = n, o = o)
}
allw <- character(0)
bad <- 0L
tot <- 0L
for (seed in seeds) {
  d0 <- dat(seed)
  nd <- d0[c(1, 16, 31, 46), ]
  for (k in 0:19) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    w <- character(0)
    f <- withCallingHandlers(
      frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = d,
          control = frmtmb_control(autoscale = FALSE)),
      warning = function(c) {
        w <<- c(w, conditionMessage(c))
        invokeRestart("muffleWarning")
      }, message = function(c) invokeRestart("muffleMessage"))
    allw <- c(allw, w)
    cls <- class(ns$get_joint_cov(f)$V)[1]
    one <- lost(fitted(f, newdata = nd, re_formula = ~ (1 + x | g)))
    both <- lost(fitted(f, newdata = nd))
    ok <- cls == "frm_joint_sparse" &&
      all(is.nan(one$value[, "Est.Error"])) && one$n == 1L &&
      one$o == 0L && all(is.finite(both$value[, "Est.Error"])) &&
      both$n == 0L && both$o == 0L
    tot <- tot + 1L
    if (!ok) bad <- bad + 1L
    cat(sprintf("seed %d k %2d %s one NaN %s n %d o %d both finite %s n %d o %d nwarn %d %s\n",
                seed, k, cls, all(is.nan(one$value[, "Est.Error"])), one$n,
                one$o, all(is.finite(both$value[, "Est.Error"])), both$n,
                both$o, length(w), if (ok) "OK" else "BAD"))
  }
}
cat("fit warnings (unique):\n")
for (u in unique(allw)) cat("  ", substr(u, 1, 160), "\n")
cat(sprintf("ULPS draws %d bad %d\n", tot, bad))

# Review of lane seremeas: the bernoulli ar(t, g, cov = TRUE) fits at the
# ar limit. How many directions are flat (reference: Richardson Hessian
# of the AD gradient), which ones each arm drops (sdr$se_null), and
# fitted() SEs against the (1 | g) model, which the boundary message says
# the data read as.
#   Rscript dev/reviews/seremeas-rv-2.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/rellib-r28" else
              "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
q <- function(expr) suppressMessages(suppressWarnings(expr))
lrb_data <- function() {
  set.seed(167)
  d <- expand.grid(t = 1:5, g = factor(1:30))
  d <- d[order(d$g, d$t), ]
  n <- nrow(d)
  d$x <- stats::rnorm(n)
  e <- as.vector(replicate(30, stats::arima.sim(list(ar = 0.5), 5, sd = 0.5)))
  eta <- 0.8 + 0.4 * d$x + e
  d$count <- stats::rpois(n, exp(eta))
  d$bin <- stats::rbinom(n, 1, stats::plogis(eta - 0.8))
  d
}
osa_data <- function() {
  set.seed(1)
  d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, each = 10)))
  d$t <- rep(1:10, 20)
  d$bin <- stats::rbinom(200, 1, stats::plogis(0.2 + 0.4 * d$x +
                                                 stats::rnorm(20, 0, 0.6)[d$g]))
  d
}
one <- function(label, d) {
  cat("== DATA", label, "\n")
  fa <- q(frm(bin ~ x + ar(t, g, cov = TRUE), family = bernoulli(), data = d))
  fg <- q(frm(bin ~ x + (1 | g), family = bernoulli(), data = d))
  s <- frmtmb:::sdr_of(fa)
  cat("  ar objective", sprintf("%.12g", fa$opt$objective),
      " (1|g) objective", sprintf("%.12g", fg$opt$objective), "\n")
  cat("  ar par", sprintf("%.6g", fa$opt$par), "\n")
  cat("  lost [", paste(names(s$se_lost), s$se_lost), "]\n")
  cat("  se_null cols", NCOL(s$se_null), "\n")
  if (!is.null(s$se_null)) print(signif(s$se_null, 4))
  H <- numDeriv::jacobian(function(x) as.numeric(fa$obj$gr(x)), fa$opt$par,
                          method = "Richardson")
  H <- (H + t(H)) / 2
  ee <- eigen(H, symmetric = TRUE)
  cat("  ref eigenvalues", sprintf("%.4e", ee$values), "\n")
  cat("  ref null eigenvector", sprintf("%.5f", ee$vectors[, length(ee$values)]), "\n")
  fa$obj$fn(fa$opt$par)
  a <- q(fitted(fa))
  g <- q(fitted(fg))
  cat("  fitted Estimate ar[1:4]", sprintf("%.5f", a[1:4, "Estimate"]),
      " (1|g)", sprintf("%.5f", g[1:4, "Estimate"]), "\n")
  cat("  fitted Est.Error ar[1:4]", sprintf("%.5f", a[1:4, "Est.Error"]),
      " (1|g)", sprintf("%.5f", g[1:4, "Est.Error"]), "\n")
  cat("  fitted Est.Error NaN ar", sum(is.nan(a[, "Est.Error"])), "of", nrow(a),
      "; ratio ar/(1|g) range",
      sprintf("%.4f", range(a[, "Est.Error"] / g[, "Est.Error"], na.rm = TRUE)), "\n")
  nd <- data.frame(t = 1:5, g = factor(rep("new", 5L)), x = 0)
  an <- q(fitted(fa, newdata = nd, allow_new_levels = TRUE))
  gn <- q(fitted(fg, newdata = nd, allow_new_levels = TRUE))
  cat("  new-group Est.Error ar", sprintf("%.5f", an[, "Est.Error"]),
      " (1|g)", sprintf("%.5f", gn[, "Est.Error"]), "\n")
  fx <- q(fixef(fa))
  cat("  fixef Est.Error ar", sprintf("%.6f", fx[, "Est.Error"]),
      " (1|g)", sprintf("%.6f", q(fixef(fg))[, "Est.Error"]), "\n")
  sm <- q(summary(fa))
  cat("  VarCorr-ish (1|g) sd", sprintf("%.5f", exp(fg$opt$par[3])), "\n")
}
one("lrb (test-latres-brms.R)", lrb_data())
one("osa (test-osa-cdf.R)", osa_data())
cat("DONE\n")

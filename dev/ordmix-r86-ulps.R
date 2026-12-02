# Lane ordmix (round of 2026-11-30): do the new assertions of
# test-ordinal-mixture.R hold on every rounding? Each data set is moved
# by a few ulps, x * (1 + 2e-15 * k) for k = 1..20, and the assertion is
# evaluated as the test does.
#   5653: "constant weights do not move the optimizer's stop": the
#         per-unit logLik at weights 1/1000 (cum_sratio, seed 2,
#         n = 1000, default) and 1/500 (cum_cum, omx_wdata(3, 500),
#         starts = 0) within 1e-8 of weights 1's, relative.
#   5582: "a fit whose standard-error check waits still tests its
#         thresholds" (cum_sratio, (1 | g), seed 38): a flat threshold
#         said once at the fit or summary(), and, with the check made to
#         wait, said at the first summary() iff flat.
#   Rscript dev/ordmix-r86-ulps.R <arm> <part> <out.txt>
args <- commandArgs(trailingOnly = TRUE)
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (args[1] == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
part <- args[2]
sink(args[3], split = TRUE)
cat("lib:", find.package("frmtmb"), "\n")
flat_data <- function(seed, n = 300) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  cls <- stats::rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + stats::rlogis(n)
  d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
  d
}
wdata <- function(seed, n, w) {
  set.seed(seed)
  x <- rnorm(n)
  cls <- rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * x + 1, -0.8 * x - 1) + rlogis(n)
  data.frame(x = x, y = 1L + (lat > -1.5) + (lat > 0) + (lat > 1.5), w = w)
}
re_data <- function(seed, n = 300, G = 20) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  cls <- stats::rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + stats::rlogis(n)
  g <- rep_len(seq_len(G), n)
  lat <- lat + stats::rnorm(G, 0, 0.5)[g]
  d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
  d$g <- factor(g)
  d
}
ws <- function(expr) {
  w <- character(0)
  withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  w
}
q <- function(e) suppressWarnings(suppressMessages(e))
thres_se <- function(fit) {
  fx <- suppressWarnings(fixef(fit))
  max(fx[grep("_Intercept[[]", rownames(fx)), "Est.Error"])
}
ok_all <- 0L
for (k in 1:20) {
  m <- 1 + 2e-15 * k
  if (part == "5653") {
    d <- flat_data(2, 1000)
    d$x <- d$x * m
    ll <- vapply(c(1, 1 / 1000), function(w) {
      d$w <- w
      as.numeric(logLik(q(frm(bf(y | weights(w) ~ x + z),
                              family = mixture(cumulative(), sratio()),
                              data = d)))) / w
    }, 0)
    r1 <- abs(ll[2] - ll[1]) / abs(ll[1])
    ll2 <- vapply(c(1, 1 / 500), function(w) {
      dd <- wdata(3, 500, w)
      dd$x <- dd$x * m
      as.numeric(logLik(q(frm(bf(y | weights(w) ~ x),
                              family = mixture(cumulative(), cumulative()),
                              data = dd,
                              control = frmtmb_control(starts = 0))))) / w
    }, 0)
    r2 <- abs(ll2[2] - ll2[1]) / abs(ll2[1])
    ok <- r1 < 1e-8 && r2 < 1e-8
    cat(sprintf("k %2d | cum_sratio ll %.6f rel %.3g | cum_cum ll %.6f rel %.3g | %s\n",
                k, ll[1], r1, ll2[1], r2, if (ok) "HOLDS" else "FAILS"))
  } else {
    d <- re_data(38)
    d$x <- d$x * m
    w_fit <- ws(fit <- frm(bf(y ~ x + z + (1 | g)),
                           family = mixture(cumulative(), sratio()), data = d))
    waited <- !is.null(fit$cache$se_deferred)
    w_sum <- ws(summary(fit))
    flat <- thres_se(fit) > 100
    said <- sum(grepl("do not place", c(w_fit, w_sum), fixed = TRUE))
    g <- fit
    g$cache <- new.env(parent = emptyenv())
    g$opt$evals <- 0L
    w0 <- ws({
      frmtmb:::fit_end_checks(g)
      frmtmb:::se_check(g, g$control)
    })
    w1 <- ws(summary(g))
    w2 <- ws(summary(g))
    ok <- said == as.integer(flat) &&
      !any(grepl("degenerate boundary", w0, fixed = TRUE)) &&
      any(grepl("do not place", w1, fixed = TRUE)) == flat &&
      length(w2) == 0L
    cat(sprintf("k %2d | ll %.4f waited %s flat %s said %d | waiting: summary says %s, again %d | %s\n",
                k, as.numeric(logLik(fit)), waited, flat, said,
                any(grepl("do not place", w1, fixed = TRUE)), length(w2),
                if (ok) "HOLDS" else "FAILS"))
  }
  ok_all <- ok_all + ok
}
cat("holds on", ok_all, "of 20\n")
sink()

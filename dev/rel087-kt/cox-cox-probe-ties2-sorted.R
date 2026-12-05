# Lane cox fix round: dev/reviews/cox-rv-ties2.R with splines2's knots
# sorted before the comparison (brms's basis holds them sorted), and an
# arm 'old' with the stats::quantile() rule of the lane's first build.
#   Rscript dev/cox-probe-ties2-sorted.R <new|old>
# Reviewer of lane cox: a targeted search for the case cox-rv-ties.R did
# not meet: event times with few distinct, non-dyadic values (0.1-unit
# rounding), so that two quantiles land in one tied run with h != 0.
#   Rscript dev/reviews/cox-rv-ties2.R
local({
LIB <- "C:/Users/adf44/source/r/rellib-r26"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(LIB, UP, USR))
suppressMessages(library(frmtmb.survival))
cat("lib: frmtmb.survival ", format(packageVersion("frmtmb.survival")), " ",
    dirname(find.package("frmtmb.survival")), "; splines2 ",
    format(packageVersion("splines2")), "\n", sep = "")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
# the lane's first rule: stats::quantile(), no sort
old_bik <- function(events, y, n_int, boundary) {
  p <- seq(0, 1, length.out = n_int + 2L)[-c(1L, n_int + 2L)]
  q <- unname(stats::quantile(events, probs = p))
  if (anyDuplicated(q) || any(q <= boundary[1L] | q >= boundary[2L])) {
    warning("spaced")
    q <- seq(boundary[1L], boundary[2L],
             length.out = n_int + 2L)[-c(1L, n_int + 2L)]
  }
  q
}
cat("rule: ", if (identical(commandArgs(trailingOnly = TRUE)[1], "old"))
  "old (stats::quantile)" else "installed", "\n")
bik <- if (identical(commandArgs(trailingOnly = TRUE)[1], "old")) old_bik else frmtmb.survival:::bhaz_internal_knots
cap <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  })
  list(v = v, w = w)
}
n_tot <- 0L; n_mis <- 0L; n_branch <- 0L; n_s2w <- 0L; n_frw <- 0L
shown <- 0L
for (seed in 1:4000) {
  set.seed(seed)
  n <- sample(c(10, 15, 20, 30, 40, 60, 100), 1)
  k <- sample(2:8, 1)
  vals <- round(stats::runif(k, 0.1, 9), 1)
  ev <- sample(vals, n, replace = TRUE, prob = stats::runif(k))
  y <- c(ev, round(stats::runif(n, 0.1, 12), 1))   # plus censored rows
  df <- sample(5:12, 1)
  rng <- range(y); d <- diff(rng)
  bk <- c(max(rng[1] - d / 50, 0), rng[2] + d / 50)
  s2 <- cap(splines2::mSpline(ev, df = df, intercept = TRUE,
                              Boundary.knots = bk))
  fr <- cap(bik(ev, y, df - 4L, bk))
  s2k <- sort(as.numeric(attr(s2$v, "knots")))
  n_tot <- n_tot + 1L
  s2w <- length(s2$w) > 0; frw <- length(fr$w) > 0
  n_s2w <- n_s2w + s2w; n_frw <- n_frw + frw
  if (!(length(s2k) == length(fr$v) && all(s2k == fr$v))) {
    n_mis <- n_mis + 1L
    if (s2w != frw) {
      n_branch <- n_branch + 1L
      if (shown < 5L) {
        shown <- shown + 1L
        cat(sprintf("seed %d n %d df %d: splines2 warn=%s knots %s\n   frmtmb warn=%s knots %s\n",
                    seed, n, df, s2w,
                    paste(sprintf("%.17g", s2k), collapse = " "), frw,
                    paste(sprintf("%.17g", fr$v), collapse = " ")))
      }
    }
  }
}
cat(sprintf("designs %d, splines2 warns %d, frmtmb warns %d, knots not identical %d, branch differs %d\n",
            n_tot, n_s2w, n_frw, n_mis, n_branch))
cat("DONE\n")
})

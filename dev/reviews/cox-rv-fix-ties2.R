# Reviewer of lane cox, short check of fix round 1: does the ported
# splines2 quantile take the even-spacing branch exactly where splines2
# 0.5.4 does? The review's 4000 designs (seeds 1:4000) plus 4000 more
# (4001:8000), and a set with boundary knots given at an event value
# (the on-boundary branch).
#   Rscript dev/reviews/cox-rv-fix-ties2.R (the given-knot set, with each disagreement printed)
local({
LIB <- "C:/Users/adf44/source/r/wt-cox-lib"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(LIB, UP, REL, USR))
suppressMessages(library(frmtmb.survival))
cat("lib: frmtmb.survival ", format(packageVersion("frmtmb.survival")), " ",
    dirname(find.package("frmtmb.survival")), "; splines2 ",
    format(packageVersion("splines2")), "\n", sep = "")
bik <- frmtmb.survival:::bhaz_internal_knots
cap <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  })
  list(v = v, w = w)
}
run <- function(seeds, given_bk) {
  n_tot <- 0L; n_ne <- 0L; n_br <- 0L; n_s2w <- 0L; n_ulp <- 0L
  for (seed in seeds) {
    set.seed(seed)
    n <- sample(c(10, 15, 20, 30, 40, 60, 100), 1)
    k <- sample(2:8, 1)
    vals <- round(stats::runif(k, 0.1, 9), 1)
    ev <- sample(vals, n, replace = TRUE, prob = stats::runif(k))
    y <- c(ev, round(stats::runif(n, 0.1, 12), 1))
    df <- sample(5:12, 1)
    rng <- range(y); d <- diff(rng)
    bk <- if (given_bk) {
      # lower knot at the smallest event value, every event still inside
      c(min(ev), rng[2] + 1)
    } else c(max(rng[1] - d / 50, 0), rng[2] + d / 50)
    s2 <- cap(splines2::mSpline(ev, df = df, intercept = TRUE, Boundary.knots = bk))
    s2w <- any(grepl("equidistant", s2$w))
    fr <- cap(bik(ev, y, df - 4L, bk))
    s2k <- sort(as.numeric(attr(s2$v, "knots")))
    n_tot <- n_tot + 1L; n_s2w <- n_s2w + s2w
    if (!identical(s2k, fr$v)) n_ne <- n_ne + 1L
    if (s2w != (length(fr$w) > 0)) { n_br <- n_br + 1L; cat(sprintf("seed %d df %d min(y)==min(ev) %s bk %.17g
  s2 raw %s
  frm %s
", seed, df, min(y) == min(ev), bk[1], paste(sprintf("%.17g", attr(s2$v, "knots")), collapse=" "), paste(sprintf("%.17g", fr$v), collapse=" "))) }
    if (!s2w && any(diff(s2k) > 0 & diff(s2k) < 1e-12 * max(s2k))) n_ulp <- n_ulp + 1L
  }
  cat(sprintf("seeds %d..%d, given lower knot %s: designs %d, splines2 spaces %d, ulp pairs kept %d, knots not identical (sorted) %d, branch differs %d\n",
              min(seeds), max(seeds), given_bk, n_tot, n_s2w, n_ulp, n_ne, n_br))
}


run(1:2000, TRUE)
cat("DONE\n")
})

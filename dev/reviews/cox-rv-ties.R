# Reviewer of lane cox: does frmtmb's bhaz_internal_knots() take the
# even-spacing branch exactly where splines2 0.5.4 (and so brms 2.24.0)
# does? splines2 computes type-7 quantiles with its own C++ formula,
# (1 - h) * x[j] + h * x[j + 1] even where x[j] == x[j + 1]; R's
# quantile() returns x[j] exactly there. On tied event times the two
# can disagree on "duplicated".
#   Rscript dev/reviews/cox-rv-ties.R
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
one <- function(events, y, df, intercept = TRUE, degree = 3L) {
  rng <- range(y); d <- diff(rng)
  bk <- c(max(rng[1] - d / 50, 0), rng[2] + d / 50)
  n_int <- df - degree - as.integer(intercept)
  s2 <- cap(splines2::mSpline(events, df = df, intercept = intercept,
                              degree = degree, Boundary.knots = bk))
  fr <- cap(bik(events, y, n_int, bk))
  list(s2 = as.numeric(attr(s2$v, "knots")), fr = fr$v,
       s2w = length(s2$w) > 0, frw = length(fr$w) > 0)
}
tally <- list()
first <- list()
for (scale in c(1, 0.1, 7, 30.4375, 365.25)) {
  for (df in 5:12) {
    n_mis <- 0L; n_branch <- 0L; n_tot <- 0L; n_warn <- 0L
    for (seed in 1:300) {
      set.seed(seed)
      n <- sample(c(20, 50, 100, 300), 1)
      tt <- ceiling(stats::rexp(n, 1 / 20))        # integer "days"
      ct <- ceiling(stats::rexp(n, 1 / 30))
      y <- pmin(tt, ct) * scale
      ev <- y[tt <= ct]
      if (!length(ev)) next
      r <- one(ev, y, df)
      n_tot <- n_tot + 1L
      if (r$frw) n_warn <- n_warn + 1L
      same <- length(r$s2) == length(r$fr) && all(r$s2 == r$fr)
      if (!same) {
        n_mis <- n_mis + 1L
        if (r$s2w != r$frw) {
          n_branch <- n_branch + 1L
          key <- paste(scale, df)
          if (is.null(first[[key]])) {
            first[[key]] <- list(seed = seed, n = n, s2 = r$s2, fr = r$fr,
                                 s2w = r$s2w, frw = r$frw)
          }
        }
      }
    }
    cat(sprintf("scale %-8g df %2d: designs %d, frmtmb warns %d, knots not identical %d, branch differs %d\n",
                scale, df, n_tot, n_warn, n_mis, n_branch))
  }
}
cat("\nFirst branch disagreements:\n")
for (k in names(first)) {
  f <- first[[k]]
  cat(sprintf("scale/df %s seed %d n %d: splines2 warn=%s knots %s\n   frmtmb warn=%s knots %s\n",
              k, f$seed, f$n, f$s2w,
              paste(sprintf("%.17g", f$s2), collapse = " "), f$frw,
              paste(sprintf("%.17g", f$fr), collapse = " ")))
}
cat("DONE\n")
})

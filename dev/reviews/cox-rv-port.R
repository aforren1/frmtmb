# Reviewer of lane cox: would porting splines2 0.5.4's own type-7 quantile
# (SplineBase.h gen_default_internal_knots(), utils.h quantile()) make
# frmtmb take the even-spacing branch exactly where brms 2.24.0 does?
#   Rscript dev/reviews/cox-rv-port.R
local({
LIB <- "C:/Users/adf44/source/r/wt-cox-lib"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(LIB, UP, REL, USR))
suppressMessages({ library(frmtmb); library(frmtmb.survival) })
cat("lib: frmtmb.survival ", format(packageVersion("frmtmb.survival")), " ",
    dirname(find.package("frmtmb.survival")), "; brms ",
    format(packageVersion("brms")), "; splines2 ",
    format(packageVersion("splines2")), "\n", sep = "")
# splines2's quantile: no shortcut for tied neighbours, fuzz on the floor
s2_quantile <- function(x, probs) {
  n <- length(x); xs <- sort(x)
  vapply(probs, function(p) {
    nppm <- 1 + p * (n + 1 - 2)
    j <- floor(nppm + .Machine$double.eps)
    h <- nppm - j
    if (j == 0) return(min(x))
    if (j >= n) return(max(x))
    (1 - h) * xs[j] + h * xs[j + 1]
  }, 0)
}
s2_linspace_inside <- function(a, b, n) seq(a, b, length.out = n + 2L)[-c(1L, n + 2L)]
s2_knots <- function(ev, n_int, bk) {
  inside <- ev[ev >= bk[1] & ev <= bk[2]]
  q <- s2_quantile(inside, s2_linspace_inside(0, 1, n_int))
  if (anyDuplicated(q)) return(list(k = s2_linspace_inside(bk[1], bk[2], n_int), w = "dup"))
  if (bk[1] >= min(q) || bk[2] <= max(q))
    return(list(k = s2_linspace_inside(bk[1], bk[2], n_int), w = "bnd"))
  list(k = q, w = "")
}
cap <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  })
  list(v = v, w = w)
}
# 1. the cox-rv-ties2.R search, ported rule against splines2 itself
n_tot <- 0L; n_ne <- 0L; n_br <- 0L
for (seed in 1:4000) {
  set.seed(seed)
  n <- sample(c(10, 15, 20, 30, 40, 60, 100), 1)
  k <- sample(2:8, 1)
  vals <- round(stats::runif(k, 0.1, 9), 1)
  ev <- sample(vals, n, replace = TRUE, prob = stats::runif(k))
  y <- c(ev, round(stats::runif(n, 0.1, 12), 1))
  df <- sample(5:12, 1)
  rng <- range(y); d <- diff(rng)
  bk <- c(max(rng[1] - d / 50, 0), rng[2] + d / 50)
  s2 <- cap(splines2::mSpline(ev, df = df, intercept = TRUE, Boundary.knots = bk))
  po <- s2_knots(ev, df - 4L, bk)
  s2k <- as.numeric(attr(s2$v, "knots"))
  n_tot <- n_tot + 1L
  if (!identical(s2k, po$k)) n_ne <- n_ne + 1L
  if ((length(s2$w) > 0) != nzchar(po$w)) n_br <- n_br + 1L
}
cat(sprintf("ported rule vs splines2: designs %d, knots not identical %d, branch differs %d\n",
            n_tot, n_ne, n_br))
# 2. the basis frmtmb would build on brms's knots (unsorted by an ulp in
# seed 79), against brms's standata()
ms <- frmtmb.survival:::mspline_design
is <- frmtmb.survival:::ispline_design
chk <- function(lab, dd, fo, df) {
  s <- cap(brms::standata(brms::bf(fo), data = dd, family = brms::cox()))$v
  bk <- as.numeric(attr(s$Zbhaz, "Boundary.knots"))
  ev <- dd$time[dd$cens == 0]
  po <- s2_knots(ev, df - 4L, bk)
  kb <- as.numeric(attr(s$Zbhaz, "knots"))
  cat(sprintf("%s: brms knots %s\n   ported %s (identical %s)\n", lab,
              paste(sprintf("%.17g", kb), collapse = " "),
              paste(sprintf("%.17g", po$k), collapse = " "), identical(kb, po$k)))
  for (srt in c(FALSE, TRUE)) {
    sp <- list(internal = if (srt) sort(po$k) else po$k, boundary = bk,
               degree = 3L, intercept = TRUE, df = df)
    M <- ms(dd$time, sp); I <- is(dd$time, sp)
    rM <- matrix(as.numeric(s$Zbhaz), nrow(s$Zbhaz))
    rI <- matrix(as.numeric(s$Zcbhaz), nrow(s$Zcbhaz))
    cat(sprintf("   knots %s: Zbhaz %.3g eps*max, Zcbhaz %.3g eps*max\n",
                if (srt) "sorted" else "as splines2",
                max(abs(M - rM)) / (.Machine$double.eps * max(abs(rM))),
                max(abs(I - rI)) / (.Machine$double.eps * max(abs(rI)))))
  }
}
set.seed(79)
n <- sample(c(10, 15, 20, 30, 40, 60, 100), 1)
k <- sample(2:8, 1)
vals <- round(stats::runif(k, 0.1, 9), 1)
ev <- sample(vals, n, replace = TRUE, prob = stats::runif(k))
y <- c(ev, round(stats::runif(n, 0.1, 12), 1))
set.seed(1)
d79 <- data.frame(time = y, cens = rep(c(0, 1), each = n), x = stats::rnorm(2 * n))
chk("seed 79 df 8", d79, time | cens(cens) + bhaz(df = 8) ~ x, 8L)
set.seed(54)
d3 <- data.frame(x = stats::rnorm(80)); d3$time <- stats::rexp(80, exp(-0.5 + 0.7 * d3$x))
d3$cens <- 1; d3$time[c(3, 9, 30)] <- 1.7; d3$cens[c(3, 9, 30)] <- 0
chk("three events at 1.7 df 6", d3, time | cens(cens) + bhaz(df = 6) ~ x, 6L)
cat("DONE\n")
})

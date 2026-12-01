# rel085 key-table copy (lane quadanchor) of dev/quadanchor-probe.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - lib arm: c(rellib-r24, user lib) (was wt-quadanchor-lib, rellib-r23, user lib); base arm: c(rellib-r23, user lib) (unchanged); the third arm X (wt-quadanchor-X, a lane library) is refused with stop()
# ----- original script follows -----
# Lane quadanchor: item 5259's sweep. The three skew normals of item 5015
# (dev/quadesc-probe.R) fitted with quadrature = TRUE; per fit the rule's
# reported log-likelihood, the exact marginal log-likelihood at the
# reported estimate, their difference and every warning class.
#   Rscript dev/quadanchor-probe.R <lib|base> <case> [k...]
# case: alphax   test-quad-escape-record.R's fit (seed 1011)
#       symsmall SYMSMALL seed 1 of dev/reviews/quadseam2-review-esc2.R
#       weak     WEAK seed 4 of the same script
# k: the response is scaled by 1 + 2e-15 * k (default 0).
# "lib" is the lane library over rellib-r23; "base" is rellib-r23 alone;
# another arm X reads C:/Users/adf44/source/r/wt-quadanchor-X first.
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/rellib-r24"
.libPaths(c(if (a[1] == "lib") lib else if (a[1] == "base") {
  "C:/Users/adf44/source/r/rellib-r23"
} else stop("this copy takes the arm lib or base"),
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
case <- a[2]
ks <- if (length(a) > 2) eval(parse(text = a[3])) else 0
cat("lib:", dirname(find.package("frmtmb")), "version",
    format(packageVersion("frmtmb")), "\nBLAS:",
    extSoftVersion()[["BLAS"]], "LAPACK:", La_library(), "\n")
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
make <- function(case) {
  if (case == "alphax") {
    set.seed(1011)
    stats::rnorm(60 + 15 + 60)
    stats::rnorm(50 + 10)
    sn(50, 1.5)
    d <- data.frame(x = stats::rnorm(80), g = factor(rep(1:16, each = 5)))
    d$y <- 0.5 * d$x + stats::rnorm(16, 0, 1)[d$g] + sn(80, 2)
    list(d = d, fo = bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ x),
         start = c(0, 0, 0))
  } else if (case == "symsmall") {
    set.seed(1001)
    d <- data.frame(x = rnorm(60), g = factor(rep(1:15, each = 4)))
    d$y <- 0.5 * d$x + rnorm(15, 0, 0.8)[d$g] + rnorm(60)
    list(d = d, fo = bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
         start = c(0, 0))
  } else if (case == "weak") {
    set.seed(1004)
    stats::rnorm(60 + 15 + 60)
    d <- data.frame(x = rnorm(50), g = factor(rep(1:10, each = 5)))
    d$y <- 0.5 * d$x + rnorm(10, 0, 1.5)[d$g] + sn(50, 1.5)
    list(d = d, fo = bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
         start = c(0, 0))
  } else stop("unknown case")
}
# The exact marginal log-likelihood at an outer vector, one integral per
# group by stats::integrate() between the rows' walls (where a large
# alpha cuts the integrand off), no quadrature rule and no Laplace step.
exact_ll <- function(par, d, ax) {
  b <- par[names(par) == "beta"]
  bd <- par[names(par) == "betad"]
  sdg <- exp(par[names(par) == "theta"][1])
  mu <- b[1] + b[2] * d$x
  sig <- exp(bd[1])
  al <- if (ax) bd[2] + bd[3] * d$x else rep(bd[2], nrow(d))
  tot <- 0
  for (g in levels(d$g)) {
    i <- which(d$g == g)
    lf <- function(u) {
      l <- stats::dnorm(u, 0, sdg, log = TRUE)
      for (j in i) {
        l <- l + RTMBdist::dskewnorm2(d$y[j], mu[j] + u, sig, al[j],
                                      log = TRUE)
      }
      l
    }
    lo <- -14 * sdg
    hi <- 14 * sdg
    grid <- seq(lo, hi, length.out = 40001)
    lg <- lf(grid)
    mx <- max(lg)
    walls <- sort(unique(c(lo, hi, (d$y[i] - mu[i])[
      d$y[i] - mu[i] > lo & d$y[i] - mu[i] < hi])))
    s <- 0
    for (w in seq_len(length(walls) - 1L)) {
      r <- stats::integrate(function(u) exp(lf(u) - mx), walls[w],
                            walls[w + 1L], rel.tol = exact_tol,
                            subdivisions = 2000L, stop.on.error = FALSE)
      s <- s + r$value
    }
    tot <- tot + mx + log(s)
  }
  tot
}
# QA_EXACT_TOL sets the integrals' rel.tol (default 1e-11): at a run-off alpha
# a few points took minutes at 1e-11; 1e-8 and 1e-11 agreed to 1.7e-5
# (dev/quadanchor-exactcheck.R)
exact_tol <- as.numeric(Sys.getenv("QA_EXACT_TOL", "1e-11"))
m <- make(case)
ax <- case == "alphax"
for (k in ks) {
  d <- m$d
  d$y <- d$y * (1 + 2e-15 * k)
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(
    frm(m$fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = m$start)),
    warning = function(x) {
      w <<- c(w, paste0(class(x)[1], ": ", substr(conditionMessage(x), 1,
                                                  160)))
      invokeRestart("muffleWarning")
    },
    message = function(x) invokeRestart("muffleMessage"))
  tm <- proc.time()[["elapsed"]] - t0
  al <- f$estimates$betad[grep("^alpha", names(f$estimates$betad))]
  ll <- as.numeric(logLik(f))
  ex <- exact_ll(f$opt$par, d, ax)
  cls <- unique(sub(":.*", "", w))
  cat(sprintf(paste0("FIT %s k %d ll %.8f exact %.8f diff %.6f alpha %s",
                     " code %d nwarn %d classes %s time %.1f esc %s\n"),
              case, k, ll, ex, ll - ex,
              paste(format(al, digits = 5), collapse = ","),
              f$opt$convergence, length(w),
              if (length(cls)) paste(cls, collapse = ",") else "none", tm,
              paste(names(f$opt$stationary_escape),
                    format(f$opt$stationary_escape, digits = 4), sep = "=",
                    collapse = ",")))
  for (x in w) cat("  WARN", x, "\n")
}
cat("END\n")

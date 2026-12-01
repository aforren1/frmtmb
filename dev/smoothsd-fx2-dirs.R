# Lane smoothsd, fix round 2: which way smooth_sd_refit() runs each
# smooth sd, on the designs of dev/reviews/smoothsd-short-scale.R, with
# the same noise at every c (y times c), so that a direction that
# depends on y's units shows as a change across c. Per smooth sd: the
# stop's log sd, the scale read, the objective change at the run-down
# start, the direction, and whether a run was kept.
# Usage: Rscript dev/smoothsd-fx2-dirs.R
source("dev/smoothsd-common.R")
ns <- asNamespace("frmtmb")
st <- new.env()
orig_ssr <- ns$smooth_sd_refit
orig_start <- ns$smooth_sd_start
utils::assignInNamespace("smooth_sd_start", function(obj, p, j, sc, f0, ...) {
  q <- orig_start(obj, p, j, sc, f0, ...)
  qd <- p
  qd[j] <- min(p[j], log(sc) - ns$se_sd_far)
  fq <- tryCatch(suppressWarnings(obj$fn(qd)), error = function(e) NA)
  st$rows <- c(st$rows, sprintf("log sd %8.3f scale %10.4g df %10.4g %s",
                                p[j], sc, fq - f0,
                                if (q[j] < p[j]) "down" else "up"))
  q
}, "frmtmb")
show <- function(lbl, expr) {
  st$rows <- character(0)
  f <- tt(expr)
  if (iserr(f)) {
    cat(lbl, "ERROR", f$msg, "\n")
    return(invisible())
  }
  ss <- f$opt$smooth_sd_refit
  for (r in st$rows) {
    cat(sprintf("%-28s %s | ll %.6f code %s warn %s kept %s\n", lbl, r,
                llv(f), f$opt$convergence, wsum(f),
                if (is.null(ss)) "-" else format(ss$gain, digits = 6)))
  }
}
set.seed(3)
n <- 300
x <- runif(n)
z <- runif(n)
e <- rnorm(n, 0, 0.5)
grp <- rbinom(n, 1, 0.5)
em <- rnorm(n, 0, 0.5)
e1 <- rnorm(n, 0, 0.5)
e2 <- rnorm(n, 0, 0.5)
mu <- exp(1 + 0.5 * sin(2 * pi * x))
for (cc in c(1, 1000, 1e-3, 1e-4)) {
  d <- data.frame(x, z, y = (mu + e) * cc)
  show(sprintf("gauss(log) c=%g", cc),
       frm(bf(y ~ s(x)), data = d, family = gaussian(link = "log")))
  show(sprintf("nl exp(B) c=%g", cc),
       frm(bf(y ~ exp(B), B ~ s(x), nl = TRUE), data = d))
  show(sprintf("nl A*exp(B*z) c=%g", cc),
       frm(bf(y ~ A * exp(B * z), A ~ 1, B ~ s(x), nl = TRUE), data = d))
  dm <- data.frame(x, y = (ifelse(grp == 1, 3, -3) + sin(2 * pi * x) + em) *
                     cc)
  show(sprintf("mixture c=%g", cc),
       frm(bf(y ~ s(x)) + mixture(gaussian(), gaussian()), data = dm))
  dmv <- data.frame(x, y1 = (sin(2 * pi * x) + e1) * cc,
                    y2 = cos(2 * pi * x) + e2)
  show(sprintf("mvbind(y1*c, y2) c=%g", cc),
       frm(bf(mvbind(y1, y2) ~ s(x)), data = dmv))
  df <- f11_data(5)
  df$y <- df$y * cc
  show(sprintf("f11 seed 5 c=%g", cc),
       frm(bf(y ~ s(x1), sigma ~ s(x2)), data = df))
}
set.seed(4)
dp <- data.frame(x, y = rpois(n, 1000 + 100 * sin(2 * pi * x)))
show("poisson(identity) mean 1000",
     frm(bf(y ~ s(x)), data = dp, family = poisson(link = "identity")))

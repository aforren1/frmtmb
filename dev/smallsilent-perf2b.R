# Lane smallsilent, item 6062: dev/smallsilent-perf2.R with the arms
# built in the other order (new, old, control), on the censored and the
# plain GEV: what ad_min_far() costs at its one site, log1p_ratio(). In
# ONE process, the namespace binding is swapped, and the objectives'
# fn + gr at the fit's estimate are timed in interleaved
# blocks of at least 1.2 s, minimum over 5 rounds, beside a CONTROL arm
# (a second objective with the new helpers), which must read 1.0.
#   Rscript dev/smallsilent-perf2b.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
new_min <- get("ad_min_far", ns)
new_max <- get("ad_max_far", ns)
old_pos <- function(u) 0.5 * (u + abs(u))
old_min <- function(x, m) x - old_pos(x - m)
old_max <- function(x, m) x + old_pos(m - x)
use <- function(mn, mx) {
  utils::assignInNamespace("ad_min_far", mn, "frmtmb")
  utils::assignInNamespace("ad_max_far", mx, "frmtmb")
}
set.seed(4)
n <- 2000
d <- data.frame(x = rnorm(n), g = factor(sample(1:40, n, TRUE)))
rg <- function(n, mu, s, k) mu + s * ((-log(runif(n)))^(-k) - 1) / k
d$yg <- rg(n, 1 + 0.3 * d$x, 1, 0.2)
d$cg <- ifelse(d$yg > quantile(d$yg, 0.8), "right", "none")
d$ya <- rgamma(n, shape = 3, rate = 3 / exp(0.5 + 0.3 * d$x))
d$ca <- ifelse(d$ya > quantile(d$ya, 0.7), "right",
               ifelse(d$ya < quantile(d$ya, 0.1), "left", "none"))
d$yb <- plogis(0.3 * d$x + rnorm(n, 0, 0.8))
d$cb <- ifelse(d$yb > 0.8, "right", "none")
models <- list(
  gev_cens = list(f = yg | cens(cg) ~ x, fam = gen_extreme_value()),
  gev_plain = list(f = yg ~ x, fam = gen_extreme_value()))
fitq <- function(m) suppressWarnings(suppressMessages(
  frm(m$f, family = m$fam, data = d)))
tblock <- function(obj, p) {
  k <- 0L
  t0 <- proc.time()[["elapsed"]]
  repeat {
    for (i in 1:10) {
      obj$fn(p)
      obj$gr(p)
    }
    k <- k + 10L
    el <- proc.time()[["elapsed"]] - t0
    if (el >= 1.2) break
  }
  el / k
}
for (nm in names(models)) {
  # the arms built in the other order than in perf2: new, old, control
  use(new_min, new_max)
  fn <- fitq(models[[nm]])
  use(old_min, old_max)
  fo <- fitq(models[[nm]])
  use(new_min, new_max)
  fc <- fitq(models[[nm]])
  p <- fn$obj$par
  vo <- fo$obj$fn(p)
  vn <- fn$obj$fn(p)
  go <- fo$obj$gr(p)
  gn <- fn$obj$gr(p)
  to <- tn <- tc <- numeric(5)
  for (r in 1:5) {
    to[r] <- tblock(fo$obj, p)
    tn[r] <- tblock(fn$obj, p)
    tc[r] <- tblock(fc$obj, p)
  }
  cat(sprintf(paste("PERF %-10s fn+gr per call: old %.3f ms new %.3f ms",
                    "control %.3f ms; new/old %.3f control/new %.3f;",
                    "fn rel diff %.2g, max gr rel diff %.2g;",
                    "logLik old %.10g new %.10g\n"),
              nm, 1e3 * min(to), 1e3 * min(tn), 1e3 * min(tc),
              min(tn) / min(to), min(tc) / min(tn),
              abs(vo - vn) / abs(vo), max(abs(go - gn) / pmax(abs(go), 1e-300)),
              as.numeric(logLik(fo)), as.numeric(logLik(fn))))
}
use(new_min, new_max)
cat("done\n")

# rel085 key-table copy (lane smoothsd) of dev/reviews/smoothsd-review-cost.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/reviews/smoothsd-review-common.R -> dev/rel085-kt/smoothsd-smoothsd-review-common.R
# ----- original script follows -----
# Review of lane smoothsd: cost of smooth_sd_refit() at large n and with
# many smooth sds, refit off and on in one process (lane build).
# Usage: Rscript <this> <design> [reps]
source("dev/rel085-kt/smoothsd-smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
on_fn <- ns$smooth_sd_refit
st <- new.env()
timed <- function(fit, ...) {
  ks <- ns$smooth_sd_theta(fit)
  thp <- which(ns$outer_par_map(fit)$comp == "theta")
  above <- vapply(ks, function(k) {
    fit$opt$par[thp[k]] >= log(ns$se_sd_escape_frac * ns$se_sd_scale(fit, k))
  }, NA)
  st$asked <- paste0(sum(above), "/", length(ks))
  t0 <- proc.time()[["elapsed"]]
  r <- on_fn(fit, ...)
  st$t <- st$t + proc.time()[["elapsed"]] - t0
  st$calls <- st$calls + 1L
  if (!is.null(r)) st$gain <- r$smooth_sd_refit$gain
  r
}
set_arm <- function(on) {
  utils::assignInNamespace("smooth_sd_refit",
                           if (on) timed else function(...) NULL, "frmtmb")
}
a <- commandArgs(TRUE)
id <- a[1]
reps <- if (length(a) >= 2) as.integer(a[2]) else 1L
mk <- function(id, seed) {
  set.seed(seed)
  switch(id,
    n1e4 = { n <- 1e4; x <- runif(n)
      list(fo = bf(y ~ s(x)),
           d = data.frame(x, y = sin(2 * pi * x) + rnorm(n)))},
    n1e5 = { n <- 1e5; x <- runif(n)
      list(fo = bf(y ~ s(x)),
           d = data.frame(x, y = sin(2 * pi * x) + rnorm(n)))},
    f11n1e4 = { n <- 1e4; x1 <- runif(n); x2 <- runif(n)
      list(fo = bf(y ~ s(x1), sigma ~ s(x2)),
           d = data.frame(x1, x2, y = sin(2 * pi * x1) +
                            exp(0.2 * x2) * rnorm(n)))},
    add8 = { n <- 500; X <- matrix(runif(n * 8), n)
      colnames(X) <- paste0("x", 1:8)
      d <- as.data.frame(X)
      d$y <- sin(2 * pi * d$x1) + d$x2 + rnorm(n)
      list(fo = bf(y ~ s(x1) + s(x2) + s(x3) + s(x4) + s(x5) + s(x6) +
                     s(x7) + s(x8)), d = d)},
    t2by = { n <- 400; d <- data.frame(x = runif(n), z = runif(n),
                                      f = factor(sample(1:3, n, TRUE)),
                                      g = factor(sample(1:10, n, TRUE)),
                                      u = rnorm(n))
      d$y <- d$u + sin(3 * d$x) * d$z + rnorm(10, 0, 0.3)[d$g] + rnorm(n)
      list(fo = bf(y ~ u + t2(x, z, by = f) + (1 | g)), d = d)},
    stop("unknown"))
}
for (seed in seq_len(reps)) {
  ds <- mk(id, seed)
  res <- list()
  for (on in c(FALSE, TRUE)) {
    set_arm(on)
    st$t <- 0; st$calls <- 0L; st$gain <- NULL; st$asked <- NA
    t0 <- proc.time()[["elapsed"]]
    f <- tt(frm(ds$fo, data = ds$d))
    res[[as.character(on)]] <- list(t = proc.time()[["elapsed"]] - t0,
                                    ll = llv(f), ssr_t = st$t,
                                    calls = st$calls, asked = st$asked,
                                    gain = st$gain,
                                    th = if (!iserr(f)) f$estimates$theta)
  }
  r0 <- res[["FALSE"]]; r1 <- res[["TRUE"]]
  cat(sprintf(paste0("%s seed %d t_off %.2f t_on %.2f ssr_t %.2f calls %d ",
                     "smooth_sds %s ll_off %.6f ll_on %.6f gain %s theta %s\n"),
              id, seed, r0$t, r1$t, r1$ssr_t, r1$calls, r1$asked, r0$ll,
              r1$ll, if (is.null(r1$gain)) "-" else format(r1$gain),
              paste(sprintf("%.2f", r1$th), collapse = " ")))
}
set_arm(TRUE)

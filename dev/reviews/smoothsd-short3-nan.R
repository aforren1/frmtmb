# Short review 3 of lane smoothsd (fix round 3): the retry of
# smooth_sd_start() when the objective at the far run-down start is not
# finite. On every real stop that gains by a run down (from
# smoothsd-short2-dirs-*.log), on f11 seed 46 (an sd at the boundary) and
# on y ~ exp(B) at y * 1000 (the scale still a guess, about 400), the
# objective is made NaN at the far start only, and the start is chosen:
#   lane   smooth_sd_start() as installed (offsets 10, then 2, then 5
#          below log(scale), each not above the stop)
#   far1st the same offsets in the order 10, 5, 2 (farthest finite first)
#   stop   offsets 10, 5, 2 below min(stop, log(scale)), skipping a start
#          that equals the stop
# For each: the start, its df (objective there minus the stop's), the
# side, and the gain of a run of the fit's optimizer from it.
# Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-short2-common.R")
source("dev/smoothsd-designs.R")
src <- readLines("dev/reviews/smoothsd-review-designs2.R")
i0 <- grep("^rv_design <- function", src)
i1 <- grep("^for \\(seed in seeds\\)", src) - 1L
eval(parse(text = src[i0:i1]))
mk <- function(id, seed) {
  if (id %in% smoothsd_ids) {
    ds <- smoothsd_design(id, seed)
    return(function() smoothsd_fit(ds))
  }
  if (id == "nlexp1000") {
    d <- f11_data(seed)
    d$y <- 1000 * exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
      exp(stats::rnorm(nrow(d), 0, 0.05))
    return(function() frm(bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE),
                          data = d))
  }
  ds <- rv_design(id, seed)
  function() do.call(frm, c(list(ds$fo, data = ds$d), ds$args))
}
alt_start <- function(fn, p, j, sc, f0, lower, upper, tol, offs, base) {
  q <- p
  fq <- NA_real_
  for (off in offs) {
    v <- max(min(p[j], base - off), lower[j])
    if (base != log(sc) && v == p[j]) next
    q[j] <- v
    fq <- tryCatch(fn(q), error = function(e) NA_real_)
    if (is.finite(fq)) break
  }
  if (isTRUE(abs(fq - f0) > tol)) return(q)
  q[j] <- min(if (log(sc) > p[j]) log(sc) else p[j] + 10, upper[j])
  q
}
cases <- list(
  c("binom", 1, 1), c("f11", 5, 2), c("f11", 8, 2), c("f11", 14, 2),
  c("f11", 25, 2), c("f11", 35, 2), c("f11dup", 5, 3), c("f11dup", 8, 3),
  c("f11dup", 9, 1), c("f11dup", 10, 1), c("f11reml", 5, 2),
  c("f11reml", 7, 1), c("f11reml", 7, 2), c("f11reml", 8, 2),
  c("musig2", 10, 2), c("musig2", 18, 1), c("f11", 46, 2),
  c("nlexp1000", 1, 2), c("nlexp1000", 2, 2), c("nlexp1000", 3, 2))
for (cs in cases) {
  id <- cs[1]; seed <- as.integer(cs[2]); k <- as.integer(cs[3])
  g <- capture_stop(mk(id, seed))
  if (is.null(g$fit)) next
  i <- match(k, g$ks)
  j <- g$thpos[k]
  sc <- g$sc[i]
  tol <- g$control$grad_tol %||% 1e-3
  lower <- rep_len(g$bounds$lower %||% -Inf, length(g$p))
  upper <- rep_len(g$bounds$upper %||% Inf, length(g$p))
  qfar <- max(min(g$p[j], log(sc) - ns$se_sd_far), lower[j])
  real_fn <- g$fit$obj$fn
  fn_nan <- function(x) {
    if (isTRUE(abs(x[j] - qfar) < 1e-12) && x[j] != g$p[j]) NaN else
      real_fn(x)
  }
  saved <- ns$obj_state_save(g$fit$obj)
  starts <- list(
    lane = ns$smooth_sd_start(list(fn = fn_nan), g$p, j, sc, g$f0, lower,
                              upper, tol),
    far1st = alt_start(fn_nan, g$p, j, sc, g$f0, lower, upper, tol,
                       c(10, 5, 2), log(sc)),
    stop = alt_start(fn_nan, g$p, j, sc, g$f0, lower, upper, tol,
                     c(10, 5, 2), min(g$p[j], log(sc))))
  out <- character(0)
  for (nm in names(starts)) {
    q <- starts[[nm]]
    ns$obj_state_restore(g$fit$obj, saved)
    df <- tryCatch(real_fn(q), error = function(e) NA_real_) - g$f0
    ns$obj_state_restore(g$fit$obj, saved)
    r <- run_from(g, q)
    out <- c(out, sprintf("%s %s from %.2f (df %.3g) gain %.6f", nm,
                          if (q[j] < g$p[j]) "down" else "up", q[j], df,
                          r$gain))
  }
  ns$obj_state_restore(g$fit$obj, saved)
  cat(sprintf("%s seed %d theta %d stop %.3f logscale %.3f | %s\n", id, seed,
              k, g$p[j], log(sc), paste(out, collapse = " | ")))
}

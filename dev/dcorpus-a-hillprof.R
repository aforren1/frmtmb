# Scratch (lane dcorpus, helper a): the profile of the Hill case in h,
# every other outer parameter optimized from several EC50 starts.
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("d-nl-hill-step")[[1]]
d <- cs$data(cs$seed)
fit <- cs$fit(d)
obj <- fit$obj
p0 <- fit$opt$par
keys <- fc_outer_keys(fit)
ih <- which(keys == "beta:h_(Intercept)")
ie <- which(keys == "beta:EC50_(Intercept)")
cat("upper rows min x", min(d$x[d$x > 5]), " lower rows max x",
    max(d$x[d$x < 5]), "\n")
for (h in c(40, 62, 80, 100, 124, 150, 200, 250, 300, 305, 308)) {
  best <- Inf; bp <- NULL
  for (e in c(4.6, 4.8, 5, 5.2, 5.4, 5.45, 5.49)) {
    fr <- setdiff(seq_along(p0), ih)
    q0 <- p0; q0[ie] <- e
    pf <- function(z) { q <- q0; q[fr] <- z; q[ih] <- h
      v <- obj$fn(q); if (!is.finite(v)) 1e10 else v }
    o <- suppressWarnings(nlminb(q0[fr], pf))
    if (o$objective < best) { best <- o$objective; bp <- o$par }
  }
  cat(sprintf("h %6g  fn %.7f  EC50 %.6f\n", h, best, bp[ie]))
}
# the limit h to infinity with EC50 tending to the lowest upper row: a
# two-level step whose lowest upper row takes any value in (0, Emax)
up <- d$x > 5
i1 <- which(d$x == min(d$x[up]))
lim <- function(Em) {
  r <- c(d$y[!up], d$y[up] - Em)
  r1 <- d$y[i1]
  r[sum(!up) + which(which(up) == i1)] <- if (r1 > 0 && r1 < Em) 0 else
    min(abs(r1), abs(r1 - Em))
  s2 <- mean(r^2)
  nrow(d) / 2 * (log(2 * pi * s2) + 1)
}
o <- optimize(lim, c(9, 11))
cat(sprintf("limit fn %.7f at Emax %.6f (row x %.6f y %.4f)\n", o$objective,
            o$minimum, d$x[i1], d$y[i1]))

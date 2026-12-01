# Short review 2 of lane smoothsd: the run up's start for a term whose
# scale is still a guess. y ~ exp(B), B ~ s(x1) + s(x2), at y * 1000
# (se_sd_scale() reads about 400 for B, which is on the log scale) and at
# y * 1 (about 0.4). A caller start with the sd of s(x2) at -12 (its fit
# has it near -0.6) can stop at the boundary; then the run up from the
# lane's start, log(scale), against runs up from 0 and from log(scale) at
# y * 1 carried over. Lane build. Usage: Rscript <this> seeds
source("dev/reviews/smoothsd-short2-common.R")
a <- commandArgs(TRUE)
seeds <- eval(parse(text = a[1]))
fo <- bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE)
for (seed in seeds) for (cc in c(1, 1000)) {
  d <- f11_data(seed)
  d$y <- cc * exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
    exp(stats::rnorm(nrow(d), 0, 0.05))
  ref <- llv(tt(frm(fo, data = d)))
  g <- capture_stop(function() frm(fo, data = d,
                                   start = list(theta = c(-12, -12))))
  if (is.null(g$fit)) next
  lane <- tt(frm(fo, data = d, start = list(theta = c(-12, -12))))
  j <- g$thpos[g$ks[2]]
  out <- sprintf("stop log sd %.2f, stop ll gap %.4f, lane fit gap %.6f",
                 g$p[j], -g$f0 - ref, llv(lane) - ref)
  for (v in c(log(g$sc[2]), 0, -1)) {
    q <- g$p
    q[j] <- v
    r <- run_from(g, q)
    out <- c(out, sprintf("up from %.2f: gain %.4f (%.2fs)", v, r$gain, r$t))
  }
  cat(sprintf("c %g seed %d ref ll %.6f | %s\n", cc, seed, ref,
              paste(out, collapse = " | ")))
}

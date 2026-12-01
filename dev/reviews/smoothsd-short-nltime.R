# Short review of lane smoothsd, fix round 1: fit time of the two
# spellings of smoothsd-short-nlsearch.R (gaussian(log) against the
# nonlinear body exp(B)), refit on and mocked off, at y * c.
# Lane build. Usage: Rscript <this> seeds c
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
ssr <- ns$smooth_sd_refit
a <- commandArgs(TRUE)
seeds <- eval(parse(text = a[1]))
cc <- as.numeric(a[2])
for (seed in seeds) {
  d <- f11_data(seed)
  d$y <- exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
    exp(stats::rnorm(nrow(d), 0, 0.05))
  d$y <- d$y * cc
  sp <- list(
    loglink = list(fo = bf(y ~ s(x1) + s(x2)),
                   args = list(family = gaussian(link = "log"))),
    nl = list(fo = bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE),
              args = list()))
  out <- character(0)
  for (nm in names(sp)) for (on in c(FALSE, TRUE)) {
    utils::assignInNamespace("smooth_sd_refit",
                             if (on) ssr else function(...) NULL, "frmtmb")
    t0 <- proc.time()[["elapsed"]]
    f <- tt(do.call(frm, c(list(sp[[nm]]$fo, data = d), sp[[nm]]$args)))
    out <- c(out, sprintf("%s %s %.2f s ll %.6f", nm, if (on) "on" else "off",
                          proc.time()[["elapsed"]] - t0, llv(f)))
  }
  cat(sprintf("c %g seed %d | %s\n", cc, seed, paste(out, collapse = " | ")))
}
utils::assignInNamespace("smooth_sd_refit", ssr, "frmtmb")

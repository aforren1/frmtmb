# Review of lane smoothsd: the lane refit against one without the near-zero skip (f11, y times yscale; the reference is the lane fit at y * 1 shifted by n log(yscale)), with the skip
# removed on the whole deparsed text (deparse splits the line).
# Usage: Rscript <this> seeds yscale
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
lane_fn <- ns$smooth_sd_refit
src <- paste(deparse(lane_fn, width.cutoff = 500L), collapse = "\n")
pat <- "p\\[j\\]\\s*<\\s*log\\(se_sd_escape_frac\\s*\\*\\s*sc\\[i\\]\\)"
stopifnot(length(gregexpr(pat, src, perl = TRUE)[[1]]) == 1L,
          grepl(pat, src, perl = TRUE))
noskip_fn <- eval(parse(text = gsub(pat, "FALSE", src, perl = TRUE)))
environment(noskip_fn) <- ns
a <- commandArgs(TRUE)
seeds <- eval(parse(text = a[1]))
ysc <- as.numeric(a[2])
fo <- bf(y ~ s(x1), sigma ~ s(x2))
for (seed in seeds) {
  d <- f11_data(seed)
  utils::assignInNamespace("smooth_sd_refit", lane_fn, "frmtmb")
  ref <- llv(tt(frm(fo, data = d))) - nrow(d) * log(ysc)
  d$y <- d$y * ysc
  out <- c()
  for (arm in c("lane", "noskip")) {
    utils::assignInNamespace("smooth_sd_refit",
                             if (arm == "lane") lane_fn else noskip_fn,
                             "frmtmb")
    t0 <- proc.time()[["elapsed"]]
    f <- tt(frm(fo, data = d))
    t <- proc.time()[["elapsed"]] - t0
    out <- c(out, sprintf("%s ll %.6f gap %.6f t %.2f warn %s", arm, llv(f),
                          llv(f) - ref, t, wsum(f)))
  }
  cat(sprintf("yscale %g seed %d | %s\n", ysc, seed,
              paste(out, collapse = " | ")))
}
utils::assignInNamespace("smooth_sd_refit", lane_fn, "frmtmb")

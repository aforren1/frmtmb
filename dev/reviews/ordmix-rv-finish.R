# Review of lane ordmix, backlog 5653: from the lane's stop at weights 1e4
# (the flipped cases of dev/reviews/ordmix-rv-gate.R), one plain nlminb()
# run on the UNSCALED objective: does it reach base's logLik and clear the
# gradient verdict? (Feasibility of an unscaled finishing run.)
#   Rscript dev/reviews/ordmix-rv-finish.R
.libPaths(c("C:/Users/adf44/source/r/wt-ordmix-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
src <- readLines("dev/reviews/ordmix-rv-w.R")
eval(parse(text = src[grep("^mkd <- ", src):(grep("^pr_b <- ", src) - 1L)]))
eval(parse(text = src[grep("^pat <- ", src):(grep("^res <- list", src) - 1L)]))
probe <- list(
  list("bin_re", "cont", 1, bf(yb | weights(w) ~ x + (1 | g)), bernoulli()),
  list("pois_re", "freq", 1, bf(yp | weights(w) ~ x + (1 | g)), poisson()),
  list("cum_re", "cont", 2, bf(yo | weights(w) ~ x + (1 | g)), cumulative()),
  list("reml", "freq", 1, bf(yg | weights(w) ~ x + (1 | g)), gaussian())
)
for (p in probe) {
  d <- mkd(p[[3]])
  d$w <- pat(d, p[[2]], p[[3]]) * 1e4
  f <- suppressWarnings(suppressMessages(
    frm(p[[4]], family = p[[5]], data = d, REML = p[[1]] == "reml")))
  o <- stats::nlminb(f$opt$par, f$obj$fn, f$obj$gr,
                     control = list(iter.max = 1000, eval.max = 1000))
  cat(sprintf("%-7s %-5s seed %d | lane ll %.6f gmax %.3g | unscaled finish ll %.6f gmax %.3g evals %d (%s)\n",
              p[[1]], p[[2]], p[[3]], as.numeric(logLik(f)),
              max(abs(f$obj$gr(f$opt$par))), -o$objective,
              max(abs(f$obj$gr(o$par))), o$evaluations[["function"]],
              o$message))
}
cat("ORDMIX-RV finish done", format(Sys.time()), "\n")

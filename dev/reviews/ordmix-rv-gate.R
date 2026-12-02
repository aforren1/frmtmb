# Review of lane ordmix, backlog 5653: is the restart gate the cause of the
# lane's new gradient warnings at large weights? The flipped cases of
# dev/reviews/ordmix-rv-w.R (data mkd(seed), weight pattern, scale 1e4),
# with restarts = 1 (the default) and restarts = 0, per arm.
#   Rscript dev/reviews/ordmix-rv-gate.R <arm>
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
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
  for (rs in c(1L, 0L, 3L)) {
    w <- character()
    f <- withCallingHandlers(
      frm(p[[4]], family = p[[5]], data = d, REML = p[[1]] == "reml",
          control = frmtmb_control(restarts = rs)),
      warning = function(c) {
        w <<- c(w, class(c)[1])
        invokeRestart("muffleWarning")
      }, message = function(c) invokeRestart("muffleMessage"))
    cat(sprintf("%s %-7s %-5s seed %d restarts %d | ll %.6f code %d evals %d gmax %.3g | %s\n",
                arm, p[[1]], p[[2]], p[[3]], rs, as.numeric(logLik(f)),
                f$opt$convergence, f$opt$evals,
                max(abs(f$obj$gr(f$opt$par))),
                if (length(w)) paste(w, collapse = ",") else "-"))
  }
}
cat("ORDMIX-RV gate", arm, "done", format(Sys.time()), "\n")

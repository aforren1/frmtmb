# Lane aldglobal, fix round 1: the held line of the sawtooth scan on the
# fits the scan missed (dev/aldglobal-elfcount2.R's designs): the
# objective relative to the fit along the log group sd, the other
# parameters held, and its local maxima.
#   Rscript dev/aldglobal-heldline.R
lib_arg <- "lane"
source("dev/aldglobal-common.R")
src <- readLines("dev/aldglobal-elfcount.R")
eval(parse(text = src[grep("^mk_data <- ", src):(grep("^profile_sd <- ", src) - 1L)]))
cases <- list(c("g4", 0.5, 9, 0.1), c("g2", 0.5, 4, 0.1), c("al4", 0.5, 3, 0.1),
              c("al4", 0.5, 8, 0.1), c("g4", 0.9, 9, 0.5),
              c("g4", 0.9, 10, 0.25), c("g4", 0.5, 1, 1))
for (cs in cases) {
  d <- mk_data(20261113 + as.integer(cs[3]), cs[1])
  f <- suppressWarnings(frm(bf(y ~ x + (1 | g), quantile = as.numeric(cs[2])),
                            family = quantile_elf(smoothing = as.numeric(cs[4])),
                            data = d))
  par <- f$opt$par
  j <- which(names(par) == "theta")[1]
  ks <- seq(-1, 1, by = 0.05)
  v <- vapply(ks, function(k) {
    q <- par
    q[j] <- par[j] + k
    f$obj$fn(par) - f$obj$fn(q)
  }, 0)
  m <- length(v)
  pk <- which(v[-c(1, m)] > pmax(v[-c(m - 1, m)], v[-c(1, 2)]))
  cat(sprintf("%s q %s s %s h %s: local maxima at %s; max %.4f\n", cs[1], cs[2],
              cs[3], cs[4], paste(ks[pk + 1], collapse = " "), max(v)))
  cat("  ", paste(sprintf("%.3f", v), collapse = " "), "\n")
}
cat("DONE\n")

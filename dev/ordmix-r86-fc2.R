# Lane ordmix, backlog 5604, second step: is the Laplace gradient of an
# ordinal mixture with random effects wrong everywhere or only near the
# stop? AD gradient against central differences of the objective (step
# 1e-5) at three points: the stop of the default fit, the template start
# (obj$par), and the stop moved by 0.05 * sin(1.7 i). Models on
# dev/ordstarts-run.R's slope data (seed 1, n = 300, 20 groups):
#   mix_slope   mixture(cumulative(), cumulative()), y ~ x + z + (1 + x | g)
#   mix_int     the same with (1 | g)
#   one_slope   cumulative(), y ~ x + z + (1 + x | g)
#   gau_slope   mixture(gaussian(), gaussian()) on the latent values,
#               y ~ x + z + (1 + x | g)
# Reported per point: max |AD - FD| / max(1, max |FD|).
#   Rscript dev/ordmix-r86-fc2.R <arm> <out.txt>
args <- commandArgs(trailingOnly = TRUE)
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (args[1] == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
sink(args[2], split = TRUE)
cat("lib:", find.package("frmtmb"), "\n")
nobs <- 300
G <- 20
re <- "slope"
src <- readLines("dev/optima-csmix.R")
eval(parse(text = src[grep("^mk <- ", src):(grep("^one <- ", src) - 1L)]))
src <- readLines("dev/ordmix-r86-defer.R")
eval(parse(text = src[grep("^mkg <- ", src):(grep("^clean <- ", src) - 1L)]))
q <- function(e) suppressWarnings(suppressMessages(e))
d <- mkg(1)
set.seed(99)
d$yc <- ifelse(rbinom(nobs, 1, 0.4) == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) +
  rnorm(nobs) + rnorm(G, 0, 0.5)[as.integer(d$g)]
models <- list(
  mix_slope = quote(frm(bf(y ~ x + z + (1 + x | g)),
                        family = mixture(cumulative(), cumulative()),
                        data = d)),
  mix_int = quote(frm(bf(y ~ x + z + (1 | g)),
                      family = mixture(cumulative(), cumulative()),
                      data = d)),
  one_slope = quote(frm(bf(y ~ x + z + (1 + x | g)), family = cumulative(),
                        data = d)),
  gau_slope = quote(frm(bf(yc ~ x + z + (1 + x | g)),
                        family = mixture(gaussian(), gaussian()), data = d)))
check <- function(obj, p) {
  g <- obj$gr(p)
  fd <- vapply(seq_along(p), function(i) {
    h <- 1e-5
    u <- p
    l <- p
    u[i] <- u[i] + h
    l[i] <- l[i] - h
    (obj$fn(u) - obj$fn(l)) / (2 * h)
  }, 0)
  c(rel = max(abs(g - fd)) / max(1, max(abs(fd))), fd = max(abs(fd)),
    ad = max(abs(g)))
}
for (nm in names(models)) {
  f <- q(eval(models[[nm]]))
  p <- f$opt$par
  pts <- list(stop = p, start = f$obj$par,
              moved = p + 0.05 * sin(seq_along(p) * 1.7))
  for (pn in names(pts)) {
    r <- check(f$obj, pts[[pn]])
    cat(sprintf("%-10s code %d | %-6s | max|AD - FD| / max(1, max|FD|) %.3g | max|FD| %.3g | max|AD| %.3g\n",
                nm, f$opt$convergence, pn, r[["rel"]], r[["fd"]], r[["ad"]]))
  }
}
cat("DONE\n")
sink()

# Lane dstarts, punch round 1: is the independent integral of
# dev/dstarts-nest.R accurate at the escaped point (alpha near 1.5e7,
# where the skew-normal density has a near-step edge)? For seed 20261209:
# the integral at the reported point with rel.tol 1e-9 and 1e-6, and with
# alpha alone replaced by 1e3, 1e4, 1e5 and 1e6 (the density converges to
# a half normal as alpha grows, so these must approach the value at the
# point). Run: Rscript dev/dstarts-nest-check.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
src <- readLines("dev/dstarts-nest.R")
# reuse sim(), dsn(), fo, start0() from the main script without running it
eval(parse(text = src[grep("^sim <- ", src):(grep("^# -log L", src) - 1)]))
true_nll <- function(p, d, tol = 1e-9) {
  eta <- p[[1]] + p[[2]] * d$x
  sg <- exp(p[[3]]); al <- p[[4]]; s1 <- exp(p[[5]]); s2 <- exp(p[[6]])
  tot <- 0
  for (g in levels(d$ga)) {
    rows <- which(d$ga == g)
    cells <- split(rows, droplevels(d$gb[rows]))
    inner <- function(u, r) vapply(u, function(uu) stats::integrate(function(t) {
      vapply(t, function(tt) prod(dsn(d$y[r], eta[r] + s1 * uu + s2 * tt, sg, al)), 0) *
        dnorm(t)
    }, -9, 9, subdivisions = 500L, rel.tol = tol)$value, 0)
    tot <- tot - log(stats::integrate(function(u) {
      v <- dnorm(u); for (r in cells) v <- v * inner(u, r); v
    }, -9, 9, subdivisions = 500L, rel.tol = tol)$value)
  }
  tot
}
eval(parse(text = src[grep("^fo <- ", src):(grep("^run <- ", src) - 1)]))
d <- sim(20261209)
fit <- suppressWarnings(suppressMessages(
  frm(fo, data = d, family = skew_normal(), quadrature = TRUE, start = start0(d))))
p <- fit$opt$par
cat("reported objective", format(fit$opt$objective, digits = 10), " alpha",
    format(p[[4]], digits = 5), "\n")
cat("integral, rel.tol 1e-9:", format(true_nll(p, d), digits = 10), "\n")
cat("integral, rel.tol 1e-6:", format(true_nll(p, d, 1e-6), digits = 10), "\n")
for (a in c(1e3, 1e4, 1e5, 1e6)) {
  q <- p; q[[4]] <- a
  cat("alpha", format(a), "(rest held):", format(true_nll(q, d), digits = 10), "\n")
}
# the nested rule's own value at that point is not needed here; the
# reviewer's re-anchored values are in dev/dstarts-rev-nest.log
cat("done\n")

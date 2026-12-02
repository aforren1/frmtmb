# Review of lane drawlaw, fix round 1: the unfired fits of drawlaw-rv-route.R,
# fr1 library against the base build, bitwise.
a <- readRDS("C:/Users/adf44/source/r/frmtmb-wt-drawlaw/dev/reviews/drawlaw-rv-out/route-fr1.rds")
b <- readRDS("C:/Users/adf44/source/r/frmtmb-wt-drawlaw/dev/reviews/drawlaw-rv-out/route-base.rds")
for (nm in names(a)) {
  x <- a[[nm]]; y <- b[[nm]]
  rel <- function(u, v) max(abs(u - v) / pmax(abs(v), 1e-300))
  cat(sprintf("%-12s draws identical %s (max rel %.2e) | summary identical %s | stream after identical %s %s\n",
              nm, identical(x$a, y$a), rel(x$a, y$a), identical(x$s, y$s),
              identical(x$ra, y$ra), identical(x$rs, y$rs)))
}
cat("DONE\n")
